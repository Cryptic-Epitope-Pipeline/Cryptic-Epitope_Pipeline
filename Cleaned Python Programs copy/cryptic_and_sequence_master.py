import os
import glob
import math
import warnings
import re
import urllib.request
import ssl
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio import BiopythonWarning

# Suppress annoying PDB construction warnings
warnings.simplefilter('ignore', BiopythonWarning)

try:
    ssl._create_default_https_context = ssl._create_unverified_context
except AttributeError:
    pass

# ==========================================
# 1. SETTINGS & THRESHOLDS
# ==========================================
TARGET_DIR = "frustration_results"
PDB_DIR = "matching_pdbs_to_fastas"
WINDOW_SIZE = 12  

CODON_TABLE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V', 'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E', 'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', 'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
}

MAX_ASA = {
    'A': 121.0, 'R': 265.0, 'N': 187.0, 'D': 187.0, 'C': 148.0, 'Q': 214.0, 'E': 214.0, 
    'G': 97.0, 'H': 216.0, 'I': 195.0, 'L': 191.0, 'K': 230.0, 'M': 203.0, 'F': 228.0, 
    'P': 154.0, 'S': 143.0, 'T': 163.0, 'W': 264.0, 'Y': 255.0, 'V': 165.0
}

RARE_CODONS_TO_FIND = {"ATA", "GTA", "CAT", "TCG", "CCG", "ACG", "CTA", "CTG", "GCG", "CAA", "TCA", "CGT", "TTA", "CGA", "AGT", "AGA"}
CYSTEINE_CODONS = {"TGT", "TGC"}

# ==========================================
# 2. HELPER FUNCTIONS
# ==========================================
def find_folder_fast_and_insensitive(target_folder_name):
    home_dir = os.path.expanduser("~")
    target_lower = target_folder_name.lower()
    for root, dirs, files in os.walk(home_dir):
        dirs[:] = [d for d in dirs if not d.startswith('.') and d not in ['Library', 'Applications', 'Public', 'Pictures', 'Music', 'Movies']]
        for directory in dirs:
            if directory.lower() == target_lower:
                return os.path.join(root, directory)
    return None

def extract_pdb_data(pdb_filepath):
    buried_res_nums = set()
    ss_map = {}
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    try:
        structure = parser.get_structure("protein", pdb_filepath)
        model = structure[0]
        sr.compute(structure, level="R")
        
        for chain in model.get_chains():
            ca_residues = []
            for residue in chain:
                if residue.id[0] == " " and "CA" in residue:
                    ca_residues.append((residue.id[1], residue["CA"].get_vector()))
            
            n_res = len(ca_residues)
            raw_ss = ["L"] * n_res
            for idx in range(n_res):
                is_helix, is_sheet = False, False
                if idx + 3 < n_res and (ca_residues[idx][1] - ca_residues[idx+3][1]).norm() < 6.2: is_helix = True
                if idx - 3 >= 0 and (ca_residues[idx][1] - ca_residues[idx-3][1]).norm() < 6.2: is_helix = True
                
                if idx + 2 < n_res:
                    d2 = (ca_residues[idx][1] - ca_residues[idx+2][1]).norm()
                    d3 = (ca_residues[idx][1] - ca_residues[idx+3][1]).norm() if idx + 3 < n_res else 9.0
                    if d2 > 6.0 and d3 > 7.5: is_sheet = True
                
                if is_helix: raw_ss[idx] = "H"
                elif is_sheet: raw_ss[idx] = "B"
            
            smoothed_ss = ["L"] * n_res
            for idx in range(n_res):
                char = raw_ss[idx]
                if char == "H":
                    smoothed_ss[idx] = "H" if sum(1 for offset in [-2, -1, 1, 2] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "H") >= 2 else "L"
                elif char == "B":
                    smoothed_ss[idx] = "B" if sum(1 for offset in [-1, 1] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "B") >= 1 else "L"
            
            for idx, (res_num, _) in enumerate(ca_residues):
                ss_map[res_num] = smoothed_ss[idx]
                
        for chain in model.get_chains():
            for residue in chain:
                if residue.id[0] != " ": continue
                res_num = residue.id[1]
                aa_1 = seq1(residue.resname)
                if aa_1 == 'X' or aa_1 not in MAX_ASA: continue
                rsa = residue.sasa / MAX_ASA[aa_1]
                if rsa < 0.20:
                    buried_res_nums.add(res_num)
    except Exception as e:
        print(f"  [!] PDB Parse Error: {e}")
    return buried_res_nums, ss_map

def parse_frustration_robust(filepath):
    frust_data = {}
    processed_pairs = set()
    try:
        with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
            lines = [l.strip() for l in f.read().replace('\r\n', '\n').replace('\r', '\n').split('\n') if l.strip()]
            
        if len(lines) <= 1: return frust_data
            
        # Parse CSV AWSEM headers aggressively
        header_line = lines[0].replace('"', '')
        headers = [h.strip().lower() for h in header_line.split(',')]
        
        res1_col = next((i for i, h in enumerate(headers) if 'res1' in h), 0)
        res2_col = next((i for i, h in enumerate(headers) if 'res2' in h), 1)
        state_col = next((i for i, h in enumerate(headers) if any(x in h for x in ['frst', 'well', 'state', 'frus'])), 7)
        
        for line in lines[1:]:
            parts = [p.strip(' "') for p in line.split(',')]
            if len(parts) <= max(res1_col, res2_col, state_col): continue
                
            try:
                r1 = int(float(parts[res1_col]))
                r2 = int(float(parts[res2_col]))
                well = parts[state_col].lower()
                
                pair_key = (min(r1, r2), max(r1, r2))
                if pair_key in processed_pairs: continue
                processed_pairs.add(pair_key)
                
                if r1 not in frust_data: frust_data[r1] = {'hf': 0, 'mf': 0}
                if r2 not in frust_data: frust_data[r2] = {'hf': 0, 'mf': 0}
                
                if "highly" in well or "high" in well:
                    frust_data[r1]['hf'] += 1; frust_data[r2]['hf'] += 1
                elif "minimally" in well or "minimal" in well:
                    frust_data[r1]['mf'] += 1; frust_data[r2]['mf'] += 1
            except:
                continue
    except Exception as e:
        print(f"   [!] Frustration parse error: {e}")
    return frust_data

def recommend_best_tag(seq, ss_str, exposure_pct):
    h_count, b_count, valid_len = ss_str.count('H'), ss_str.count('B'), len(ss_str.replace('-', ''))
    struct_type = "Loop"
    if valid_len > 0:
        if h_count / valid_len > 0.4: struct_type = "Helix"
        elif b_count / valid_len > 0.4: struct_type = "Sheet"
    is_acidic = ((seq.upper().count('D') + seq.upper().count('E')) / len(seq)) > 0.25
    
    if struct_type == "Helix": return "ALFA (SRLEEELRRRLTE)"
    elif struct_type == "Sheet": return "Spot (PDRVRAVSHWSS)" if exposure_pct > 30 else "Strep II (WSHPQFEK)"
    else: return "V5 (GKPIPNPLLGLDST)" if exposure_pct > 40 and is_acidic else "FLAG (DYKDDDDK)" if exposure_pct > 40 else "HA or c-Myc"

def calculate_hydrophobicity(seq):
    hydrophobic = ['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W']
    pct = (sum(1 for aa in seq.upper() if aa in hydrophobic) / len(seq)) * 100
    return "Hydrophobic" if pct > 50 else "Hydrophilic" if pct < 30 else "Mixed"

# ==========================================
# 3. HTML BOILERPLATE & LEGEND
# ==========================================
html_header = """
<html>
<head>
    <title>Integrated Cryptic Epitope & Engineering Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; color: #333; }
        .protein-card { background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }
        .seq-container { font-family: 'Courier New', Courier, monospace; font-size: 14px; background: #f0f0f0; padding: 15px; border-radius: 4px; overflow-x: auto; white-space: pre; line-height: 1.5;}
        .ruler { color: #888; font-size: 12px; margin-bottom: 2px; }
        .seq-row { margin-bottom: 15px; }
        
        .high-frust { color: #d93025; font-weight: bold; }
        .min-frust { color: #0b8043; font-weight: bold; }
        .neutral { color: #5f6368; }
        
        .bg-blue { background-color: #bbdefb; color: #0d47a1; font-weight: bold; border-radius: 3px; padding: 1px 2px; }
        .bg-green { background-color: #c8e6c9; color: #1b5e20; font-weight: bold; border-radius: 3px; padding: 1px 2px; }
        .buried { border-bottom: 3px solid #000; padding-bottom: 1px; display: inline-block; line-height: 0.9; }
        
        h1 { color: #202124; }
        h2 { color: #1a73e8; border-bottom: 2px solid #e8eaed; padding-bottom: 5px; margin-bottom: 5px; }
        table { border-collapse: collapse; width: 100%; margin-top: 10px; font-size: 14px; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #f1f3f4; color: #333; }
        
        .legend-box { background-color: #e8f0fe; padding: 15px; border-left: 5px solid #1a73e8; margin-bottom: 30px; border-radius: 4px; line-height: 1.6;}
        
        /* Restored Tag Colors! */
        .tag-block { display: inline-block; padding: 4px 8px; border-radius: 4px; font-weight: bold; font-size: 13px; text-align: center;}
        .tag-alfa { background-color: #f3e5f5; color: #6a1b9a; border: 1px solid #d1c4e9; }
        .tag-flag { background-color: #fff3e0; color: #e65100; border: 1px solid #ffe0b2; }
        .tag-ha { background-color: #e3f2fd; color: #0d47a1; border: 1px solid #bbdefb; }
        .tag-cmyc { background-color: #ffebee; color: #c62828; border: 1px solid #ffcdd2; }
        .tag-v5 { background-color: #e8f5e9; color: #1b5e20; border: 1px solid #c8e6c9; }
        .tag-spot { background-color: #fce4ec; color: #880e4f; border: 1px solid #f8bbd0; }
        .tag-strep { background-color: #eceff1; color: #37474f; border: 1px solid #cfd8dc; }
        
        .cryptic-badge { display: inline-block; padding: 2px 6px; border-radius: 4px; font-size: 12px; background-color: #e3f2fd; color: #0d47a1; border: 1px solid #90caf9; margin-bottom: 2px;}
        .warn-badge { display: inline-block; padding: 2px 6px; border-radius: 4px; font-size: 12px; background-color: #fce8e6; color: #d93025; border: 1px solid #fad2cf; margin-bottom: 2px;}
        .cys-warn-badge { display: inline-block; padding: 2px 6px; border-radius: 4px; font-size: 12px; background-color: #e8f5e9; color: #1b5e20; border: 1px solid #a5d6a7; margin-bottom: 2px;}
    </style>
</head>
<body>
    <h1>🧬 Integrated Cryptic Epitope & Tag Swap Discovery Report</h1>
    
    <div class="legend-box">
        <p>• <b>Hotspots/Targets</b> are <span class="high-frust">Highly Frustrated (Red)</span> zones inside active domains.</p>
        <p>• <b>N-Glycosylation Sites</b>: <span class="bg-blue">Blue Background</span>. These are prime targets for Cryptic Epitope emergence!</p>
        <p>• <b>Cysteines</b>: <span class="bg-green">Green Background</span>. If swapping here, watch out for disulfide bonds.</p>
        <p>• <b>Buried residues</b> (&lt;20% Exposed) have a <b><span class="buried" style="border-bottom: 3px solid #000;">thick black underline</span></b> in the sequence map.</p>
        <p style="font-size: 13px; color: #555;"><i>*Hover your mouse over any amino acid in the map to reveal its exact DNA Codon and Rare Codon warnings!</i></p>
        <hr style="border: 0; border-top: 1px solid #bbdefb; margin: 10px 0;">
        <p>• <b>Surface Exposure (SASA Goldilocks Zones):</b></p>
        <p style="margin-left: 15px; font-size: 13px;">
            - <span style="color:#d93025; font-weight:bold;">Red (0%-10%)</span>: Too buried.<br>
            - <span style="color:#00a3a3; font-weight:bold;">Green (15%-30%)</span>: <b>The Goldilocks Zone</b>.<br>
            - <span style="color:#d93025; font-weight:bold;">Red (45%-100%)</span>: Too exposed.
        </p>
    </div>
"""

# ==========================================
# 4. MAIN PIPELINE
# ==========================================
if __name__ == '__main__':
    fasta_dir = find_folder_fast_and_insensitive("My_Gene_Sequences")
    frust_dir = find_folder_fast_and_insensitive(TARGET_DIR)
    
    if not fasta_dir or not frust_dir:
        print(f"❌ Error: Required folders missing.")
        exit()
        
    print("🔍 Analyzing structural profiles and genetic sequences...")
    fasta_files = [f for f in os.listdir(fasta_dir) if f.endswith('.fasta') or f.endswith('.fa')]
    
    html_output = html_header

    for fasta_name in fasta_files:
        gene_name = os.path.splitext(fasta_name)[0].upper()
        
        dna_seq = ""
        for record in SeqIO.parse(os.path.join(fasta_dir, fasta_name), "fasta"):
            dna_seq = str(record.seq).upper(); break
            
        if not dna_seq: continue
        
        codons = [dna_seq[i:i+3] for i in range(0, len(dna_seq)-2, 3)]
        aa_seq = [CODON_TABLE.get(c, '?') for c in codons]
        
        nglyc_indices = set()
        for k in range(len(aa_seq) - 2):
            if aa_seq[k] == 'N' and aa_seq[k+1] != 'P' and aa_seq[k+2] in ['S', 'T']:
                nglyc_indices.update([k, k+1, k+2])

        buried_set, ss_map, frust_data = set(), {}, {}
        pdb_filepath = None
        pdb_id = None
        
        # --- AGGRESSIVE PDB & FRUSTRATION MATCHING ---
        if os.path.exists(PDB_DIR):
            for f in os.listdir(PDB_DIR):
                if gene_name.lower() in f.lower() and f.endswith('.pdb'):
                    pdb_filepath = os.path.join(PDB_DIR, f)
                    # Extract PDB ID dynamically
                    parts = re.split(r'[_ -]', os.path.splitext(f)[0])
                    for part in parts:
                        if len(part) >= 4 and part.lower() != gene_name.lower():
                            pdb_id = part.lower().replace('pdb', '')
                            break
                    break
                    
        if pdb_filepath:
            print(f"  -> 🔹 Matched PDB File: {os.path.basename(pdb_filepath)}")
            buried_set, ss_map = extract_pdb_data(pdb_filepath)

        frust_file = None
        for f in os.listdir(frust_dir):
            f_lower = f.lower()
            if f_lower.endswith('.csv') or f_lower.endswith('.tsv') or f_lower.endswith('.txt'):
                if gene_name.lower() in f_lower:
                    frust_file = os.path.join(frust_dir, f); break
                if pdb_id and pdb_id in f_lower:
                    frust_file = os.path.join(frust_dir, f); break

        if frust_file:
            print(f"  -> 🔹 Matched AWSEM File: {os.path.basename(frust_file)}")
            frust_data = parse_frustration_robust(frust_file)
        else:
            print(f"  -> ⚠️ No AWSEM file found for {gene_name} (SASA Fallback Active)")

        protein_length = len(aa_seq)
        
        residues = []
        for idx, (codon, aa) in enumerate(zip(codons, aa_seq)):
            res_num = idx + 1
            residues.append({
                'num': res_num, 'codon': codon, 'aa': aa,
                'is_rare': codon in RARE_CODONS_TO_FIND, 'is_cys': codon in CYSTEINE_CODONS, 'is_nglyc': idx in nglyc_indices,
                'is_buried': res_num in buried_set, 'ss': ss_map.get(res_num, 'L'),
                'hf': frust_data.get(res_num, {}).get('hf', 0), 'mf': frust_data.get(res_num, {}).get('mf', 0)
            })

        # --- Scan for Hotspots ---
        hotspots = []
        for i in range(len(residues) - WINDOW_SIZE + 1):
            window = residues[i:i + WINDOW_SIZE]
            
            if not frust_data:
                score = sum(5 for r in window if not r['is_buried'] and r['ss'] == 'L')
            else:
                score = sum(r['hf'] for r in window)
                
            buried_count = sum(1 for r in window if r['is_buried'])
            cys_count = sum(1 for r in window if r['is_cys'])
            exposed_pct = int(((WINDOW_SIZE - buried_count) / WINDOW_SIZE) * 100)
            
            if score > 0:
                hotspots.append({
                    'start': window[0]['num'], 'end': window[-1]['num'], 
                    'score': score, 'exposed_pct': exposed_pct, 'window_res': window,
                    'seq': "".join(r['aa'] for r in window), 'ss': "".join(r['ss'] for r in window),
                    'rare_count': sum(1 for r in window if r['is_rare']),
                    'cys_count': cys_count, 'nglyc_count': sum(1 for r in window if r['is_nglyc']) // 3
                })

        hotspots.sort(key=lambda x: x['score'], reverse=True)
        
        distinct_spots = []
        for spot in hotspots:
            if not any(abs(spot['start'] - d['start']) < 8 for d in distinct_spots):
                distinct_spots.append(spot)
            if len(distinct_spots) >= max(5, math.ceil(protein_length * 0.01)): break

        print(f"   📊 Displaying {len(distinct_spots)} Target Candidates.\n")

        # --- HTML Generator ---
        html_output += f"<div class='protein-card'>\n<h2>{gene_name} {f'(PDB: {pdb_id.upper()})' if pdb_id else ''}</h2>"
        html_output += f"<p><b>Protein Length:</b> {protein_length} aa</p>"
        
        html_output += f"<h3>Top Distinct Epitope Candidate Regions</h3><table><tr><th>Rank</th><th>Residue Range</th><th>Sequence Map</th><th>Profile</th><th>Exposed %</th><th>Total Red Contacts</th><th>Genetic Features</th><th>Recommended Tag Swap</th></tr>"
        
        for rank, spot in enumerate(distinct_spots, 1):
            raw_tag = recommend_best_tag(spot['seq'], spot['ss'], spot['exposed_pct'])
            profile = calculate_hydrophobicity(spot['seq'])
            
            exp_val = spot['exposed_pct']
            if 15 <= exp_val <= 30: exp_color = "#1e8e3e"
            elif (10 <= exp_val < 15) or (30 < exp_val <= 45): exp_color = "#00a3a3"
            else: exp_color = "#d93025"
                
            badges = []
            if spot['nglyc_count'] > 0: badges.append(f"<div class='cryptic-badge'>⭐ {spot['nglyc_count']} N-Glyc Site(s)</div>")
            if spot['cys_count'] > 0: badges.append(f"<div class='cys-warn-badge'>⚠️ {spot['cys_count']} Cysteine(s)</div>")
            if spot['rare_count'] > 0: badges.append(f"<div class='warn-badge'>⚠️ {spot['rare_count']} Rare Codon(s)</div>")
            badges_html = "".join(badges) if badges else "<span style='color:#888; font-size:12px;'>Standard</span>"
            
            contacts_label = f"{spot['score']}" if frust_data else "N/A (SASA Proxy)"
            
            # Re-apply color classes to tags!
            tag_class = "tag-strep"
            if "ALFA" in raw_tag: tag_class = "tag-alfa"
            elif "FLAG" in raw_tag: tag_class = "tag-flag"
            elif "HA" in raw_tag: tag_class = "tag-ha"
            elif "Myc" in raw_tag: tag_class = "tag-cmyc"
            elif "V5" in raw_tag: tag_class = "tag-v5"
            elif "Spot" in raw_tag: tag_class = "tag-spot"
            tag_badge = f"<span class='tag-block {tag_class}'>{raw_tag}</span>"
            
            # Apply strict individual letter coloring for the sequence inside the table!
            colored_seq_html = ""
            for r in spot['window_res']:
                cls_list = []
                if r['is_nglyc']: cls_list.append("bg-blue")
                elif r['is_cys']: cls_list.append("bg-green")
                elif r['hf'] > 2 and r['hf'] > r['mf']: cls_list.append("high-frust")
                elif r['mf'] > 2 and r['mf'] > r['hf']: cls_list.append("min-frust")
                else: cls_list.append("neutral")
                
                colored_seq_html += f"<span class='{' '.join(cls_list)}'><b>{r['aa']}</b></span>"
            
            html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td style='font-family:monospace; font-size:16px; letter-spacing:1px;'>{colored_seq_html}</td><td>{profile}</td><td style='color:{exp_color}; font-weight:900;'>{exp_val}%</td><td>{contacts_label}</td><td>{badges_html}</td><td>{tag_badge}</td></tr>"
            
        html_output += "</table>"
        html_output += "<h3>Full Sequence Color Map</h3><div class='seq-container'>"
        
        CHARS_PER_LINE = 60
        for i in range(0, protein_length, CHARS_PER_LINE):
            chunk = residues[i:i + CHARS_PER_LINE]
            
            ruler_line = "".join([f"{i + j + 10:>10} " for j in range(0, len(chunk), 10)])
            html_output += f"<div class='ruler'>{ruler_line}</div>"
            
            seq_line = ""
            ss_line = ""
            
            for j, r in enumerate(chunk):
                aa_char = r['aa']
                
                if r['is_buried']:
                    aa_char = f"<span class='buried'>{aa_char}</span>"
                
                color_class = "neutral"
                if r['is_nglyc']: color_class = "bg-blue"
                elif r['is_cys']: color_class = "bg-green"
                elif r['hf'] > 2 and r['hf'] > r['mf']: color_class = "high-frust"
                elif r['mf'] > 2 and r['mf'] > r['hf']: color_class = "min-frust"
                    
                codon_warn = " | ⚠️ RARE CODON" if r['is_rare'] else ""
                buried_tooltip = "Buried" if r['is_buried'] else "Exposed"
                tooltip = f"Codon: {r['codon']}{codon_warn} | Res {r['num']}: {r['hf']} Red Contacts | {buried_tooltip} | Struct: {r['ss']}"
                
                if color_class in ["high-frust", "min-frust"]:
                    span = f"<span class='{color_class}' title='{tooltip}'><b>{aa_char}</b></span>"
                else:
                    span = f"<span class='{color_class}' title='{tooltip}'>{aa_char}</span>"
                    
                seq_line += span
                ss_line += r['ss']
                
                if (j + 1) % 10 == 0:
                    seq_line += " "
                    ss_line += " "
                    
            html_output += f"<div class='seq-row'>{seq_line}<br><span style='color:#555;'>{ss_line}</span></div>"
                
        html_output += "</div></div>\n"

html_output += "</body></html>"

output_folder = os.path.join(os.path.dirname(fasta_dir), "Integrated_Analysis_Output")
if not os.path.exists(output_folder): os.makedirs(output_folder)
report_filename = os.path.join(output_folder, "Cryptic_and_Sequence_Master_Report.html")

with open(report_filename, "w") as f:
    f.write(html_output)

print("=" * 70)
print(f"🎉 Process Complete! Saved dashboard to: '{report_filename}'")