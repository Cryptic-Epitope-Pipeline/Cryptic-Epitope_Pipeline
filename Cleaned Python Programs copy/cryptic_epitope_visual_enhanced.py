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

# Bypass Firewall certificate issues for PDB downloads
try:
    ssl._create_default_https_context = ssl._create_unverified_context
except AttributeError:
    pass

# ==========================================
# 1. SETTINGS & THRESHOLDS
# ==========================================
SCRIPT_NAME = "cryptic_epitope_visual_enhanced.py"
TARGET_DIR = "frustration_results"
PDB_DIR = "matching_pdbs_to_fastas"
FASTA_DIR = "My_Gene_Sequences"
WINDOW_SIZE = 12

if not os.path.exists(PDB_DIR):
    os.makedirs(PDB_DIR)

MAX_ASA = {
    'A': 121.0, 'R': 265.0, 'N': 187.0, 'D': 187.0, 'C': 148.0,
    'Q': 214.0, 'E': 214.0, 'G': 97.0, 'H': 216.0, 'I': 195.0,
    'L': 191.0, 'K': 230.0, 'M': 203.0, 'F': 228.0, 'P': 154.0,
    'S': 143.0, 'T': 163.0, 'W': 264.0, 'Y': 255.0, 'V': 165.0
}

RARE_CODONS_TO_FIND = {"ATA", "GTA", "CAT", "TCG", "CCG", "ACG", "CTA", "CTG", "GCG", "CAA", "TCA", "CGT", "TTA", "CGA", "AGT", "AGA"}

# ==========================================
# 2. FOLDER DISCOVERY & EPITOPE ENGINE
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

def recommend_best_tag(seq, ss_str, exposure_pct):
    h_count = ss_str.count('H')
    b_count = ss_str.count('B')
    valid_len = len(ss_str.replace('-', ''))
    
    struct_type = "Loop"
    if valid_len > 0:
        if h_count / valid_len > 0.4: struct_type = "Helix"
        elif b_count / valid_len > 0.4: struct_type = "Sheet"
        
    seq_upper = seq.upper()
    acidic_count = seq_upper.count('D') + seq_upper.count('E')
    is_acidic = (acidic_count / len(seq)) > 0.25
    
    if struct_type == "Helix":
        return "ALFA (SRLEEELRRRLTE)"
    elif struct_type == "Sheet":
        return "Spot (PDRVRAVSHWSS)" if exposure_pct > 30 else "Strep II (WSHPQFEK)"
    else:
        if exposure_pct > 40:
            return "V5 (GKPIPNPLLGLDST)" if is_acidic else "FLAG (DYKDDDDK)"
        else:
            return "HA (YPYDVPDYA) or c-Myc (EQKLISEEDL)"

def calculate_hydrophobicity(seq):
    hydrophobic = ['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W']
    count = sum(1 for aa in seq.upper() if aa in hydrophobic)
    pct = (count / len(seq)) * 100
    if pct > 50: return "Hydrophobic"
    elif pct < 30: return "Hydrophilic"
    else: return "Mixed"

# ==========================================
# 3. HTML BOILERPLATE & LEGEND
# ==========================================
html_output = f"""
<html>
<head>
    <title>Cryptic Epitope Candidates Report (Enhanced Visuals)</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; }}
        .protein-card {{ background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }}
        
        /* Enforce a totally rigid 1-to-1 character grid */
        .seq-container {{ 
            font-family: 'Consolas', 'Courier New', Courier, monospace; 
            font-size: 15px; 
            background: #f0f0f0; 
            padding: 15px; 
            border-radius: 4px; 
            overflow-x: auto; 
            white-space: pre; 
            line-height: 1.6;
        }}
        
        /* Force every character block to occupy exactly 10.5px width, regardless of font-weight */
        .seq-container span {{
            display: inline-block;
            width: 10.5px;
            text-align: center;
        }}
        
        .ruler {{ 
            color: #888; 
            margin-bottom: 2px; 
            font-weight: bold; 
        }}
        .seq-row {{ margin-bottom: 15px; }}
        
        .high-frust {{ color: #d93025; font-weight: bold; }}
        .min-frust {{ color: #0b8043; font-weight: bold; }}
        .neutral {{ color: #5f6368; }}
        
        .bg-blue {{ background-color: #bbdefb; border-radius: 2px; }}
        .bg-green {{ background-color: #c8e6c9; border-radius: 2px; }}
        .buried {{ border-bottom: 3px solid #000; display: inline-block; width: 100%; text-align: center; }}
        
        h1 {{ color: #202124; }}
        h2 {{ color: #1a73e8; border-bottom: 2px solid #e8eaed; padding-bottom: 5px; margin-bottom: 5px; }}
        table {{ border-collapse: collapse; width: 100%; margin-top: 10px; }}
        th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
        th {{ background-color: #f1f3f4; color: #333; }}
        
        .legend-box {{ background-color: #e8f0fe; padding: 15px; border-left: 5px solid #1a73e8; margin-bottom: 30px; border-radius: 4px; line-height: 1.5;}}
        .script-info {{ background-color: #2b2b2b; color: #4ade80; padding: 10px 15px; border-radius: 4px; font-family: monospace; font-size: 13px; margin-bottom: 20px; }}
        
        .tag-block {{ display: inline-block; padding: 4px 8px; border-radius: 4px; font-weight: bold; font-size: 13px; text-align: center;}}
        .tag-alfa {{ background-color: #f3e5f5; color: #6a1b9a; border: 1px solid #d1c4e9; }}
        .tag-flag {{ background-color: #fff3e0; color: #e65100; border: 1px solid #ffe0b2; }}
        .tag-ha {{ background-color: #e3f2fd; color: #0d47a1; border: 1px solid #bbdefb; }}
        .tag-cmyc {{ background-color: #ffebee; color: #c62828; border: 1px solid #ffcdd2; }}
        .tag-v5 {{ background-color: #e8f5e9; color: #1b5e20; border: 1px solid #c8e6c9; }}
        .tag-spot {{ background-color: #fce4ec; color: #880e4f; border: 1px solid #f8bbd0; }}
        .tag-strep {{ background-color: #eceff1; color: #37474f; border: 1px solid #cfd8dc; }}
    </style>
</head>
<body>
    <h1>🧬 Cryptic Epitope Discovery Report</h1>
    
    <div class="script-info">
        <b>[System]</b> Execution Script: {SCRIPT_NAME}<br>
        <b>[Input]</b> Frustration Directory: {TARGET_DIR}<br>
        <b>[Input]</b> PDB Directory: {PDB_DIR}<br>
        <b>[Input]</b> FASTA Directory: {FASTA_DIR}
    </div>
    
    <div class="legend-box">
        <p>• <b>Target regions</b> are <span class="high-frust">Highly Frustrated (Red)</span> zones inside active domains.</p>
        <p>• <b>Visual Flags:</b> <b><span class="bg-blue">Blue Background = N-Glycosylation</span></b> | <b><span class="bg-green">Green Background = Cysteine</span></b>.</p>
        <p>• <b>Buried residues</b> (&lt;20% Exposed) are highlighted with a <b><span class="buried">thick black underline</span></b> in the sequence map.</p>
        <p>• <b>Secondary Structure</b>: <b>H</b> = Helix, <b>B</b> = Beta Sheet, <b>L</b> = Loop.</p>
        <p style="font-size: 12px; color: #666; margin-top: 5px;"><i>*Hover your mouse over any amino acid in the map to see its exact DNA Codon and Rare Codon warnings!</i></p>
        <hr style="border: 0; border-top: 1px solid #bbdefb; margin: 10px 0;">
        <p>• <b>Surface Exposure Thresholds (SASA Goldilocks Zones):</b></p>
        <p style="margin-left: 15px; font-size: 13px;">
            - <span style="color:#d93025; font-weight:bold;">Red (0%-10%)</span>: Too buried (high risk of protein denaturation and insolubility).<br>
            - <span style="color:#00a3a3; font-weight:bold;">Cyan (10%-15%)</span>: Borderline buried.<br>
            - <span style="color:#1e8e3e; font-weight:bold;">Green (15%-30%)</span>: <b>The Goldilocks Zone</b>.<br>
            - <span style="color:#00a3a3; font-weight:bold;">Cyan (30%-45%)</span>: Borderline exposed.<br>
            - <span style="color:#d93025; font-weight:bold;">Red (45%-100%)</span>: Too exposed (high risk of targeting normal proteins on healthy tissue).
        </p>
    </div>
"""

# ==========================================
# 4. HELPER: CALCULATE PDB DATA
# ==========================================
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
                is_helix = False
                if idx + 3 < n_res and (ca_residues[idx][1] - ca_residues[idx+3][1]).norm() < 6.2: is_helix = True
                if idx - 3 >= 0 and (ca_residues[idx][1] - ca_residues[idx-3][1]).norm() < 6.2: is_helix = True
                
                is_sheet = False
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
                    neighbors_h = sum(1 for offset in [-2, -1, 1, 2] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "H")
                    smoothed_ss[idx] = "H" if neighbors_h >= 2 else "L"
                elif char == "B":
                    neighbors_b = sum(1 for offset in [-1, 1] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "B")
                    smoothed_ss[idx] = "B" if neighbors_b >= 1 else "L"
            
            for idx, (res_num, _) in enumerate(ca_residues):
                ss_map[res_num] = smoothed_ss[idx]
                
        for chain in model.get_chains():
            for residue in chain:
                if residue.id[0] != " ": continue
                res_name = residue.resname
                res_num = residue.id[1]
                aa_1 = seq1(res_name)
                
                if aa_1 == 'X' or aa_1 not in MAX_ASA: continue
                rsa = residue.sasa / MAX_ASA[aa_1]
                if rsa < 0.20:
                    buried_res_nums.add(res_num)
                    
    except Exception as e:
        print(f"  [PDB Parsing Error] Failed on {pdb_filepath}: {e}")
        
    return buried_res_nums, ss_map


# ==========================================
# 5. MAIN ANALYSIS LOOP
# ==========================================
actual_frust_dir = find_folder_fast_and_insensitive(TARGET_DIR) or TARGET_DIR
actual_pdb_dir = find_folder_fast_and_insensitive(PDB_DIR) or PDB_DIR
actual_fasta_dir = find_folder_fast_and_insensitive(FASTA_DIR)

pdb_to_gene = {}
if os.path.exists(actual_pdb_dir):
    for f in os.listdir(actual_pdb_dir):
        if f.endswith(".pdb"):
            base = f.replace(".pdb", "")
            parts = base.split("_")
            if len(parts) >= 2:
                p_id = parts[-1].lower()
                g_name = "_".join(parts[:-1]).upper()
                clean_pid = p_id[3:] if p_id.startswith("pdb") else p_id
                pdb_to_gene[clean_pid] = g_name

data_files = []
if os.path.exists(actual_frust_dir):
    search_pattern = os.path.join(actual_frust_dir, "**", "*_mutational*")
    data_files = glob.glob(search_pattern, recursive=True)
data_files = [f for f in data_files if os.path.isfile(f)]
data_files = list(set(data_files))

if not data_files:
    print(f"\n❌ Error: Could not find any '_mutational' files inside '{actual_frust_dir}'.")
    exit()

print(f"🔍 Analyzing {len(data_files)} structural profiles from '{actual_frust_dir}'...")
print("=" * 70)


for file in data_files:
    filename_base = os.path.basename(file).replace("_mutational", "").replace(".pdb", "")
    
    parts = filename_base.lower().split("_")
    pdb_id = None
    for part in reversed(parts):
        if part.startswith("pdb") and len(part) == 7:
            pdb_id = part[3:]
            break
        elif len(part) == 4 and re.match(r'^[0-9][a-z0-9]{3}$', part):
            pdb_id = part
            break
            
    if pdb_id and pdb_id.lower() in pdb_to_gene:
        gene_name = pdb_to_gene[pdb_id.lower()]
    elif "_" in filename_base:
        gene_name = filename_base.split("_")[0].upper()
    else:
        gene_name = "Unknown Gene"
        
    display_title = f"{gene_name} (PDB: {pdb_id.upper()})" if pdb_id else gene_name
    buried_set = set()
    ss_map = {}
    
    if pdb_id:
        pdb_filepath = None
        if os.path.exists(actual_pdb_dir):
            for f in os.listdir(actual_pdb_dir):
                if f.lower().endswith('.pdb') and pdb_id.lower() in f.lower():
                    pdb_filepath = os.path.join(actual_pdb_dir, f)
                    break
        
        if not pdb_filepath:
            pdb_filename = f"{pdb_id}.pdb"
            pdb_filepath = os.path.join(actual_pdb_dir, pdb_filename)
            url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
            try:
                urllib.request.urlretrieve(url, pdb_filepath)
            except Exception:
                pass
                
        if os.path.exists(pdb_filepath):
            buried_set, ss_map = extract_pdb_data(pdb_filepath)

    residue_stats = {}
    processed_pairs = set()
    primary_chain = None
    
    with open(file, 'r', encoding='utf-8', errors='replace') as f:
        raw_text = f.read()
    
    lines = raw_text.replace('\r\n', '\n').replace('\r', '\n').split('\n')
    lines = [l.strip() for l in lines if l.strip()]
        
    if len(lines) <= 1: 
        continue
    
    header_line = lines[0].replace('"', '')
    delimiter = "," if "," in header_line else None
    headers = [h.strip().lower() for h in (header_line.split(",") if delimiter else header_line.split())]
    
    try:
        res1_col = headers.index('res1')
        res2_col = headers.index('res2')
        aa1_col = headers.index('aa1')
        aa2_col = headers.index('aa2')
        chain1_col = headers.index('chainres1') if 'chainres1' in headers else -1
        chain2_col = headers.index('chainres2') if 'chainres2' in headers else -1
        
        if 'frststate' in headers: state_col = headers.index('frststate')
        elif 'welltype' in headers: state_col = headers.index('welltype')
        else: raise ValueError()
    except ValueError:
        continue
        
    for line in lines[1:]:
        parts = [p.strip(' "') for p in (line.split(",") if delimiter else line.split())]
        offset = max(0, len(parts) - len(headers))
        if res1_col + offset >= len(parts) or state_col + offset >= len(parts): 
            continue
            
        try:
            r1 = int(float(parts[res1_col + offset]))
            r2 = int(float(parts[res2_col + offset]))
            a1 = parts[aa1_col + offset]
            a2 = parts[aa2_col + offset]
            well = parts[state_col + offset].lower()
            
            c1 = parts[chain1_col + offset].strip().upper() if chain1_col != -1 else 'A'
            c2 = parts[chain2_col + offset].strip().upper() if chain2_col != -1 else 'A'
            
            if primary_chain is None: primary_chain = c1
            if c1 != primary_chain or c2 != primary_chain: continue 
                
            pair_key = (min(r1, r2), max(r1, r2))
            if pair_key in processed_pairs: continue
            processed_pairs.add(pair_key)
            
            if r1 not in residue_stats: residue_stats[r1] = {'num': r1, 'aa': a1, 'mf': 0, 'hf': 0}
            if r2 not in residue_stats: residue_stats[r2] = {'num': r2, 'aa': a2, 'mf': 0, 'hf': 0}
            
            if "highly" in well:
                residue_stats[r1]['hf'] += 1
                residue_stats[r2]['hf'] += 1
            elif "minimally" in well:
                residue_stats[r1]['mf'] += 1
                residue_stats[r2]['mf'] += 1
        except (ValueError, IndexError):
            continue
            
    residues = [residue_stats[k] for k in sorted(residue_stats.keys())]
    protein_length = len(residues)
    
    if protein_length == 0: 
        continue

    dna_sequence = ""
    if actual_fasta_dir:
        for f in os.listdir(actual_fasta_dir):
            if f.lower().startswith(gene_name.lower()) and (f.endswith('.fasta') or f.endswith('.fa')):
                fasta_path = os.path.join(actual_fasta_dir, f)
                for record in SeqIO.parse(fasta_path, "fasta"):
                    dna_sequence = str(record.seq).upper()
                    break
                break

    nglyc_nums = set()
    for i in range(len(residues) - 2):
        r1, r2, r3 = residues[i], residues[i+1], residues[i+2]
        if r2['num'] == r1['num']+1 and r3['num'] == r2['num']+1:
            if r1['aa'] == 'N' and r2['aa'] != 'P' and r3['aa'] in ['S', 'T']:
                nglyc_nums.update([r1['num'], r2['num'], r3['num']])

    for r in residues:
        r['is_buried'] = (r['num'] in buried_set)
        r['ss'] = ss_map.get(r['num'], 'L')
        r['is_cys'] = (r['aa'] == 'C')
        r['is_nglyc'] = (r['num'] in nglyc_nums)
        
        r['codon'] = ""
        r['is_rare'] = False
        if dna_sequence:
            idx = (r['num'] - 1) * 3
            if idx >= 0 and idx + 3 <= len(dna_sequence):
                codon = dna_sequence[idx:idx+3]
                r['codon'] = codon
                if codon in RARE_CODONS_TO_FIND:
                    r['is_rare'] = True

    dynamic_top_n = max(3, math.ceil(protein_length * 0.01))
    print(f"   📊 Protein Processed: {display_title} ({protein_length} aa)")
    
    hotspots = []
    for i in range(len(residues) - WINDOW_SIZE + 1):
        window = residues[i:i + WINDOW_SIZE]
        score = sum(r['hf'] for r in window)
        
        buried_count = sum(1 for r in window if r['is_buried'])
        exposed_pct = int(((WINDOW_SIZE - buried_count) / WINDOW_SIZE) * 100)
        
        seq_str = "".join(r['aa'] for r in window)
        ss_str = "".join(r['ss'] for r in window)
        
        hotspots.append({
            'start': window[0]['num'], 
            'end': window[-1]['num'], 
            'score': score, 
            'seq': seq_str,
            'ss': ss_str,
            'exposed_pct': exposed_pct
        })
    
    hotspots.sort(key=lambda x: x['score'], reverse=True)
    
    distinct_spots = []
    for spot in hotspots:
        is_overlapping = False
        for d_spot in distinct_spots:
            if abs(spot['start'] - d_spot['start']) < 8:
                is_overlapping = True
                break
        if not is_overlapping:
            distinct_spots.append(spot)
        if len(distinct_spots) >= dynamic_top_n: break

    # --- HTML Generator ---
    html_output += f"<div class='protein-card'>\n<h2>{display_title}</h2>"
    html_output += f"<p><b>Protein Length:</b> {protein_length} aa</p>"
    
    html_output += f"<h3>Top Distinct Epitope Candidate Regions</h3><table><tr><th>Rank</th><th>Residue Range</th><th>Sequence</th><th>Profile</th><th>Exposed %</th><th>Total Red Contacts</th><th>Recommended Tag Swap</th></tr>"
    
    for rank, spot in enumerate(distinct_spots, 1):
        raw_tag = recommend_best_tag(spot['seq'], spot['ss'], spot['exposed_pct'])
        profile = calculate_hydrophobicity(spot['seq'])
        
        exp_val = spot['exposed_pct']
        if 15 <= exp_val <= 30:
            exp_color = "#1e8e3e"  
        elif (10 <= exp_val < 15) or (30 < exp_val <= 45):
            exp_color = "#00a3a3"  
        else:
            exp_color = "#d93025"  
            
        tag_class = "tag-strep"
        if "ALFA" in raw_tag: tag_class = "tag-alfa"
        elif "FLAG" in raw_tag: tag_class = "tag-flag"
        elif "HA" in raw_tag: tag_class = "tag-ha"
        elif "Myc" in raw_tag: tag_class = "tag-cmyc"
        elif "V5" in raw_tag: tag_class = "tag-v5"
        elif "Spot" in raw_tag: tag_class = "tag-spot"
        
        tag_badge = f"<span class='tag-block {tag_class}'>{raw_tag}</span>"
        
        html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td class='high-frust'><b>{spot['seq']}</b></td><td>{profile}</td><td style='color:{exp_color}; font-weight:900;'>{exp_val}%</td><td>{spot['score']}</td><td>{tag_badge}</td></tr>"
        
    html_output += "</table>"
    html_output += "<h3>Full Sequence Color Map</h3><div class='seq-container'>"
    
    CHARS_PER_LINE = 60
    for i in range(0, protein_length, CHARS_PER_LINE):
        chunk = residues[i:i + CHARS_PER_LINE]
        if not chunk: continue
        
        # --- pixel-PERFECT ALIGNED GRID LOGIC ---
        line_data = [] # Stores (data, res_num, is_separator)
        last_res_num = chunk[0]['num'] - 1
        
        # 1. Build strict matrix map
        for r in chunk:
            res_num = r['num']
            # Fill gaps with spaces/dashes
            if res_num > last_res_num + 1:
                for gap_num in range(last_res_num + 1, res_num):
                    line_data.append(('-', gap_num, False))
                    if gap_num % 10 == 0:
                        line_data.append((' ', gap_num, True))
            
            line_data.append((r, res_num, False))
            if res_num % 10 == 0:
                line_data.append((' ', res_num, True))
                
            last_res_num = res_num
            
        # 2. Build the Ruler Line using structural span tags
        ruler_line = ""
        ruler_matrix = [" "] * len(line_data)
        
        for idx, item in enumerate(line_data):
            val, r_num, is_sep = item
            if not is_sep and r_num % 10 == 0:
                ruler_matrix[idx] = "|"
                num_str = str(r_num)
                # Left-align numbers behind the '|' indicator
                if idx >= len(num_str):
                    for c_idx, char in enumerate(num_str):
                        ruler_matrix[idx - len(num_str) + c_idx] = char
                else:
                    for c_idx, char in enumerate(num_str):
                        if idx + 1 + c_idx < len(ruler_matrix):
                            ruler_matrix[idx + 1 + c_idx] = char
                            
        # Wrap every single ruler char in identical span structures to avoid CSS scaling drift
        for char in ruler_matrix:
            ruler_line += f"<span>{char}</span>"
        
        # 3. Build Sequence and SS Lines with identical character structures
        seq_line = ""
        ss_line = ""
        
        for item in line_data:
            val, r_num, is_sep = item
            
            if is_sep:
                seq_line += "<span> </span>"
                ss_line += "<span> </span>"
            elif val == '-':
                seq_line += "<span style='color:#ccc;'>-</span>"
                ss_line += "<span> </span>"
            else:
                r = val
                aa_char = r['aa']
                if r['is_buried']:
                    aa_char = f"<span class='buried'>{aa_char}</span>"
                
                color_class = "neutral"
                if r['hf'] > 2 and r['hf'] > r['mf']: color_class = "high-frust"
                elif r['mf'] > 2 and r['mf'] > r['hf']: color_class = "min-frust"
                
                bg_class = ""
                if r['is_nglyc']: bg_class = " bg-blue"
                elif r['is_cys']: bg_class = " bg-green"
                    
                buried_tooltip = "Buried" if r['is_buried'] else "Exposed"
                rare_txt = f" | ⚠️ RARE CODON ({r['codon']})" if r['is_rare'] else (f" | Codon: {r['codon']}" if r['codon'] else "")
                tooltip = f"Res {r_num}: {r['hf']} Red Contacts | {buried_tooltip} | Struct: {r['ss']}{rare_txt}"
                
                if color_class != "neutral" or bg_class != "":
                    # Added 'font-weight: bold' directly to the SPAN style rather than <b> tags to prevent width shift
                    span = f"<span class='{color_class}{bg_class}' style='font-weight:bold;' title='{tooltip}'>{aa_char}</span>"
                else:
                    span = f"<span class='{color_class}{bg_class}' title='{tooltip}'>{aa_char}</span>"
                    
                seq_line += span
                ss_line += f"<span>{r['ss']}</span>"
                
        html_output += f"<div class='ruler'>{ruler_line}</div>"
        html_output += f"<div class='seq-row'>{seq_line}<br><span style='color:#555;'>{ss_line}</span></div>"
            
    html_output += "</div></div>\n"

html_output += "</body></html>"

report_filename = "Cryptic_Epitopes_Report_FIXED.html"
with open(report_filename, "w") as f:
    f.write(html_output)

print("=" * 70)
print(f"🎉 Process Complete! Saved corrected dashboard to: '{report_filename}'")