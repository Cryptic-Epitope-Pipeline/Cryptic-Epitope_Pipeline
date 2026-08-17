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
TARGET_DIR = "cryptic_hotspot_targets"
PDB_DIR = "pdbs_for_hotspot_analysis"
WINDOW_SIZE = 12  

if not os.path.exists(PDB_DIR):
    os.makedirs(PDB_DIR)

MAX_ASA = {
    'A': 121.0, 'R': 265.0, 'N': 187.0, 'D': 187.0, 'C': 148.0,
    'Q': 214.0, 'E': 214.0, 'G': 97.0, 'H': 216.0, 'I': 195.0,
    'L': 191.0, 'K': 230.0, 'M': 203.0, 'F': 228.0, 'P': 154.0,
    'S': 143.0, 'T': 163.0, 'W': 264.0, 'Y': 255.0, 'V': 165.0
}

# ==========================================
# 2. EPITOPE RECOMMENDATION ENGINE
# ==========================================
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
html_output = """
<html>
<head>
    <title>Cryptic Epitope Candidates Report (with SASA & DSSP)</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; }
        .protein-card { background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }
        .seq-container { font-family: 'Courier New', Courier, monospace; font-size: 14px; background: #f0f0f0; padding: 15px; border-radius: 4px; overflow-x: auto; white-space: pre; line-height: 1.5;}
        .ruler { color: #888; font-size: 12px; margin-bottom: 2px; }
        .seq-row { margin-bottom: 15px; }
        
        .high-frust { color: #d93025; font-weight: bold; }
        .min-frust { color: #0b8043; font-weight: 900; } /* Thick bold green */
        .neutral { color: #5f6368; }
        
        /* Thick 3px Black Underline for Buried Residues */
        .buried { border-bottom: 3px solid #000; padding-bottom: 1px; display: inline-block; line-height: 0.9; }
        
        h1 { color: #202124; }
        h2 { color: #1a73e8; border-bottom: 2px solid #e8eaed; padding-bottom: 5px; }
        table { border-collapse: collapse; width: 100%; margin-top: 10px; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #f1f3f4; color: #333; }
        .tag-rec { color: #0056b3; font-weight: bold; }
        .legend-box { background-color: #e8f0fe; padding: 15px; border-left: 5px solid #1a73e8; margin-bottom: 30px; border-radius: 4px; }
    </style>
</head>
<body>
    <h1>🧬 Cryptic Epitope Discovery Report</h1>
    
    <div class="legend-box">
        <p>• <b>Target regions</b> are <span class="high-frust">Highly Frustrated (Red)</span> zones inside active domains.</p>
        <p>• <b>Buried residues</b> (&lt;20% Exposed) are highlighted with a <b><span class="buried">thick black underline</span></b> in the sequence map.</p>
        <p>• <b>Secondary Structure</b> (calculated geometrically from PDB) is printed below the sequence: <b>H</b> = Helix, <b>B</b> = Beta Sheet, <b>L</b> = Loop.</p>
    </div>
"""

# ==========================================
# 4. HELPER: CALCULATE PDB DATA (SASA & GEOMETRIC SS)
# ==========================================
def extract_pdb_data(pdb_filepath):
    buried_res_nums = set()
    ss_map = {}
    
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    
    try:
        structure = parser.get_structure("protein", pdb_filepath)
        model = structure[0]
        
        # Calculate SASA
        sr.compute(structure, level="R")
        
        # --- PURE-PYTHON GEOMETRIC SECONDARY STRUCTURE CLASSIFIER ---
        # Bypasses the need for the external compiled DSSP/mkdssp command-line tool
        for chain in model.get_chains():
            ca_residues = []
            for residue in chain:
                if residue.id[0] == " " and "CA" in residue:
                    ca_residues.append((residue.id[1], residue["CA"].get_vector()))
            
            n_res = len(ca_residues)
            raw_ss = ["L"] * n_res
            
            for idx in range(n_res):
                is_helix = False
                # Alpha helices have tight ca_i -> ca_i+3 spacing (~5 to 6 Å)
                if idx + 3 < n_res:
                    d3 = (ca_residues[idx][1] - ca_residues[idx+3][1]).norm()
                    if d3 < 6.2: is_helix = True
                if idx - 3 >= 0:
                    d3_prev = (ca_residues[idx][1] - ca_residues[idx-3][1]).norm()
                    if d3_prev < 6.2: is_helix = True
                
                # Beta sheets are extended: ca_i -> ca_i+2 is ~6.6 Å, ca_i -> ca_i+3 is > 8.0 Å
                is_sheet = False
                if idx + 2 < n_res:
                    d2 = (ca_residues[idx][1] - ca_residues[idx+2][1]).norm()
                    d3 = (ca_residues[idx][1] - ca_residues[idx+3][1]).norm() if idx + 3 < n_res else 9.0
                    if d2 > 6.0 and d3 > 7.5: is_sheet = True
                
                if is_helix:
                    raw_ss[idx] = "H"
                elif is_sheet:
                    raw_ss[idx] = "B"
            
            # Smooth structural assignments (Helices must be >=3 residues, Sheets >=2)
            smoothed_ss = ["L"] * n_res
            for idx in range(n_res):
                char = raw_ss[idx]
                if char == "H":
                    neighbors_h = sum(1 for offset in [-2, -1, 1, 2] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "H")
                    smoothed_ss[idx] = "H" if neighbors_h >= 2 else "L"
                elif char == "B":
                    neighbors_b = sum(1 for offset in [-1, 1] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "B")
                    smoothed_ss[idx] = "B" if neighbors_b >= 1 else "L"
            
            # Populate our ss_map
            for idx, (res_num, _) in enumerate(ca_residues):
                ss_map[res_num] = smoothed_ss[idx]

        # Scan ALL chains for buried residues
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
POSSIBLE_DIRS = [TARGET_DIR, "cryptic_hotspots", "cryptic_hotspots_folder", "."]
actual_target_dir = None
txt_files = []

for d in POSSIBLE_DIRS:
    if os.path.exists(d):
        search_path = os.path.join(d, "*_residue_data.txt")
        found = glob.glob(search_path)
        if found:
            actual_target_dir = d
            txt_files = found
            break

if not actual_target_dir or not txt_files:
    print("\n❌ Error: Could not find any '_residue_data.txt' files.")
    exit()

print(f"🔍 Analyzing {len(txt_files)} target files from '{actual_target_dir}'...")
print("=" * 70)

for file in txt_files:
    filename_base = os.path.basename(file).replace("_residue_data.txt", "")
    protein_name = filename_base
    
    parts = filename_base.lower().split("_")
    pdb_id = None
    for part in reversed(parts):
        if part.startswith("pdb") and len(part) == 7:
            pdb_id = part[3:]
            break
        elif len(part) == 4 and re.match(r'^[0-9][a-z0-9]{3}$', part):
            pdb_id = part
            break

    buried_set = set()
    ss_map = {}
    
    if pdb_id:
        pdb_filename = f"{pdb_id}.pdb"
        pdb_filepath = os.path.join(PDB_DIR, pdb_filename)
        
        # Download missing structures
        if not os.path.exists(pdb_filepath):
            url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
            print(f"📥 Downloading structure '{pdb_id.upper()}' from RCSB PDB...")
            try:
                urllib.request.urlretrieve(url, pdb_filepath)
                print(f"   ✅ Saved to {PDB_DIR}/{pdb_filename}")
            except Exception as e:
                print(f"   ❌ Failed to download {pdb_id.upper()}: {e}")
                
        # Parse PDB using our upgraded parser
        if os.path.exists(pdb_filepath):
            print(f"🧬 Calculating SASA & DSSP for {pdb_id.upper()}...")
            buried_set, ss_map = extract_pdb_data(pdb_filepath)
    else:
        print(f"⚠️ Warning: Could not extract a valid PDB ID from filename: {filename_base}")

    # --- PARSE TEXT FILE ---
    residues = []
    with open(file, 'r') as f:
        header = f.readline() 
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 5:
                try:
                    r_num = int(parts[0])
                    mf = int(float(parts[3]))
                    hf = int(float(parts[4]))
                        
                    residues.append({
                        'num': r_num, 
                        'aa': parts[1], 
                        'mf': mf, 
                        'hf': hf,
                        'is_buried': (r_num in buried_set),
                        'ss': ss_map.get(r_num, 'L') # Default to Loop 'L' if not found
                    })
                except ValueError:
                    continue
                    
    protein_length = len(residues)
    if protein_length == 0: continue
        
    dynamic_top_n = max(3, math.ceil(protein_length * 0.01))
    print(f"   📊 Protein Processed: Length {protein_length} aa")
    print("-" * 40)
    
    # --- Scan for Hotspots ---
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
    html_output += f"<div class='protein-card'>\n<h2>{protein_name}</h2>"
    html_output += f"<p><b>Structure Source:</b> {pdb_id.upper() if pdb_id else 'Unknown'} | <b>Protein Length:</b> {protein_length} aa</p>"
    
    html_output += f"<h3>Top Distinct Epitope Candidate Regions</h3><table><tr><th>Rank</th><th>Residue Range</th><th>Sequence</th><th>Profile</th><th>Exposed %</th><th>Total Red Contacts</th><th>Recommended Tag Swap</th></tr>"
    
    for rank, spot in enumerate(distinct_spots, 1):
        best_tag = recommend_best_tag(spot['seq'], spot['ss'], spot['exposed_pct'])
        profile = calculate_hydrophobicity(spot['seq'])
        exp_color = "#d93025" if spot['exposed_pct'] < 30 else "#1e8e3e"
        
        html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td class='high-frust'><b>{spot['seq']}</b></td><td>{profile}</td><td style='color:{exp_color}; font-weight:bold;'>{spot['exposed_pct']}%</td><td>{spot['score']}</td><td class='tag-rec'>{best_tag}</td></tr>"
        
    html_output += "</table>"
    html_output += "<h3>Full Sequence Color Map</h3><div class='seq-container'>"
    
    # --- BUILD COLOR MAP & STRUCTURE ---
    CHARS_PER_LINE = 60
    for i in range(0, protein_length, CHARS_PER_LINE):
        chunk = residues[i:i + CHARS_PER_LINE]
        
        ruler_line = ""
        for j in range(0, len(chunk), 10):
            ruler_line += f"{i + j + 10:>10} "
        
        html_output += f"<div class='ruler'>{ruler_line}</div>"
        
        seq_line = ""
        ss_line = ""
        
        for j, r in enumerate(chunk):
            aa_char = r['aa']
            
            # Thick black underline for buried residues
            if r['is_buried']:
                aa_char = f"<span class='buried'>{aa_char}</span>"
            
            color_class = "neutral"
            if r['hf'] > 2 and r['hf'] > r['mf']:
                color_class = "high-frust"
            elif r['mf'] > 2 and r['mf'] > r['hf']:
                color_class = "min-frust"
                
            buried_tooltip = "Buried" if r['is_buried'] else "Exposed"
            tooltip = f"Res {r['num']}: {r['hf']} Red Contacts | {buried_tooltip} | Struct: {r['ss']}"
            
            if color_class != "neutral":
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
report_filename = "Cryptic_Epitopes_Report_SASA.html"

with open(report_filename, "w") as f:
    f.write(html_output)

print("=" * 70)
print(f"🎉 Process Complete! Saved dashboard to: '{report_filename}'")
