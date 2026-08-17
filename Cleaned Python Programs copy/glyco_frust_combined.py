import os
import glob
import math
import re
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

# ==========================================
# 1. SETTINGS & THRESHOLDS
# ==========================================
TARGET_DIR = "cryptic_hotspot_targets"
PDB_DIR = "pdb_structures"

# Frustration & Epitope Settings
WINDOW_SIZE = 12
FRUSTRATION_THRESHOLD = 20

# N-Glycosylation Settings
GLYCO_LOCAL_RADIUS = 5  # Amino acids upstream/downstream of the motif affected by misfolding

# Maximum Accessible Surface Area (ASA) for each amino acid (in Å²)
MAX_ASA = {
    'A': 121.0, 'R': 265.0, 'N': 187.0, 'D': 187.0, 'C': 148.0,
    'Q': 214.0, 'E': 214.0, 'G': 97.0, 'H': 216.0, 'I': 195.0,
    'L': 191.0, 'K': 230.0, 'M': 203.0, 'F': 228.0, 'P': 154.0,
    'S': 143.0, 'T': 163.0, 'W': 264.0, 'Y': 255.0, 'V': 165.0
}

html_output = """
<html>
<head>
    <title>Combined Cryptic Epitope & Glycosylation Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; }
        .protein-card { background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }
        .seq-container { font-family: 'Courier New', Courier, monospace; font-size: 14px; background: #f0f0f0; padding: 15px; border-radius: 4px; overflow-x: auto; white-space: pre; line-height: 1.2;}
        .ruler { color: #888; font-size: 12px; margin-bottom: 2px; }
        .seq-row { margin-bottom: 15px; }
        
        /* 1. Frustration Colors */
        .high-frust { color: #d93025; font-weight: bold; }
        .min-frust { color: #1e8e3e; }
        .neutral { color: #5f6368; }
        
        /* 2. SASA Buried Underline */
        .buried { text-decoration: underline; text-decoration-color: #000; text-decoration-thickness: 2px; }
        
        /* 3. Glycosylation Misfolding Background */
        .glyco-zone { background-color: #ffe082; border-radius: 2px; }
        .glyco-motif { background-color: #ffb300; font-weight: 900; }
        
        h1 { color: #202124; }
        h2 { color: #1a73e8; border-bottom: 2px solid #e8eaed; padding-bottom: 5px; }
        table { border-collapse: collapse; width: 100%; margin-top: 10px; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #f1f3f4; }
        
        .legend { background: #fff; padding: 15px; border: 1px solid #ddd; margin-bottom: 20px; border-radius: 5px; }
    </style>
</head>
<body>
    <h1>🧬 Comprehensive Structural Target Report</h1>
    <div class="legend">
        <h3>Visual Legend:</h3>
        <ul>
            <li><b>Text Color (Frustration):</b> <span class="high-frust">Red</span> = Highly Frustrated | <span class="min-frust">Green</span> = Minimally Frustrated</li>
            <li><b>Text Style (SASA):</b> <span class="buried">Underlined</span> = Structurally Buried (<20% Exposed)</li>
            <li><b>Background (Glycosylation):</b> <span class="glyco-zone">Yellow Highlight</span> = N-Glycan Local Misfolding Zone (Radius: 5)</li>
        </ul>
    </div>
"""

# ==========================================
# 2. HELPER FUNCTIONS
# ==========================================
def get_buried_residues(pdb_filepath):
    """Calculates SASA and returns a set of buried residue numbers (RSA < 0.20)."""
    buried_res_nums = set()
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    
    try:
        structure = parser.get_structure("protein", pdb_filepath)
        sr.compute(structure, level="R")
        
        model = structure[0]
        chain = list(model.get_chains())[0]
        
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
        print(f"  [SASA Warning] Could not process {pdb_filepath}: {e}")
        
    return buried_res_nums

def find_nglyco_sites(sequence):
    """Finds N-glycosylation motifs: N-X-S/T where X is not Proline."""
    pattern = re.compile(r'(?=(N[^P][ST]))')
    return [m.start() for m in pattern.finditer(sequence)]

# ==========================================
# 3. MAIN ANALYSIS LOOP
# ==========================================
txt_files = glob.glob(os.path.join(TARGET_DIR, "*_residue_data.txt"))
if not txt_files:
    print(f"❌ No '_residue_data.txt' files found inside '{TARGET_DIR}'.")
    exit()

print(f"🔍 Analyzing {len(txt_files)} files for Frustration, SASA, and N-Glycosylation...")
print("=" * 70)

for file in txt_files:
    filename_base = os.path.basename(file).replace("_residue_data.txt", "")
    protein_name = filename_base
    pdb_id = filename_base.split("_")[-1]
    
    pdb_filepath = os.path.join(PDB_DIR, f"{pdb_id}.pdb")
    if not os.path.exists(pdb_filepath):
        pdb_filepath = os.path.join(PDB_DIR, f"{pdb_id}.PDB")
        
    buried_set = set()
    if os.path.exists(pdb_filepath):
        buried_set = get_buried_residues(pdb_filepath)
    
    residues = []
    with open(file, 'r') as f:
        header = f.readline() 
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                r_num = int(parts[0])
                residues.append({
                    'num': r_num, 
                    'aa': parts[1], 
                    'mf': int(parts[3]), 
                    'hf': int(parts[4]),
                    'is_buried': (r_num in buried_set)
                })

    protein_length = len(residues)
    if protein_length == 0: continue

    # Extract pure sequence string to run Glyco RegEx
    full_sequence = "".join(r['aa'] for r in residues)
    
    # 1. Analyze Glycosylation Impact
    glyco_sites = find_nglyco_sites(full_sequence)
    glyco_affected_indices = set()
    glyco_motif_indices = set()
    
    for s in glyco_sites:
        # Mark the 3 motif characters specifically (N-X-S/T)
        for x in range(s, s + 3):
            glyco_motif_indices.add(x)
        # Mark the surrounding misfolding radius
        start_impact = max(0, s - GLYCO_LOCAL_RADIUS)
        end_impact = min(len(full_sequence), s + 3 + GLYCO_LOCAL_RADIUS)
        for x in range(start_impact, end_impact):
            glyco_affected_indices.add(x)

    print(f"▶️ {protein_name} | Len: {protein_length} | Glyco Sites: {len(glyco_sites)} | Epi-Threshold: >{FRUSTRATION_THRESHOLD}")

    # 2. Analyze Epitope Hotspots (Frustration)
    hotspots = []
    for i in range(len(residues) - WINDOW_SIZE + 1):
        window = residues[i:i + WINDOW_SIZE]
        score = sum(r['hf'] for r in window)
        
        buried_count = sum(1 for r in window if r['is_buried'])
        exposed_pct = int(((WINDOW_SIZE - buried_count) / WINDOW_SIZE) * 100)
        
        seq_str = "".join(r['aa'] for r in window)
        hotspots.append({
            'start': window[0]['num'], 
            'end': window[-1]['num'], 
            'score': score, 
            'seq': seq_str,
            'exposed_pct': exposed_pct
        })
    
    hotspots.sort(key=lambda x: x['score'], reverse=True)
    
    distinct_spots = []
    for spot in hotspots:
        if spot['score'] <= FRUSTRATION_THRESHOLD:
            break
        is_overlapping = False
        for d_spot in distinct_spots:
            if abs(spot['start'] - d_spot['start']) < 8:
                is_overlapping = True
                break
        if not is_overlapping:
            distinct_spots.append(spot)

    # --- Generate HTML Report Code ---
    html_output += f"<div class='protein-card'>\n<h2>{protein_name}</h2>"
    
    # Report Glyco findings
    if glyco_sites:
        # Converting 0-based list index to 1-based biological sequence position
        bio_positions = [s + 1 for s in glyco_sites]
        html_output += f"<p>🧬 <b>N-Glycosylation:</b> {len(glyco_sites)} motifs detected at sequence positions {bio_positions}.</p>"
    else:
        html_output += f"<p>🧬 <b>N-Glycosylation:</b> No N-X-S/T motifs detected.</p>"

    # Report Frustration Epitope findings
    if distinct_spots:
        html_output += f"<h3>Distinct Epitope Candidate Regions (Score > {FRUSTRATION_THRESHOLD})</h3>"
        html_output += f"<table><tr><th>Rank</th><th>Residue Range</th><th>Sequence</th><th>Exposed %</th><th>Frustration Score</th></tr>"
        for rank, spot in enumerate(distinct_spots, 1):
            exp_color = "red" if spot['exposed_pct'] < 30 else "green"
            html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td class='high-frust'>{spot['seq']}</td><td style='color:{exp_color}; font-weight:bold;'>{spot['exposed_pct']}%</td><td>{spot['score']}</td></tr>"
        html_output += "</table>"
    else:
        html_output += f"<p><i>No highly frustrated candidate regions found (Score > {FRUSTRATION_THRESHOLD}).</i></p>"

    html_output += "<h3>Full Sequence Color Map</h3><div class='seq-container'>"
    
    # --- BUILD THE MULTI-LAYERED BIOINFORMATICS RULER & SEQUENCE ---
    CHARS_PER_LINE = 60
    for i in range(0, protein_length, CHARS_PER_LINE):
        chunk = residues[i:i + CHARS_PER_LINE]
        
        # Ruler
        ruler_line = ""
        for j in range(0, len(chunk), 10):
            tick_val = i + j + 10
            ruler_line += f"{tick_val:>10} "
        html_output += f"<div class='ruler'>{ruler_line}</div>"
        
        # Sequence
        seq_line = ""
        for j, r in enumerate(chunk):
            global_idx = i + j
            
            # 1. Frustration Color
            color_class = "neutral"
            if r['hf'] > 2 and r['hf'] > r['mf']: color_class = "high-frust"
            elif r['mf'] > 2 and r['mf'] > r['hf']: color_class = "min-frust"
                
            # 2. SASA Underline
            buried_class = " buried" if r['is_buried'] else ""
            
            # 3. Glycosylation Background
            glyco_class = ""
            if global_idx in glyco_motif_indices:
                glyco_class = " glyco-motif"
            elif global_idx in glyco_affected_indices:
                glyco_class = " glyco-zone"
            
            # 4. Tooltip builder
            tooltip = f"Res {r['num']}: {r['hf']} Red Contacts | "
            tooltip += "Buried | " if r['is_buried'] else "Exposed | "
            tooltip += "N-Glycan Motif" if global_idx in glyco_motif_indices else ("Glycan Misfold Zone" if global_idx in glyco_affected_indices else "No Glycan Impact")
            
            span = f"<span class='{color_class}{buried_class}{glyco_class}' title='{tooltip}'>{r['aa']}</span>"
            seq_line += span
            
            if (j + 1) % 10 == 0:
                seq_line += " "
                
        html_output += f"<div class='seq-row'>{seq_line}</div>"
            
    html_output += "</div></div>\n"

# ==========================================
# 4. SAVE HTML REPORT
# ==========================================
html_output += "</body></html>"
report_filename = "Comprehensive_Target_Report.html"

with open(report_filename, "w", encoding="utf-8") as f:
    f.write(html_output)

print("\n" + "=" * 70)
print(f"🎉 Combined Analysis Complete!")
print(f"📄 Open '{report_filename}' in your web browser to view the interactive 3-layer map!")
