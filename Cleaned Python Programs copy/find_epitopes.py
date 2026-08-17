import os
import glob
import math

# ==========================================
# 1. SETTINGS & FOLDER LOGIC
# ==========================================
WINDOW_SIZE = 12  
RED_TXT = "\033[91m"
GREEN_TXT = "\033[92m"
RESET_TXT = "\033[0m"

POSSIBLE_DIRS = ["cryptic_hotspot_targets", "cryptic_hotspots", "cryptic_hotspots_folder", "."]
TARGET_DIR = None
txt_files = []

for d in POSSIBLE_DIRS:
    if os.path.exists(d):
        search_path = os.path.join(d, "*_residue_data.txt")
        found_files = glob.glob(search_path)
        if found_files:
            TARGET_DIR = d
            txt_files = found_files
            break

if not TARGET_DIR or not txt_files:
    print("\n❌ Error: Could not find any '_residue_data.txt' files.")
    exit()

# ==========================================
# 2. SEQUENCE-BASED EPITOPE RECOMMENDER
# ==========================================
# Since Secondary Structure is missing from the data file, we infer the best tag 
# based on the chemical rules of the primary amino acid sequence.
def recommend_tag_from_sequence(seq):
    seq_upper = seq.upper()
    acidic_count = seq_upper.count('D') + seq_upper.count('E')
    proline_glycine_count = seq_upper.count('P') + seq_upper.count('G')
    
    total_len = len(seq_upper)
    if total_len == 0: return "Strep II (Neutral)"

    is_acidic = (acidic_count / total_len) > 0.25
    is_highly_flexible = (proline_glycine_count / total_len) > 0.20
    is_rigid = proline_glycine_count == 0

    if is_rigid and not is_acidic:
        return "ALFA (Helix-favoring)"
    elif is_highly_flexible:
        if is_acidic:
            return "V5 (Robust Loop)"
        else:
            return "HA (Natural Turn-inducer)"
    elif is_acidic:
        return "c-Myc (Amphipathic)"
    else:
        return "FLAG (Highly exposed)"

# ==========================================
# 3. HTML BOILERPLATE & DETAILED LEGEND
# ==========================================
html_output = """
<html>
<head>
    <title>Cryptic Epitope Candidates Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; }
        .protein-card { background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }
        .seq-container { 
            font-family: 'Courier New', Courier, monospace; 
            font-size: 14px; 
            background: #f0f0f0; 
            padding: 15px; 
            border-radius: 4px; 
            overflow-x: auto; 
            white-space: pre; 
            line-height: 1.5;
        }
        .ruler { color: #888; font-size: 12px; margin-bottom: 2px; }
        .seq-row { margin-bottom: 15px; }
        .high-frust { color: #d93025; font-weight: bold; }
        .min-frust { color: #0b8043; font-weight: 900; } /* Thick dark green */
        .neutral { color: #5f6368; }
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
        <p>• <b>Recommended Tags</b> are calculated based on the localized chemical environment (charge and flexibility) of the extracted sequence.</p>
    </div>
"""

# ==========================================
# 4. ANALYZE EACH FILE
# ==========================================
for file in txt_files:
    protein_name = os.path.basename(file).replace("_residue_data.txt", "")
    
    residues = []
    with open(file, 'r') as f:
        header = f.readline() 
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 5:
                try:
                    num = int(parts[0])
                    aa = parts[1]
                    mf = int(parts[3])
                    hf = int(parts[4])
                    residues.append({'num': num, 'aa': aa, 'mf': mf, 'hf': hf})
                except ValueError:
                    continue
                
    protein_length = len(residues)
    if protein_length == 0: continue
        
    dynamic_top_n = max(3, math.ceil(protein_length * 0.01))
    
    hotspots = []
    for i in range(len(residues) - WINDOW_SIZE + 1):
        window = residues[i:i + WINDOW_SIZE]
        score = sum(r['hf'] for r in window)
        seq_str = "".join(r['aa'] for r in window)
        hotspots.append({'start': window[0]['num'], 'end': window[-1]['num'], 'score': score, 'seq': seq_str})
    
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

    html_output += f"<div class='protein-card'>\n<h2>{protein_name}</h2><p><b>Protein Length:</b> {protein_length} aa</p>"
    html_output += f"<h3>Top Distinct Epitope Candidate Regions</h3><table><tr><th>Rank</th><th>Residue Range</th><th>Sequence</th><th>Total Red Contacts</th><th>Recommended Tag</th></tr>"
    
    for rank, spot in enumerate(distinct_spots, 1):
        best_tag = recommend_tag_from_sequence(spot['seq'])
        html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td class='high-frust'><b>{spot['seq']}</b></td><td>{spot['score']}</td><td class='tag-rec'>{best_tag}</td></tr>"
        
    html_output += "</table><h3>Full Sequence Color Map</h3><div class='seq-container'>"
    
    CHARS_PER_LINE = 60
    for i in range(0, protein_length, CHARS_PER_LINE):
        chunk = residues[i:i + CHARS_PER_LINE]
        
        ruler_line = ""
        for j in range(0, len(chunk), 10):
            ruler_line += f"{i + j + 10:>10} "
        html_output += f"<div class='ruler'>{ruler_line}</div>"
        
        seq_line = ""
        
        for j, r in enumerate(chunk):
            aa_char = r['aa']
            
            if r['hf'] > 2 and r['hf'] > r['mf']:
                span = f"<span class='high-frust' title='Res {r['num']}: {r['hf']} Red Contacts'>{aa_char}</span>"
            elif r['mf'] > 2 and r['mf'] > r['hf']:
                span = f"<span class='min-frust' title='Res {r['num']}: {r['mf']} Green Contacts'>{aa_char}</span>"
            else:
                span = f"<span class='neutral' title='Res {r['num']} (Neutral)'>{aa_char}</span>"
            
            seq_line += span
            
            if (j + 1) % 10 == 0:
                seq_line += " "
                
        html_output += f"<div class='seq-row'>{seq_line}</div>"
            
    html_output += "</div></div>\n"

html_output += "</body></html>"
report_filename = "Cryptic_Epitopes_Report.html"

with open(report_filename, "w") as f: f.write(html_output)

print(f"\n🎉 Process Complete! Open '{report_filename}' to see your clean, accurate report.")
