import os
import glob
import math
from Bio import SeqIO

# ==========================================
# 1. SETTINGS & TRANSLATION TABLES
# ==========================================
WINDOW_SIZE = 12  
RARE_CODONS_TO_FIND = {
    "ATA", "GTA", "CAT", "TCG", "CCG", "ACG",
    "CTA", "CTG", "GCG", "CAA", "TCA", "CGT",              
    "TTA", "CGA", "AGT", "AGA"                             
}
CYSTEINE_CODONS = {"TGT", "TGC"}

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

# ==========================================
# 2. SEQUENCE-BASED EPITOPE RECOMMENDER
# ==========================================
def recommend_tag_from_sequence(seq):
    seq_upper = seq.upper()
    acidic_count = seq_upper.count('D') + seq_upper.count('E')
    proline_glycine_count = seq_upper.count('P') + seq_upper.count('G')
    
    total_len = len(seq_upper)
    if total_len == 0: return "Strep II (Neutral)"
    is_acidic = (acidic_count / total_len) > 0.25
    is_highly_flexible = (proline_glycine_count / total_len) > 0.20
    is_rigid = proline_glycine_count == 0

    if is_rigid and not is_acidic: return "ALFA (Helix-favoring)"
    elif is_highly_flexible:
        return "V5 (Robust Loop)" if is_acidic else "HA (Natural Turn-inducer)"
    elif is_acidic: return "c-Myc (Amphipathic)"
    else: return "FLAG (Highly exposed)"

# ==========================================
# 3. SMART FILE MATCHER
# ==========================================
def extract_clean_id(name):
    """Removes 'pdb' prefix if it exists (e.g., 'pdb6cq7' -> '6cq7')"""
    name = name.lower()
    if name.startswith('pdb') and len(name) > 3:
        return name[3:]
    return name

def find_residue_file(gene_name, txt_dir, pdb_dir):
    """Intelligently searches for the matching text file, case-insensitive, handling PDB prefixes."""
    if not txt_dir or not os.path.exists(txt_dir): return None
    
    gene_clean = extract_clean_id(gene_name)
    
    # 1. Try to find the associated PDB ID from the downloaded PDB folder
    pdb_clean = None
    if os.path.exists(pdb_dir):
        for f in os.listdir(pdb_dir):
            f_lower = f.lower()
            if f_lower.endswith('.pdb') and (f_lower.startswith(gene_name.lower() + "_") or f_lower == gene_name.lower() + ".pdb"):
                # E.g., EGFR_6CQ7.pdb -> extract 6CQ7
                base = f_lower.replace('.pdb', '')
                parts = base.split('_')
                pdb_clean = extract_clean_id(parts[-1])
                break
    
    # 2. Build a list of possible names this file could be hiding under
    possible_prefixes = {gene_name.lower(), gene_clean}
    if pdb_clean:
        possible_prefixes.add(pdb_clean)
        possible_prefixes.add(f"pdb{pdb_clean}")
        
    # 3. Scan the text directory for any match
    for f in os.listdir(txt_dir):
        f_lower = f.lower()
        if f_lower.endswith('_residue_data.txt'):
            file_prefix = f_lower.replace('_residue_data.txt', '')
            if file_prefix in possible_prefixes or extract_clean_id(file_prefix) in possible_prefixes:
                return os.path.join(txt_dir, f)
                
    return None

# ==========================================
# 4. HTML GENERATION ENGINE
# ==========================================
def generate_combined_html(protein_name, dna_sequence, residues, hotspots):
    html_output = f"""
    <html>
    <head>
        <title>{protein_name} - Epitope Report</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; }}
            .protein-card {{ background-color: #fff; padding: 20px; margin-bottom: 40px; border-radius: 8px; box-shadow: 0 2px 5px rgba(0,0,0,0.1); }}
            .seq-container {{ font-family: 'Courier New', Courier, monospace; font-size: 14px; background: #ffffff; padding: 20px; border: 1px solid #ddd; border-radius: 4px; overflow-x: auto; white-space: pre; line-height: 1.2; }}
            .ruler {{ color: #888; font-size: 12px; margin-bottom: 10px; }}
            .high-frust {{ color: #d93025; font-weight: bold; }} /* Red */
            .min-frust {{ color: #0b8043; font-weight: bold; }} /* Green */
            .neutral {{ color: #5f6368; }}
            .n-glyc {{ color: #0055ff; font-weight: 900; }} /* Blue */
            .rare-codon {{ color: #cc0000; font-weight: 900; }}
            .cysteine {{ color: #008800; font-weight: 900; }}
            h1, h2, h3 {{ color: #202124; }}
            table {{ border-collapse: collapse; width: 100%; margin-top: 10px; margin-bottom: 20px; }}
            th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
            th {{ background-color: #f1f3f4; color: #333; }}
            .tag-rec {{ color: #0056b3; font-weight: bold; }}
            .legend-box {{ background-color: #e8f0fe; padding: 15px; border-left: 5px solid #1a73e8; margin-bottom: 30px; border-radius: 4px; display: inline-block; }}
        </style>
    </head>
    <body>
        <h1>🧬 Target Analysis: {protein_name}</h1>
        <div class="legend-box">
            <p><b>Targeting:</b> <span class="high-frust">Highly Frustrated (Red)</span> | <span class="min-frust">Minimally Frustrated (Green)</span></p>
            <p><b>DNA/AA:</b> <span class="n-glyc">N-Glycosylation (Blue)</span> | <span class="cysteine">Cysteine (Green)</span> | <span class="rare-codon">Rare Codon (Red)</span></p>
        </div>
        <div class='protein-card'>
    """

    # --- Hotspots Table ---
    if hotspots:
        html_output += "<h3>Top Distinct Epitope Candidate Regions</h3><table><tr><th>Rank</th><th>Residue Range</th><th>Sequence</th><th>Total Red Contacts</th><th>Recommended Tag</th></tr>"
        for rank, spot in enumerate(hotspots, 1):
            best_tag = recommend_tag_from_sequence(spot['seq'])
            html_output += f"<tr><td>{rank}</td><td>{spot['start']} - {spot['end']}</td><td class='high-frust'><b>{spot['seq']}</b></td><td>{spot['score']}</td><td class='tag-rec'>{best_tag}</td></tr>"
        html_output += "</table>"
    elif residues:
        html_output += "<h3>Top Distinct Epitope Candidate Regions</h3><p><i>No significant cryptic hotspots found.</i></p>"
    else:
        html_output += "<h3>Top Distinct Epitope Candidate Regions</h3><p><i>No structural residue data was loaded.</i></p>"
    
    # --- Sequence Alignment Preparation ---
    html_output += "<h3>Full Sequence Alignment</h3><div class='seq-container'>"
    
    aa_sequence = []
    for k in range(0, len(dna_sequence), 3):
        codon = dna_sequence[k:k+3]
        if len(codon) == 3: aa_sequence.append(CODON_TABLE.get(codon, '?'))

    nglyc_indices = set()
    for k in range(len(aa_sequence) - 2):
        if aa_sequence[k] == 'N' and aa_sequence[k+1] != 'P' and aa_sequence[k+2] in ['S', 'T']:
            nglyc_indices.update([k, k+1, k+2])

    res_dict = {r['num']: r for r in residues}

    line_length = 50 
    for i in range(0, len(dna_sequence), line_length * 3):
        dna_chunk = dna_sequence[i:i + line_length * 3]
        
        dna_line = ""
        aa_line = ""
        frust_line = ""
        ruler_line = ""
        
        for j in range(0, len(dna_chunk), 3):
            codon = dna_chunk[j:j+3]
            if len(codon) < 3: continue
            
            idx = (i + j) // 3
            res_num = idx + 1 # 1-based index
            amino_acid = CODON_TABLE.get(codon, '?')

            # Determine DNA/AA Styling
            style_class = ""
            if idx in nglyc_indices: style_class = "n-glyc"
            elif codon in RARE_CODONS_TO_FIND: style_class = "rare-codon"
            elif codon in CYSTEINE_CODONS: style_class = "cysteine"
            
            span_start = f"<span class='{style_class}'>" if style_class else "<span>"
            
            dna_line += f"{span_start}{codon}</span> "
            aa_line += f" {span_start}{amino_acid}</span>  "

            # Determine Frustration Styling
            frust_char = "-"
            frust_style = "neutral"
            if res_num in res_dict:
                r = res_dict[res_num]
                if r['hf'] > 2 and r['hf'] > r['mf']:
                    frust_char = amino_acid
                    frust_style = "high-frust"
                elif r['mf'] > 2 and r['mf'] > r['hf']:
                    frust_char = amino_acid
                    frust_style = "min-frust"

            frust_line += f" <span class='{frust_style}'>{frust_char}</span>  "

            if res_num % 10 == 0: ruler_line += str(res_num).center(4)
            else: ruler_line += "    "

        html_output += dna_line + "\n"
        html_output += aa_line + "  (AA)\n"
        html_output += frust_line + "  (Frust)\n"
        html_output += ruler_line + "\n\n"

    html_output += "</div></div></body></html>"
    return html_output

# ==========================================
# 5. MAIN EXECUTION ROUTINE
# ==========================================
def main():
    desktop = os.path.expanduser("~/Desktop")
    project_dir = os.path.join(desktop, "Protein_Project")
    
    fasta_dir = os.path.join(project_dir, "My_Gene_Sequences")
    pdb_dir = os.path.join(project_dir, "matching_pdbs_to_fastas")
    output_dir = os.path.join(project_dir, "Combined_Epitope_Reports")
    
    # Find where the text files are stored
    possible_txt_dirs = ["cryptic_hotspot_targets", "cryptic_hotspots", "matching_pdbs_to_fastas", "."]
    txt_dir = None
    for d in possible_txt_dirs:
        test_path = os.path.join(project_dir, d)
        if os.path.exists(test_path) and glob.glob(os.path.join(test_path, "*_residue_data.txt")):
            txt_dir = test_path
            break

    if not os.path.exists(fasta_dir):
        print(f"❌ Error: Could not find FASTA folder: {fasta_dir}")
        return

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    print("-" * 50)
    print("🧬 Smart Combined Sequence & Frustration Analyzer")
    print("-" * 50)

    fasta_files = [f for f in os.listdir(fasta_dir) if f.endswith('.fasta') or f.endswith('.fa')]
    
    for fasta_file in fasta_files:
        gene_name = os.path.splitext(fasta_file)[0]
        print(f"Processing {gene_name}...")
        
        # 1. Parse DNA
        fasta_path = os.path.join(fasta_dir, fasta_file)
        dna_sequence = ""
        for record in SeqIO.parse(fasta_path, "fasta"):
            dna_sequence = str(record.seq).upper()
            break 
            
        # 2. Smartly Find Frustration Data File
        txt_path = find_residue_file(gene_name, txt_dir, pdb_dir)
        residues = []
        
        if txt_path and os.path.exists(txt_path):
            with open(txt_path, 'r') as f:
                f.readline() # Skip header
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 5:
                        try:
                            residues.append({'num': int(parts[0]), 'aa': parts[1], 'mf': int(parts[3]), 'hf': int(parts[4])})
                        except ValueError: continue
            print(f"  [+] Found residue file: {os.path.basename(txt_path)}")
        else:
            print(f"  [-] Warning: No matching _residue_data.txt found for {gene_name}.")

        # 3. Calculate Hotspots
        hotspots = []
        if residues:
            protein_length = len(residues)
            dynamic_top_n = max(3, math.ceil(protein_length * 0.01))
            
            temp_spots = []
            for i in range(len(residues) - WINDOW_SIZE + 1):
                window = residues[i:i + WINDOW_SIZE]
                score = sum(r['hf'] for r in window)
                seq_str = "".join(r['aa'] for r in window)
                temp_spots.append({'start': window[0]['num'], 'end': window[-1]['num'], 'score': score, 'seq': seq_str})
            
            temp_spots.sort(key=lambda x: x['score'], reverse=True)
            
            for spot in temp_spots:
                if not any(abs(spot['start'] - d_spot['start']) < 8 for d_spot in hotspots):
                    hotspots.append(spot)
                if len(hotspots) >= dynamic_top_n: break

        # 4. Generate HTML
        html = generate_combined_html(gene_name, dna_sequence, residues, hotspots)
        out_file = os.path.join(output_dir, f"{gene_name}_Combined_Report.html")
        with open(out_file, 'w') as f:
            f.write(html)
            
        print(f"  [✓] Saved report: {gene_name}_Combined_Report.html\n")

    print("-" * 50)
    print(f"✅ Finished! Open the '{output_dir}' folder to view your reports.")

if __name__ == "__main__":
    main()
