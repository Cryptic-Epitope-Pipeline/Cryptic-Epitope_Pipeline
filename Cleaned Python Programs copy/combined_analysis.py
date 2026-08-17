import os
import re
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

# --- CONSTANTS ---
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

# --- AUTO-DISCOVERY FUNCTION ---
def smart_find_folder(target_folder, search_root):
    """Searches the user's home directory for a specific folder, skipping system files."""
    print(f"🔍 '{target_folder}' not on Desktop. Initiating Smart Search...")
    
    # Check common fast locations first
    quick_checks = ["Desktop/Protein_Project", "Downloads", "Documents"]
    for qc in quick_checks:
        quick_path = os.path.join(search_root, qc, target_folder)
        if os.path.isdir(quick_path):
            return quick_path

    # Deep search through the home directory
    for root, dirs, files in os.walk(search_root):
        # Skip hidden folders and Apple Library to prevent permission crashes & save time
        dirs[:] = [d for d in dirs if not d.startswith('.') and d != "Library"]
        if target_folder in dirs:
            return os.path.join(root, target_folder)
            
    return None

# --- STRUCTURAL FUNCTIONS ---
def get_buried_residues(pdb_filepath):
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    buried_dict = {}
    try:
        structure = parser.get_structure("struct", pdb_filepath)
        sr.compute(structure, level="R")
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.id[0] != " ":
                        continue
                    res_name = residue.resname
                    res_num = residue.id[1]
                    aa_1 = seq1(res_name)
                    if aa_1 == 'X' or aa_1 not in MAX_ASA:
                        continue
                    rsa = residue.sasa / MAX_ASA[aa_1]
                    if rsa < 0.20:
                        buried_dict[res_num] = True
            break
    except Exception as e:
        print(f"    [!] Error parsing PDB structure: {e}")
    return buried_dict

def analyze_and_format_sequence(dna_sequence, rare_codons, cysteine_codons, buried_dict):
    final_html = ""
    aa_count = 0
    rare_count, cysteine_count, buried_count_total = 0, 0, 0
    line_length_codons = 40
    
    aa_sequence = []
    for k in range(0, len(dna_sequence), 3):
        codon = dna_sequence[k:k+3]
        if len(codon) == 3:
            aa_sequence.append(CODON_TABLE.get(codon, '?'))
            
    nglyc_site_count = 0
    nglyc_indices = set()
    for k in range(len(aa_sequence) - 2):
        if aa_sequence[k] == 'N' and aa_sequence[k+1] != 'P' and aa_sequence[k+2] in ['S', 'T']:
            nglyc_site_count += 1
            nglyc_indices.update([k, k+1, k+2])

    for i in range(0, len(dna_sequence), line_length_codons * 3):
        dna_chunk = dna_sequence[i:i + line_length_codons * 3]
        dna_line_html, aa_line_html, ruler_line_html = "", "", ""
        
        for j in range(0, len(dna_chunk), 3):
            codon = dna_chunk[j:j+3]
            if len(codon) < 3:
                dna_line_html += codon.ljust(3) + " "
                aa_line_html += " -  "
                ruler_line_html += "    "
                continue
            
            absolute_codon_idx = (i + j) // 3
            aa_count += 1
            amino_acid = CODON_TABLE.get(codon, '?')
            
            is_buried = buried_dict.get(aa_count, False)
            if is_buried:
                buried_count_total += 1
            if codon in rare_codons:
                rare_count += 1
            if codon in cysteine_codons:
                cysteine_count += 1

            style = ""
            if absolute_codon_idx in nglyc_indices:
                style = 'style="color:#38bdf8; font-weight:bold;"'
            elif codon in rare_codons:
                style = 'style="color:#e879f9; font-weight:bold;"'
            elif codon in cysteine_codons:
                style = 'style="color:#a3e635; font-weight:bold;"'
            
            if is_buried:
                aa_display = f'<u style="text-decoration: underline; text-decoration-thickness: 3px; text-decoration-color: #ef4444; color: #ef4444; font-weight: bold;">{amino_acid}</u>'
            else:
                aa_display = amino_acid

            dna_line_html += f'<span {style}>{codon}</span> '
            aa_line_html += f'<span {style}> {aa_display} </span> '
            
            if aa_count % 10 == 0:
                ruler_line_html += str(aa_count).ljust(4)
            else:
                ruler_line_html += "    "
                
        final_html += dna_line_html + "\n" + aa_line_html + "\n" + ruler_line_html + "\n\n"

    rare_percentage = (rare_count / aa_count * 100) if aa_count > 0 else 0.0
    nglyc_percentage = (nglyc_site_count / aa_count * 100) if aa_count > 0 else 0.0
    
    sequence_block = f'''
    <div style="background-color: #1e1e1e; color: #d4d4d4; padding: 20px; border-radius: 8px; overflow-x: auto; border: 1px solid #333;">
        <pre style="font-family: 'Courier New', Courier, monospace; font-size: 14px; line-height: 1.3;">{final_html}</pre>
    </div>
    '''
    
    summary_block = f"""
    <div style="font-family: system-ui, -apple-system, sans-serif; margin-top: 25px; padding: 20px; border-radius: 8px; border: 1px solid #333; background-color: #1e1e1e; color: #d4d4d4; max-width: 500px;">
        <h3 style="margin-top: 0; color: #ffffff; border-bottom: 1px solid #333; padding-bottom: 8px;">📊 Structural & Sequence Summary</h3>
        <table style="width: 100%; border-collapse: collapse; font-size: 14px;">
            <tr style="border-bottom: 1px solid #2a2a2a;"><td style="padding: 6px 0;"><strong>Total Codons:</strong></td><td style="text-align: right; color: #ffffff;">{aa_count}</td></tr>
            <tr style="border-bottom: 1px solid #2a2a2a;"><td style="padding: 6px 0; color: #ef4444; text-decoration: underline; text-decoration-thickness: 2px;"><strong>Buried Residues:</strong></td><td style="text-align: right; color: #ef4444; font-weight: bold;">{buried_count_total}</td></tr>
            <tr style="border-bottom: 1px solid #2a2a2a;"><td style="padding: 6px 0; color: #a3e635;"><strong>Cysteine Residues (Lime):</strong></td><td style="text-align: right; color: #a3e635; font-weight: bold;">{cysteine_count}</td></tr>
            <tr style="border-bottom: 1px solid #2a2a2a;"><td style="padding: 6px 0; color: #e879f9;"><strong>Rare Codons (Magenta):</strong></td><td style="text-align: right; color: #e879f9; font-weight: bold;">{rare_count} ({rare_percentage:.2f}%)</td></tr>
            <tr><td style="padding: 6px 0; color: #38bdf8;"><strong>N-Glycosylation Sites (Blue):</strong></td><td style="text-align: right; color: #38bdf8; font-weight: bold;">{nglyc_site_count} ({nglyc_percentage:.2f}%)</td></tr>
        </table>
    </div>
    """
    return sequence_block + summary_block

# --- MAIN SCRIPT ---
if __name__ == '__main__':
    input_folder_name = "My_Gene_Sequences"
    pdb_folder_name = "pdb_files"
    output_folder_name = "Combined_Analysis_Output"
    
    RARE_CODONS = {"ATA", "GTA", "CAT", "TCG", "CCG", "ACG", "CTA", "CTG", "GCG", "CAA", "TCA", "CGT", "TTA", "CGA", "AGT", "AGA"}
    CYSTEINE_CODONS = {"TGT", "TGC"}
    
    # 1. Base Paths
    home_dir = os.path.expanduser("~")
    desktop_path = os.path.join(home_dir, "Desktop")
    
    # 2. Smart Find Inputs
    input_folder_path = os.path.join(desktop_path, input_folder_name)
    if not os.path.exists(input_folder_path):
        input_folder_path = smart_find_folder(input_folder_name, home_dir)
        
    pdb_folder_path = os.path.join(desktop_path, pdb_folder_name)
    if not os.path.exists(pdb_folder_path):
        pdb_folder_path = smart_find_folder(pdb_folder_name, home_dir)
        
    if not input_folder_path:
        print(f"\n[❌] ERROR: Could not find '{input_folder_name}' anywhere in your user folder.")
        exit()
        
    print(f"✅ Found Gene Sequences at: {input_folder_path}")
    if pdb_folder_path:
        print(f"✅ Found PDB Files at: {pdb_folder_path}")
    else:
        print(f"⚠️ PDB folder not found. Running sequence analysis only.")

    # 3. Setup Output (Always forces output to Desktop for easy finding)
    output_folder_path = os.path.join(desktop_path, output_folder_name)
    os.makedirs(output_folder_path, exist_ok=True)
    
    fasta_files = [f for f in os.listdir(input_folder_path) if f.endswith('.fasta') or f.endswith('.fa')]
    print(f"\n🧬 Starting combined analysis for {len(fasta_files)} genes...\n")
    
    for filename in fasta_files:
        filepath = os.path.join(input_folder_path, filename)
        clean_base_name = os.path.splitext(filename)[0].replace(".fasta", "").replace(".fa", "").strip()
        print(f"Processing FASTA: {filename}")
        
        buried_dict = {}
        matching_pdb_path = None
        clean_lower = clean_base_name.lower()
        
        if pdb_folder_path:
            all_pdb_files = [f for f in os.listdir(pdb_folder_path) if f.endswith('.pdb')]
            for pdb_file in all_pdb_files:
                pdb_lower = pdb_file.lower()
                if pdb_lower == f"{clean_lower}.pdb" or pdb_lower.startswith(f"{clean_lower}_") or pdb_lower.startswith(f"{clean_lower}-"):
                    matching_pdb_path = os.path.join(pdb_folder_path, pdb_file)
                    break
                    
        if matching_pdb_path:
            selected_pdb_name = os.path.basename(matching_pdb_path)
            print(f"  -> 🔹 Matched PDB: {selected_pdb_name}")
            buried_dict = get_buried_residues(matching_pdb_path)
        
        for record in SeqIO.parse(filepath, "fasta"):
            dna_sequence = str(record.seq).upper()
            html_output = analyze_and_format_sequence(dna_sequence, RARE_CODONS, CYSTEINE_CODONS, buried_dict)
            
            html_filename = clean_base_name + "_combined.html"
            out_filepath = os.path.join(output_folder_path, html_filename)
            
            with open(out_filepath, 'w', encoding="utf-8") as f:
                f.write("<html><body style='background-color:#121212; color:#ffffff; font-family:sans-serif; padding: 25px;'>")
                f.write(f"<h1 style='border-bottom: 2px solid #333; padding-bottom: 10px;'>Analysis for {record.id}</h1>")
                f.write(html_output)
                f.write("</body></html>")
            break
            
    print(f"\n🎉 All done! Your results are saved in '{output_folder_name}' on your Desktop.")