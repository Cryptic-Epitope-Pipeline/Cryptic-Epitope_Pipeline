import os
import re
import glob
from Bio import PDB, SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from Bio import pairwise2

# --- Configuration & File Tracking ---
FASTA_DIR = "My_Gene_Sequences"
PDB_DIR = "matching_pdbs_to_fastas"
OUTPUT_DIR = "Glyco_Analysis_Results"
HTML_REPORT = os.path.join(OUTPUT_DIR, "Translated_ORF_Glycan_Map_Light.html")

RARE_CODONS_TO_FIND = {
    "ATA", "GTA", "CAT", "TCG", "CCG", "ACG",
    "CTA", "CTG", "GCG", "CAA", "TCA", "CGT",              
    "TTA", "CGA", "AGT", "AGA"                             
}

def get_tokens(filename):
    base_name = os.path.splitext(filename)[0].lower()
    return set(re.split(r'[-_]', base_name))

def match_files():
    fasta_files = glob.glob(os.path.join(FASTA_DIR, "*.fasta"))
    pdb_files = glob.glob(os.path.join(PDB_DIR, "*.pdb"))
    
    matches = []
    for fasta_path in fasta_files:
        fasta_tokens = get_tokens(os.path.basename(fasta_path))
        best_match, best_score = None, 0
        
        for pdb_path in pdb_files:
            score = len(fasta_tokens.intersection(get_tokens(os.path.basename(pdb_path))))
            if score > best_score:
                best_score, best_match = score, pdb_path
                
        if best_match:
            base_pdb_name = os.path.splitext(os.path.basename(best_match))[0]
            pml_path = os.path.join(OUTPUT_DIR, f"visualize_glycans_{base_pdb_name}.pml")
            if os.path.exists(pml_path):
                matches.append((fasta_path, best_match, pml_path))
                
    return matches

def translate_to_orf(fasta_seq):
    """Detects DNA vs Protein. If DNA, finds the longest ORF and tracks rare codons."""
    seq_str = str(fasta_seq).upper()
    seq_str = re.sub(r'[^A-Z]', '', seq_str)
    
    if set(seq_str).issubset(set('ATCGN')):
        longest_orf_dna = ""
        
        # Check all 3 forward reading frames for the longest sequence starting with 'M'
        for frame in range(3):
            dna_frame = seq_str[frame:]
            dna_frame = dna_frame[:len(dna_frame) - (len(dna_frame) % 3)] # Make length multiple of 3
            translated = str(Seq(dna_frame).translate(to_stop=False))
            peptides = translated.split('*')
            
            current_aa_index = 0
            for pep in peptides:
                if 'M' in pep:
                    m_idx = pep.find('M')
                    orf_aa_len = len(pep) - m_idx
                    if orf_aa_len > len(longest_orf_dna) // 3:
                        start_dna = (current_aa_index + m_idx) * 3
                        end_dna = start_dna + (orf_aa_len * 3)
                        longest_orf_dna = dna_frame[start_dna:end_dna]
                current_aa_index += len(pep) + 1 # +1 for the stop codon
                
        if not longest_orf_dna:
            longest_orf_dna = seq_str[:len(seq_str) - (len(seq_str) % 3)]
            
        protein_seq = str(Seq(longest_orf_dna).translate())
        rare_indices = set()
        
        # Track which amino acid indices correspond to a rare DNA codon
        for i in range(len(longest_orf_dna) // 3):
            codon = longest_orf_dna[i*3 : i*3+3]
            if codon in RARE_CODONS_TO_FIND:
                rare_indices.add(i)
                
        return protein_seq, rare_indices
    
    # If already a protein sequence, return empty rare indices
    return seq_str, set()

def extract_sequence_from_pdb(pdb_file):
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)
    sequence = ""
    res_ids = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if PDB.is_aa(residue, standard=True):
                    sequence += seq1(residue.get_resname())
                    res_ids.append(residue.get_id()[1])
            break 
        break
    return sequence, res_ids

def parse_pml_residues(pml_path):
    with open(pml_path, 'r') as f:
        content = f.read()
    match = re.search(r'resi\s+([\d\+]+)', content)
    if match:
        return [int(x) for x in match.group(1).split('+')]
    return []

def process_triplet(fasta_path, pdb_path, pml_path):
    fasta_record = list(SeqIO.parse(fasta_path, "fasta"))[0]
    protein_seq, rare_indices = translate_to_orf(str(fasta_record.seq))
    
    pdb_seq, pdb_res_ids = extract_sequence_from_pdb(pdb_path)
    pml_residues = parse_pml_residues(pml_path)
    
    alignments = pairwise2.align.localms(protein_seq, pdb_seq, 2, -1, -10, -0.5)
    if not alignments: return None
    best_align = alignments[0]
    
    aligned_fasta = best_align.seqA
    aligned_pdb = best_align.seqB
    
    pdb_to_fasta_map = {}
    pdb_idx_counter, fasta_idx_counter = 0, 0
    
    for i in range(len(aligned_fasta)):
        if aligned_fasta[i] != '-':
            fasta_current_idx = fasta_idx_counter
            fasta_idx_counter += 1
            if aligned_pdb[i] != '-':
                pdb_res = pdb_res_ids[pdb_idx_counter]
                pdb_to_fasta_map[pdb_res] = fasta_current_idx
                pdb_idx_counter += 1
        else: 
            if aligned_pdb[i] != '-': pdb_idx_counter += 1

    properties = [{'cys': False, 'motif': False, 'pml': False, 'rare': False} for _ in protein_seq]
    
    for i, aa in enumerate(protein_seq):
        if aa == 'C': properties[i]['cys'] = True

    for match in re.finditer(r'(?=N[^P][ST])', protein_seq):
        idx = match.start()
        for i in range(idx, idx+3):
            if i < len(protein_seq): properties[i]['motif'] = True

    for pml_res in pml_residues:
        if pml_res in pdb_to_fasta_map:
            fasta_idx = pdb_to_fasta_map[pml_res]
            properties[fasta_idx]['pml'] = True
            
    for rare_idx in rare_indices:
        if rare_idx < len(properties):
            properties[rare_idx]['rare'] = True

    return fasta_record.id, protein_seq, properties

def generate_html_report(results):
    html = f"""
    <html>
    <head>
        <title>ORF Translation & Glycan Map</title>
        <style>
            body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif; margin: 40px; background-color: #f8f9fa; color: #212529; }}
            h2 {{ color: #0056b3; border-bottom: 2px solid #0056b3; padding-bottom: 10px; }}
            .card {{ background-color: white; padding: 25px; margin-bottom: 30px; border-radius: 8px; box-shadow: 0 4px 8px rgba(0,0,0,0.05); }}
            
            .sequence-viewer {{ background: #ffffff; color: #6c757d; padding: 20px; border-radius: 5px; border: 1px solid #dee2e6; font-family: "Courier New", Courier, monospace; overflow-x: auto; }}
            .ruler-line {{ color: #adb5bd; margin: 0; padding: 0; line-height: 1.2; }}
            .seq-line {{ margin: 0 0 20px 0; padding: 0; line-height: 1.4; font-size: 16px; letter-spacing: 2px;}}
            
            .info-panel {{ display: flex; gap: 20px; margin-bottom: 25px; }}
            .legend, .file-tracking {{ padding: 15px; background: #e9ecef; border-radius: 5px; font-family: monospace; font-size: 14px; flex: 1; }}
            
            span.cys {{ color: #155724; background-color: #d4edda; font-weight: bold; border-radius: 3px; }} /* Green */
            span.motif {{ background-color: #e2d9f3; font-weight: bold; color: #495057; border-radius: 3px; }} /* Light violet */
            span.pml {{ color: #d90429; font-weight: bold; }} /* Bright red text */
            span.rare {{ color: #00bfff; font-weight: bold; }} /* Bright Cyan Blue */
            
            /* Overlaps */
            span.motif.pml {{ color: #d90429; background-color: #e2d9f3; font-weight: bold; }}
            span.motif.rare {{ color: #00bfff; background-color: #e2d9f3; font-weight: bold; }}
            span.motif.pml.rare {{ color: #d90429; background-color: #e2d9f3; font-weight: bold; border-bottom: 2px solid #00bfff; }}
        </style>
    </head>
    <body>
        <h2>🧬 ORF Translation, Glycan, & Rare Codon Map</h2>
        
        <div class="info-panel">
            <div class="file-tracking">
                <b>📁 File Tracking:</b><br>
                <b>FASTA Input Dir:</b> <code>./{FASTA_DIR}/</code><br>
                <b>PDB Input Dir:</b> <code>./{PDB_DIR}/</code><br>
                <b>PML Glycan Dir:</b> <code>./{OUTPUT_DIR}/</code><br>
                <b>Output Report:</b> <code>./{HTML_REPORT}</code>
            </div>
            
            <div class="legend">
                <b>🎨 Formatting Legend:</b><br>
                <span class="cys">&nbsp;C&nbsp;</span> : Cysteine (Disulfide potential)<br>
                <span class="rare">&nbsp;X&nbsp;</span> : Amino Acid encoded by Rare DNA Codon<br>
                <span class="motif">&nbsp;NXT&nbsp;</span> : Theoretical N-Glycan Motif (N-X-S/T)<br>
                <span class="motif pml">&nbsp;N&nbsp;</span> : Active/Modeled Glycan confirmed from .pml
            </div>
        </div>
    """

    for gene_name, sequence, props in results:
        html += f"<div class='card'><h3>Target: {gene_name}</h3><div class='sequence-viewer'>"
        
        chunk_size = 60
        for i in range(0, len(sequence), chunk_size):
            chunk_seq = sequence[i:i+chunk_size]
            chunk_props = props[i:i+chunk_size]
            
            ruler_num = list(" " * len(chunk_seq))
            ruler_tick = list(" " * len(chunk_seq))
            
            for j in range(len(chunk_seq)):
                pos = i + j + 1
                if pos % 10 == 0:
                    s_pos = str(pos)
                    start_pos = j - len(s_pos) + 1
                    if start_pos >= 0:
                        for k, char in enumerate(s_pos):
                            ruler_num[start_pos + k] = char
                    ruler_tick[j] = '|'
                elif pos % 5 == 0:
                    ruler_tick[j] = '+'
                else:
                    ruler_tick[j] = '.'

            html += f"<pre class='ruler-line'>{''.join(ruler_num)}</pre>"
            html += f"<pre class='ruler-line'>{''.join(ruler_tick)}</pre>"
            
            seq_html = "<div class='seq-line'>"
            for aa, prop in zip(chunk_seq, chunk_props):
                classes = []
                if prop['cys']: classes.append('cys')
                if prop['motif']: classes.append('motif')
                if prop['pml']: classes.append('pml')
                if prop['rare']: classes.append('rare')
                
                if classes:
                    cls_str = " ".join(classes)
                    seq_html += f"<span class='{cls_str}'>{aa}</span>"
                else:
                    seq_html += aa
            seq_html += "</div>"
            html += seq_html
            
        html += "</div></div>"
        
    html += "</body></html>"
    with open(HTML_REPORT, "w") as f:
        f.write(html)

def main():
    if not os.path.exists(OUTPUT_DIR):
        print(f"⚠️ Output directory '{OUTPUT_DIR}' not found. Please run previous scripts first.")
        return

    print("🔍 Searching for file triplets (FASTA + PDB + PML)...")
    matches = match_files()
    
    if not matches:
        print("⚠️ No matching file sets found.")
        return
        
    results = []
    for fasta, pdb, pml in matches:
        try:
            print(f"🚀 Processing: {os.path.basename(fasta)}")
            processed_data = process_triplet(fasta, pdb, pml)
            if processed_data: results.append(processed_data)
        except Exception as e:
            print(f"  ❌ Error with {os.path.basename(fasta)}: {e}")
            
    if results:
        generate_html_report(results)
        print(f"\n🎉 ORF Translation & Sequence Map generated at: {HTML_REPORT}")

if __name__ == "__main__":
    main()
