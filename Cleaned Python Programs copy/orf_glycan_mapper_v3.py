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
    seq_str = str(fasta_seq).upper()
    seq_str = re.sub(r'[^A-Z]', '', seq_str)

    if set(seq_str).issubset(set('ATCGN')):
        longest_orf_dna = ""
        for frame in range(3):
            dna_frame = seq_str[frame:]
            dna_frame = dna_frame[:len(dna_frame) - (len(dna_frame) % 3)]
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
                current_aa_index += len(pep) + 1
        if not longest_orf_dna:
            longest_orf_dna = seq_str[:len(seq_str) - (len(seq_str) % 3)]

        protein_seq = str(Seq(longest_orf_dna).translate())
        rare_indices = set()
        for i in range(len(longest_orf_dna) // 3):
            codon = longest_orf_dna[i*3 : i*3+3]
            if codon in RARE_CODONS_TO_FIND:
                rare_indices.add(i)
        return protein_seq, rare_indices
    return seq_str, set()

def extract_sequence_from_pdb(pdb_file):
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)
    sequence, res_ids = "", []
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
    return [int(x) for x in match.group(1).split('+')] if match else []

def process_triplet(fasta_path, pdb_path, pml_path):
    fasta_record = list(SeqIO.parse(fasta_path, "fasta"))[0]
    protein_seq, rare_indices = translate_to_orf(str(fasta_record.seq))
    pdb_seq, pdb_res_ids = extract_sequence_from_pdb(pdb_path)
    pml_residues = parse_pml_residues(pml_path)
    alignments = pairwise2.align.localms(protein_seq, pdb_seq, 2, -1, -10, -0.5)
    if not alignments: return None
    best_align = alignments[0]
    aligned_fasta, aligned_pdb = best_align.seqA, best_align.seqB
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
        elif aligned_pdb[i] != '-':
            pdb_idx_counter += 1

    properties = [{'cys': False, 'motif': False, 'pml': False, 'rare': False} for _ in protein_seq]
    for i, aa in enumerate(protein_seq):
        if aa == 'C': properties[i]['cys'] = True
    for match in re.finditer(r'(?=N[^P][ST])', protein_seq):
        idx = match.start()
        for i in range(idx, idx + 3):
            if i < len(protein_seq): properties[i]['motif'] = True
    for pml_res in pml_residues:
        if pml_res in pdb_to_fasta_map:
            properties[pdb_to_fasta_map[pml_res]]['pml'] = True
    for rare_idx in rare_indices:
        if rare_idx < len(properties): properties[rare_idx]['rare'] = True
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
            
            /* Rigid-Grid Sequence Viewer Layout matching cryptic_epitope script */
            .sequence-viewer {{ 
                background: #ffffff; padding: 20px; border-radius: 5px; border: 1px solid #dee2e6; 
                font-family: "Courier New", Courier, monospace; font-size: 15px;
                overflow-x: auto; white-space: pre; line-height: 1.6;
            }}
            .sequence-viewer span {{
                display: inline-block;
                width: 12px; /* Fixed block width per character */
                text-align: center;
            }}
            .ruler-line {{ color: #adb5bd; margin-bottom: 5px; }}
            .seq-line {{ margin-bottom: 20px; }}

            .info-panel {{ display: flex; gap: 20px; margin-bottom: 25px; }}
            .legend, .file-tracking {{ padding: 15px; background: #e9ecef; border-radius: 5px; font-family: monospace; font-size: 14px; flex: 1; }}

            span[data-cys="true"] {{ color: #155724; background-color: #d4edda; font-weight: bold; border-radius: 3px; }}
            span[data-motif="true"] {{ background-color: #e2d9f3; font-weight: bold; color: #495057; border-radius: 3px; }}
            span[data-pml="true"] {{ color: #d90429; font-weight: bold; }}
            span[data-rare="true"] {{ color: #00bfff; font-weight: bold; }}
            span[data-motif="true"][data-pml="true"] {{ color: #d90429; background-color: #e2d9f3; }}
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
                <span data-cys="true">&nbsp;C&nbsp;</span> : Cysteine<br>
                <span data-rare="true">&nbsp;X&nbsp;</span> : Rare Codon<br>
                <span data-motif="true">&nbsp;NXT&nbsp;</span> : N-Glycan Motif<br>
                <span data-motif="true" data-pml="true">&nbsp;N&nbsp;</span> : Active Glycan
            </div>
        </div>
    """

    for gene_name, sequence, props in results:
        html += f"<div class='card'><h3>Target: {gene_name}</h3><div class='sequence-viewer'>"
        chunk_size = 60
        for i in range(0, len(sequence), chunk_size):
            chunk_seq = sequence[i:i+chunk_size]
            chunk_props = props[i:i+chunk_size]
            
            ruler_num_matrix = [' '] * len(chunk_seq)
            ruler_tick_matrix = [' '] * len(chunk_seq)

            for j in range(len(chunk_seq)):
                pos = i + j + 1
                if pos % 10 == 0:
                    ruler_tick_matrix[j] = '|'
                    s_pos = str(pos)
                    start_idx = j - len(s_pos)
                    if start_idx >= 0:
                        for k, char in enumerate(s_pos):
                            if (start_idx + k) < len(chunk_seq):
                                ruler_num_matrix[start_idx + k] = char
                elif pos % 5 == 0:
                    ruler_tick_matrix[j] = '+'
                else:
                    ruler_tick_matrix[j] = '.'

            ruler_num_html = "".join([f"<span>{c}</span>" for c in ruler_num_matrix])
            ruler_tick_html = "".join([f"<span>{c}</span>" for c in ruler_tick_matrix])
            html += f"<div class='ruler-line'>{ruler_num_html}</div>"
            html += f"<div class='ruler-line'>{ruler_tick_html}</div>"
            
            seq_html = "<div class='seq-line'>"
            for aa, prop in zip(chunk_seq, chunk_props):
                attributes = []
                if prop['cys']: attributes.append('data-cys="true"')
                if prop['motif']: attributes.append('data-motif="true"')
                if prop['pml']: attributes.append('data-pml="true"')
                if prop['rare']: attributes.append('data-rare="true"')
                seq_html += f"<span {' '.join(attributes)}>{aa}</span>"
            seq_html += "</div>"
            html += seq_html
        html += "</div></div>"
    html += "</body></html>"
    with open(HTML_REPORT, "w") as f:
        f.write(html)

def main():
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)
    print("🔍 Searching for file triplets (FASTA + PDB + PML)...")
    matches = match_files()
    if not matches:
        print("⚠️ No matching file sets found. Check directories and names.")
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
        print(f"\n🎉 Corrected map generated at: {HTML_REPORT}")

if __name__ == "__main__":
    main()