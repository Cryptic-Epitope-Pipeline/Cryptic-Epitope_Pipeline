import os
import re
import sys
import subprocess
from Bio import SeqIO
from Bio.Seq import Seq

def find_nglyco_sites(sequence):
    pattern = re.compile(r'(?=(N[^P][ST]))')
    return [m.start() for m in pattern.finditer(sequence)]

def is_likely_dna(sequence):
    sample = sequence[:500].upper()
    if not sample: return False
    dna_count = sum(1 for char in sample if char in "ACGTN")
    return (dna_count / len(sample)) > 0.85

def find_largest_orf_with_dna(dna_sequence):
    seq = Seq(dna_sequence)
    best_protein = ""
    best_dna = ""
    
    for strand, nuc in [(+1, seq), (-1, seq.reverse_complement())]:
        for frame in range(3):
            length = len(nuc) - frame
            valid_len = length - (length % 3)
            dna_frame = str(nuc[frame:frame+valid_len])
            translated = str(Seq(dna_frame).translate())
            
            start_idx = 0
            while True:
                start_idx = translated.find('M', start_idx)
                if start_idx == -1: break
                
                end_idx = translated.find('*', start_idx)
                if end_idx == -1: end_idx = len(translated)
                
                prot_len = end_idx - start_idx
                if prot_len > len(best_protein):
                    best_protein = translated[start_idx:end_idx]
                    best_dna = dna_frame[start_idx*3 : end_idx*3]
                
                start_idx += 1
                
    return best_protein, best_dna

def generate_sequence_html(protein, dna, sites, local_radius=5):
    affected = set()
    for s in sites:
        for x in range(max(0, s - local_radius), min(len(protein), s + 3 + local_radius)):
            affected.add(x)
            
    html_parts = ["<div class='sequence-block'>"]
    
    # Adjust chunk size so it fits on a standard printed page without scrolling
    chunk_size = 25 if dna else 60
    
    for i in range(0, len(protein), chunk_size):
        prot_chunk = protein[i:i+chunk_size]
        
        if dna:
            dna_chunk = dna[i*3:(i*3)+(len(prot_chunk)*3)]
            ruler = [" "] * (len(prot_chunk) * 3)
            
            for j in range(len(prot_chunk)):
                pos = i + j + 1
                center = j * 3 + 1
                if pos % 10 == 0:
                    for k, char in enumerate(str(pos)):
                        if center + k < len(ruler): ruler[center + k] = char
                elif pos % 5 == 0:
                    ruler[center] = "|"
                else:
                    ruler[center] = "."
                    
            ruler_str = "".join(ruler)
            
            prt_str = ""
            for j, aa in enumerate(prot_chunk):
                # Using standard CSS coloring to ensure it prints well
                formatted_aa = f"<span class='red'> {aa} </span>" if (i + j) in affected else f" {aa} "
                prt_str += formatted_aa
                
            html_parts.append(f"<div class='chunk'>")
            html_parts.append(f"RULR: {ruler_str}")
            html_parts.append(f"DNA:  {dna_chunk}")
            html_parts.append(f"PRT:  {prt_str}")
            html_parts.append(f"</div><br>")
            
        else:
            ruler = ["."] * len(prot_chunk)
            for j in range(len(prot_chunk)):
                pos = i + j + 1
                if pos % 10 == 0:
                    for k, char in enumerate(reversed(str(pos))):
                        if j - k >= 0: ruler[j - k] = char
                elif pos % 5 == 0:
                    ruler[j] = "|"
                    
            ruler_str = "".join(ruler)
            prt_str = ""
            for j, aa in enumerate(prot_chunk):
                formatted_aa = f"<span class='red'>{aa}</span>" if (i + j) in affected else aa
                prt_str += formatted_aa
                
            html_parts.append(f"<div class='chunk'>")
            html_parts.append(f"RULR: {ruler_str}")
            html_parts.append(f"PRT:  {prt_str}")
            html_parts.append(f"</div><br>")
            
    html_parts.append("</div>")
    return "\n".join(html_parts)

def main():
    print("=== N-Glycosylation HTML Assessor (Print Optimized) ===")
    desktop_folder = os.path.expanduser("~/Desktop/My_gene_sequences")
    reports_folder = os.path.expanduser("~/Desktop/Glyco_Reports")
    
    if not os.path.exists(desktop_folder):
        print(f"❌ Error: Folder 'My_gene_sequences' not found on Desktop.")
        sys.exit(1)

    os.makedirs(reports_folder, exist_ok=True)

    fasta_files = [f for f in os.listdir(desktop_folder) if f.lower().endswith(('.fasta', '.fa'))]
    if not fasta_files:
        print(f"❌ No sequence files found in {desktop_folder}.")
        sys.exit(1)

    print(f"✅ Processing {len(fasta_files)} sequence file(s)... Please wait.\n")

    # CSS updated for standard 8.5x11 / A4 page viewing and physical printing
    html_template_start = """<!DOCTYPE html>
    <html>
    <head>
    <title>Glycosylation Report</title>
    <style>
        body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; background: #f0f2f5; padding: 20px; }
        /* Max width set to closely mimic a physical piece of paper */
        .container { max-width: 850px; margin: 0 auto; background: white; padding: 30px; border-radius: 8px; box-shadow: 0 4px 12px rgba(0,0,0,0.1); }
        h1 { color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 10px; font-size: 1.5em; }
        .file-card { border: 1px solid #e1e8ed; margin-bottom: 20px; padding: 20px; border-radius: 8px; background: #fff; }
        .file-header { font-size: 1.1em; font-weight: bold; margin-bottom: 15px; color: #34495e; }
        .status-badge { display: inline-block; padding: 4px 8px; border-radius: 4px; font-size: 0.85em; font-weight: bold; background: #e8f4fd; color: #2980b9; margin-bottom: 10px; }
        .sequence-block { font-family: "Courier New", Courier, monospace; font-size: 13px; white-space: pre; background: #f8f9fa; padding: 15px; border: 1px solid #e1e8ed; border-radius: 5px; overflow-x: hidden; line-height: 1.3; }
        .red { color: #d32f2f; font-weight: bold; background: #ffcdd2; }
        .chunk { margin-bottom: 8px; }
        
        /* Print-specific rules so it looks perfect when printed or saved as PDF */
        @media print {
            body { background: transparent; padding: 0; }
            .container { box-shadow: none; max-width: 100%; padding: 0; }
            .file-card { border: none; padding: 0; }
            .sequence-block { border: none; background: transparent; padding: 0; }
            /* Ensures background colors (like the red highlights) show up on paper */
            * { -webkit-print-color-adjust: exact !important; color-adjust: exact !important; }
            @page { margin: 0.5in; size: letter; }
        }
    </style>
    </head>
    <body>
    <div class="container">
    <h1>🧬 N-Glycosylation Local Misfolding Report</h1>
    <p>Regions potentially subjected to local structural misfolding upon N-glycan absence are highlighted in <span class="red">RED</span>.</p>
    """
    
    html_template_end = "</div></body></html>"

    for file_name in fasta_files:
        file_path = os.path.join(desktop_folder, file_name)
        file_base_name = os.path.splitext(file_name)[0]
        report_path = os.path.join(reports_folder, f"{file_base_name}_Report.html")
        
        html_content = html_template_start
        
        try:
            for record in SeqIO.parse(file_path, "fasta"):
                raw_sequence = str(record.seq).upper()
                protein_sequence = raw_sequence
                dna_sequence = ""
                is_translated = False
                
                if is_likely_dna(raw_sequence):
                    protein_sequence, dna_sequence = find_largest_orf_with_dna(raw_sequence)
                    is_translated = True

                html_content += f"<div class='file-card'>"
                html_content += f"<div class='file-header'>📁 {file_name} | ID: {record.id}</div>"
                
                if is_translated:
                    html_content += f"<div class='status-badge'>🔄 Translated from Largest ORF</div><br>"
                
                if not protein_sequence:
                    html_content += f"<p>❌ Error: Could not find a valid Open Reading Frame.</p></div>"
                    continue

                sites = find_nglyco_sites(protein_sequence)
                
                if not sites:
                    html_content += f"<p>Result: No valid N-glycosylation motifs (N-X-S/T) found.</p>"
                else:
                    html_content += f"<p>📍 <strong>{len(sites)} Motifs Detected at:</strong> {[s + 1 for s in sites]}</p>"
                    html_content += generate_sequence_html(protein_sequence, dna_sequence, sites)
                    
                html_content += "</div>"
                
            html_content += html_template_end
            
            with open(report_path, "w", encoding="utf-8") as f:
                f.write(html_content)
                
        except Exception as e:
            print(f"❌ Error reading file {file_name}: {e}")

    print(f"🎉 Analysis Complete! All print-ready reports saved in 'Glyco_Reports'.\n")
    subprocess.call(["open", reports_folder])

if __name__ == "__main__":
    main()
