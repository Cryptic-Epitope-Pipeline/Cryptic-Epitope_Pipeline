import os
import glob
import math
import csv
from Bio import PDB
from Bio.SeqUtils import seq1

def calculate_distance(coord1, coord2):
    """Calculates the 3D Euclidean distance between two X,Y,Z coordinates."""
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(coord1, coord2)))

def find_disulfide_by_distance(pdb_filepath, cutoff=2.5):
    """
    Reads a PDB file, finds all Cysteine Sulfur (SG) atoms, 
    extracts the Chain ID, and checks the distance.
    """
    cys_sg_atoms = []
    
    try:
        with open(pdb_filepath, 'r') as file:
            for line in file:
                if line.startswith("ATOM  "):
                    atom_name = line[12:16].strip()
                    res_name = line[17:20].strip()
                    
                    if res_name == "CYS" and atom_name == "SG":
                        chain_id = line[21]
                        res_seq = line[22:26].strip()
                        x = float(line[30:38].strip())
                        y = float(line[38:46].strip())
                        z = float(line[46:54].strip())
                        
                        cys_sg_atoms.append({
                            'chain': chain_id,
                            'seq': res_seq,
                            'coords': (x, y, z)
                        })
    except Exception as e:
        print(f"Error reading {pdb_filepath}: {e}")
        return []
        
    pairings = []
    num_atoms = len(cys_sg_atoms)
    
    for i in range(num_atoms):
        for j in range(i + 1, num_atoms):
            atom1 = cys_sg_atoms[i]
            atom2 = cys_sg_atoms[j]
            dist = calculate_distance(atom1['coords'], atom2['coords'])
            
            if dist < cutoff:
                bond_text = f"Chain {atom1['chain']}: C{atom1['seq']} - Chain {atom2['chain']}: C{atom2['seq']}"
                pairings.append({
                    'bond': bond_text,
                    'distance': round(dist, 2)
                })
                
    return pairings

def get_pdb_sequences(pdb_filepath):
    """
    Uses BioPython to extract the amino acid sequence AND the true PDB residue ID.
    This ensures the ruler matches the true physical numbering, even with gaps.
    """
    parser = PDB.PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("protein", pdb_filepath)
    except Exception as e:
        print(f"BioPython error reading {pdb_filepath}: {e}")
        return {}
        
    sequences = {}
    for model in structure:
        for chain in model:
            chain_id = chain.get_id()
            seq_data = []
            for residue in chain:
                if PDB.is_aa(residue, standard=True):
                    # Extract standard amino acid letter and its true PDB residue number
                    res_id = residue.get_id()[1] 
                    aa_letter = seq1(residue.get_resname())
                    seq_data.append({
                        'aa': aa_letter,
                        'res_id': res_id
                    })
            if seq_data:
                sequences[chain_id] = seq_data
        break # Only process the first model
    return sequences

def generate_html_report(all_results, output_path, target_folder, output_csv_path):
    """Generates a comprehensive HTML report with tables, rigid-grid viewers, and legends."""
    
    # Get absolute paths for the tracking legend
    abs_input_dir = os.path.abspath(target_folder)
    abs_output_dir = os.path.abspath(os.path.dirname(output_path) or os.getcwd())
    
    html = f"""
    <html>
    <head>
        <title>Disulfide Bond & Sequence Analysis Report</title>
        <style>
            body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 40px; background-color: #f8f9fa; color: #212529; }}
            h1 {{ color: #1e3a8a; border-bottom: 2px solid #93c5fd; padding-bottom: 10px; }}
            h3 {{ color: #374151; margin-top: 25px; }}
            .card {{ background-color: white; border: 1px solid #e5e7eb; border-radius: 8px; margin-bottom: 30px; box-shadow: 0 4px 6px rgba(0,0,0,0.05); padding: 25px; }}
            .file-header {{ font-size: 20px; font-weight: bold; color: #111827; border-bottom: 1px solid #e5e7eb; padding-bottom: 15px; margin-bottom: 20px; }}
            
            /* Info Panel Styles */
            .info-panel {{ display: flex; gap: 20px; margin-bottom: 25px; }}
            .legend, .file-tracking {{ padding: 15px; background: #e9ecef; border-radius: 5px; font-family: monospace; font-size: 14px; flex: 1; line-height: 1.5; }}

            table {{ width: 100%; border-collapse: collapse; margin-bottom: 30px; }}
            th, td {{ border: 1px solid #d1d5db; padding: 10px 12px; text-align: left; }}
            th {{ background-color: #f3f4f6; }}
            .no-bonds {{ color: #6b7280; font-style: italic; margin-bottom: 30px; }}
            
            /* Rigid-Grid Sequence Viewer Layout */
            .sequence-viewer {{ 
                background: #ffffff; padding: 20px; border-radius: 5px; border: 1px solid #dee2e6; 
                font-family: "Courier New", Courier, monospace; font-size: 15px;
                overflow-x: auto; white-space: pre; line-height: 1.6; margin-bottom: 20px;
            }}
            .sequence-viewer span {{
                display: inline-block;
                width: 12px; /* Rigid, fixed width for perfect alignment */
                text-align: center;
            }}
            .ruler-line {{ color: #adb5bd; margin-bottom: 5px; }}
            .seq-line {{ margin-bottom: 20px; }}

            /* Highlight Cysteines */
            span[data-cys="true"] {{ color: #155724; background-color: #d4edda; font-weight: bold; border-radius: 3px; border-bottom: 2px solid #155724; }}
        </style>
    </head>
    <body>
        <h1>🔬 Disulfide Bond & Sequence Analysis Report</h1>
        
        <div class="info-panel">
            <div class="file-tracking">
                <b>📁 File & Pathway Tracking:</b><br>
                <b>Input Directory:</b> <code>{abs_input_dir}</code><br>
                <b>Output Directory:</b> <code>{abs_output_dir}</code><br>
                <b>Output CSV:</b> <code>{output_csv_path}</code><br>
                <b>Output HTML:</b> <code>{os.path.basename(output_path)}</code><br>
                <b>Files Processed:</b> {len(all_results)} PDB structure(s)
            </div>
            
            <div class="legend">
                <b>🎨 Formatting Legend:</b><br>
                <span data-cys="true">&nbsp;C&nbsp;</span> : Cysteine Residue (Potential Disulfide Bond)<br>
                <br>
                <b>📏 Sequence Ruler Note:</b><br>
                The numerical ruler matches the <i>true physical residue IDs</i> embedded in the PDB file, rather than a generic 1-based index. This ensures the sequence numbers perfectly align with the bond table above it.
            </div>
        </div>
    """

    for result in all_results:
        pdb_file = result['pdb_file']
        bonds = result['bonds']
        sequences = result['sequences']
        
        html += f"<div class='card'><div class='file-header'>⚙️ Target Structure: {pdb_file}</div>"
        
        # --- 1. Disulfide Bond Table ---
        html += "<h3>Measured Disulfide Bonds</h3>"
        if bonds:
            html += "<table><tr><th>Disulfide Bond Pairing</th><th>Distance (Angstroms)</th></tr>"
            for bond in bonds:
                html += f"<tr><td>{bond['bond']}</td><td>{bond['distance']:.2f}</td></tr>"
            html += "</table>"
        else:
            html += "<p class='no-bonds'>No disulfide bonds found within the distance cutoff.</p>"
            
        # --- 2. Rigid Grid Sequence Viewers (True PDB Numbering) ---
        if sequences:
            html += "<h3>Protein Sequences (Cysteines Highlighted)</h3>"
            for chain_id, sequence_data in sequences.items():
                html += f"<h4>Chain {chain_id}</h4><div class='sequence-viewer'>"
                
                chunk_size = 60
                for i in range(0, len(sequence_data), chunk_size):
                    chunk_seq_data = sequence_data[i:i+chunk_size]
                    
                    ruler_num_matrix = [' '] * len(chunk_seq_data)
                    ruler_tick_matrix = [' '] * len(chunk_seq_data)

                    # Build ruler based on true PDB ID (pos)
                    for j, res_info in enumerate(chunk_seq_data):
                        pos = res_info['res_id']
                        if pos % 10 == 0:
                            ruler_tick_matrix[j] = '|'
                            s_pos = str(pos)
                            start_idx = j - len(s_pos)
                            if start_idx >= 0:
                                for k, char in enumerate(s_pos):
                                    if (start_idx + k) < len(chunk_seq_data):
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
                    for res_info in chunk_seq_data:
                        aa = res_info['aa']
                        if aa == 'C':
                            seq_html += f"<span data-cys='true'>{aa}</span>"
                        else:
                            seq_html += f"<span>{aa}</span>"
                    seq_html += "</div>"
                    html += seq_html
                    
                html += "</div>"
        else:
            html += "<p class='no-bonds'>No standard protein sequences could be extracted from this PDB.</p>"
            
        html += "</div>" # Close Card

    html += "</body></html>"
    
    with open(output_path, 'w') as f:
        f.write(html)
    print(f"📄 Enhanced HTML report saved to: {output_path}")

def process_pdb_folder(folder_path, output_csv_path, output_html_path):
    """Iterates through all .pdb files, processes them, and saves results."""
    search_pattern = os.path.join(folder_path, "*.pdb")
    pdb_files = glob.glob(search_pattern)
    
    if not pdb_files:
        print(f"⚠️ No PDB files found in the folder: {folder_path}")
        return
        
    print(f"🔍 Found {len(pdb_files)} PDB file(s). Analyzing...\n" + "-"*50)
    
    all_results = []
    
    for pdb_file in pdb_files:
        filename = os.path.basename(pdb_file)
        print(f"🚀 Processing: {filename}")
        
        bonds = find_disulfide_by_distance(pdb_file)
        sequences = get_pdb_sequences(pdb_file)
        
        all_results.append({
            'pdb_file': filename, 
            'bonds': bonds,
            'sequences': sequences
        })
        
        if bonds:
            for bond in bonds:
                print(f"  - {bond['bond']} (Distance: {bond['distance']:.2f} Å)")
        else:
            print("  - No disulfide bonds found.")
        print("-" * 50)
    
    # Write the CSV file
    with open(output_csv_path, mode='w', newline='') as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(['PDB File', 'Disulfide Bond Pairing', 'Distance (Angstroms)'])
        for result in all_results:
            if result['bonds']:
                for bond in result['bonds']:
                    writer.writerow([result['pdb_file'], bond['bond'], bond['distance']])
    print(f"📈 CSV spreadsheet saved to: {output_csv_path}")

    # Generate the Enhanced HTML report passing in folder names for the tracking panel
    generate_html_report(all_results, output_html_path, folder_path, output_csv_path)

if __name__ == "__main__":
    target_folder = "matching_pdbs_to_fastas" 
    output_spreadsheet = "disulfide_results.csv"
    output_report_html = "disulfide_sequence_report.html" 
    
    process_pdb_folder(target_folder, output_spreadsheet, output_report_html)