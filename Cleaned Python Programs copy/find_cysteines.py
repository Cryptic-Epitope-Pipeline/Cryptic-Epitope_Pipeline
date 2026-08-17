import os
import glob
import math
import csv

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
                        # Chain ID is always at column 22 (index 21 in Python)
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
                display_text = f"{bond_text} (Distance: {dist:.2f} Å)"
                
                # We store both the display text and the raw data for the CSV
                pairings.append({
                    'display': display_text,
                    'bond': bond_text,
                    'distance': round(dist, 2)
                })
                
    return pairings

def process_pdb_folder(folder_path, output_csv_path):
    """Iterates through all .pdb files and saves results to a CSV spreadsheet."""
    search_pattern = os.path.join(folder_path, "*.pdb")
    pdb_files = glob.glob(search_pattern)
    
    if not pdb_files:
        print(f"No PDB files found in the folder: {folder_path}")
        return
        
    print(f"Found {len(pdb_files)} PDB file(s). Analyzing...\n")
    print("-" * 50)
    
    # Open a new CSV file to save the results
    with open(output_csv_path, mode='w', newline='') as csv_file:
        writer = csv.writer(csv_file)
        # Write the header row of the spreadsheet
        writer.writerow(['PDB File', 'Disulfide Bond Pairing', 'Distance (Angstroms)'])
        
        for pdb_file in pdb_files:
            filename = os.path.basename(pdb_file)
            print(f"File: {filename}")
            
            bonds = find_disulfide_by_distance(pdb_file)
            
            if bonds:
                for bond in bonds:
                    # Print to the Terminal screen
                    print(bond['display'])
                    # Write the row into the CSV spreadsheet
                    writer.writerow([filename, bond['bond'], bond['distance']])
            else:
                print("No disulfide bonds found.")
                
            print("-" * 50)
            
    print(f"✅ Analysis complete! Results saved to: {output_csv_path}")

if __name__ == "__main__":
    # CHANGED: Now looks in matching_pdbs_to_fastas instead of pdb_files
    target_folder = "matching_pdbs_to_fastas" 
    output_spreadsheet = "disulfide_results.csv"
    process_pdb_folder(target_folder, output_spreadsheet)
