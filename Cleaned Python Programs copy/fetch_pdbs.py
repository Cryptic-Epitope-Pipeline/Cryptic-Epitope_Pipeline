import os
from Bio.PDB import PDBList

def main():
    # 1. PLACEHOLDER: Insert your PDB IDs here later.
    # Keep them inside the quotation marks, separated by commas.
    pdb_ids = ["1CRN", "4EGFR", "1XYZ"]
    
    # 2. Name of the folder where the structures will be saved
    download_folder = "pdb_structures"
    
    # Check if the folder exists; if not, create it automatically
    if not os.path.exists(download_folder):
        os.makedirs(download_folder)
        print(f"Created folder: {download_folder}")
        
    # 3. Initialize the Biopython PDB downloader
    pdbl = PDBList()
    
    # 4. Loop through your list and download each file
    print(f"\nStarting download of {len(pdb_ids)} proteins...")
    
    for pdb_id in pdb_ids:
        print(f"Fetching {pdb_id}...")
        # retrieve_pdb_file downloads the file in standard .pdb format
        pdbl.retrieve_pdb_file(pdb_id, pdir=download_folder, file_format='pdb')
        
    print("\n✅ All downloads complete!")
    print(f"Your files are located in the '{download_folder}' folder.")

if __name__ == "__main__":
    main()
