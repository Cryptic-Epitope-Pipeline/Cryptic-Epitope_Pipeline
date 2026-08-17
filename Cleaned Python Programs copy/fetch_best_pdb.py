import os
import requests
import time
import urllib3

# Suppress warnings from bypassing SSL on firewall networks
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

def get_uniprot_id(gene_name):
    """Queries UniProt to resolve gene aliases and get the REVIEWED canonical Human protein ID."""
    url = f"https://rest.uniprot.org/uniprotkb/search?query=(gene:{gene_name}) AND (taxonomy_id:9606) AND (reviewed:true)&fields=accession&size=1"
    
    try:
        response = requests.get(url, verify=False)
        if response.status_code == 200:
            data = response.json()
            if data.get('results'):
                return data['results'][0]['primaryAccession']
    except Exception as e:
        pass
    return None

def get_best_pdb_id(uniprot_id):
    """Uses a robust Full-Text search to find structures for the UniProt ID."""
    url = "https://search.rcsb.org/rcsbsearch/v2/query"
    
    payload = {
        "query": {
            "type": "terminal",
            "service": "full_text",
            "parameters": {
                "value": uniprot_id
            }
        },
        "return_type": "entry",
        "request_options": {
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
            "paginate": {"start": 0, "rows": 1}
        }
    }
    
    try:
        response = requests.post(url, json=payload, verify=False)
        if response.status_code == 200:
            data = response.json()
            if data.get('result_set'):
                return data['result_set'][0]['identifier']
    except Exception as e:
        pass
    return None

def download_pdb(pdb_id, gene_name, output_folder):
    """Downloads the PDB file from the RCSB servers."""
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    try:
        response = requests.get(url, verify=False)
        if response.status_code == 200:
            filename = f"{gene_name}_{pdb_id}.pdb"
            filepath = os.path.join(output_folder, filename)
            with open(filepath, 'w') as file:
                file.write(response.text)
            return True
    except Exception as e:
        pass
    return False

def find_folder_fast_and_insensitive(target_folder_name):
    """
    Searches your computer for a directory, ignoring exact capitalization. 
    Skips deep system folders to be lightning fast.
    """
    home_dir = os.path.expanduser("~")
    target_lower = target_folder_name.lower()
    
    for root, dirs, files in os.walk(home_dir):
        # Prune the search tree: skip hidden folders and massive system folders
        dirs[:] = [d for d in dirs if not d.startswith('.') and d not in ['Library', 'Applications', 'Public', 'Pictures', 'Music', 'Movies']]
        
        for directory in dirs:
            if directory.lower() == target_lower:
                return os.path.join(root, directory)
                
    return None

def main():
    print("-" * 50)
    print("🧬 Automated PDB Fetcher (Smart Folder Mode)")
    print("-" * 50)

    # 1. Intelligently locate the input folder
    input_folder_name = "Final_Aligned_Analysis"
    print(f"🔍 Searching for '{input_folder_name}'...")
    
    input_folder_path = find_folder_fast_and_insensitive(input_folder_name)

    # Fallback just in case you meant the sequence folder directly
    if not input_folder_path:
        print(f"⚠️ Could not find '{input_folder_name}'. Trying 'My_Gene_Sequences' instead...")
        input_folder_path = find_folder_fast_and_insensitive("My_Gene_Sequences")

    if not input_folder_path:
        print("❌ Error: Could not find your analysis or sequence folders.")
        return

    print(f"✅ Found source folder at: {input_folder_path}")

    # 2. SMART ROUTING: Try to find your main 'Protein_Project' folder first
    project_folder_path = find_folder_fast_and_insensitive("Protein_Project")
    
    if project_folder_path:
        # If 'Protein_Project' exists, place it inside
        output_folder_path = os.path.join(project_folder_path, 'matching_pdbs_to_fastas')
    else:
        # Fallback to the parent of the folder we found (e.g. Desktop)
        parent_directory = os.path.dirname(input_folder_path)
        output_folder_path = os.path.join(parent_directory, 'matching_pdbs_to_fastas')

    if not os.path.exists(output_folder_path):
        os.makedirs(output_folder_path)
        
    print(f"📁 Saving PDBs to: {output_folder_path}\n")

    # 3. Extract unique gene names from the files in the folder
    genes = []
    for filename in os.listdir(input_folder_path):
        # Skip hidden files like .DS_Store
        if filename.startswith('.'):
            continue
            
        # Strip the file extension (.html, .fasta, .fa, etc.) to get the raw gene name
        gene_name = os.path.splitext(filename)[0]
        
        if gene_name not in genes:
            genes.append(gene_name)

    if not genes:
        print(f"[-] No files found inside {input_folder_path} to read gene names from.")
        return

    print(f"Loaded {len(genes)} unique genes for processing.\n")

    # 4. Process each gene dynamically
    for idx, gene in enumerate(genes, 1):
        print(f"[{idx}/{len(genes)}] Processing: {gene}...")
        
        uniprot_id = get_uniprot_id(gene)
        if not uniprot_id:
            print(f"  [-] No Reviewed Human UniProt ID found. Skipping.")
            continue
            
        print(f"  [+] UniProt ID: {uniprot_id}")
        
        pdb_id = get_best_pdb_id(uniprot_id)
        if not pdb_id:
            print(f"  [-] No structures found in PDB.")
            continue
            
        print(f"  [+] Best Structure: {pdb_id}")
        
        success = download_pdb(pdb_id, gene, output_folder_path)
        if success:
            print(f"  [✓] Downloaded {gene}_{pdb_id}.pdb")
        else:
            print(f"  [x] Failed to download.")
            
        # 1-second delay so we don't get blocked by the databases for spamming
        time.sleep(1)
        print()

    print("-" * 50)
    print(f"✅ Finished! Check the '{output_folder_path}' folder.")

if __name__ == "__main__":
    main()
