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

def main():
    # Set up target directories on the Desktop
    desktop = os.path.join(os.path.expanduser('~'), 'Desktop')
    project_folder = os.path.join(desktop, 'Protein_Project')
    
    input_folder = os.path.join(project_folder, 'My_Gene_Sequences')
    output_folder = os.path.join(project_folder, 'matching_pdbs_to_fastas')

    # Verify input folder exists
    if not os.path.exists(input_folder):
        print(f"[-] Error: Input folder not found at {input_folder}")
        print("Please ensure your .fasta or .fa files are in that location.")
        return

    # Create output folder if it doesn't exist
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    print("-" * 50)
    print("🧬 Automated PDB Fetcher (Directory Parsing Mode)")
    print("-" * 50)

    # 1. Read the input directory for .fasta or .fa files
    files_in_dir = os.listdir(input_folder)
    fasta_files = [f for f in files_in_dir if f.endswith('.fasta') or f.endswith('.fa')]
    
    if not fasta_files:
        print(f"[-] No .fasta or .fa files found in {input_folder}")
        return

    # 2. Extract gene names (strip the extension) and remove duplicates
    genes = []
    for filename in fasta_files:
        gene_name = os.path.splitext(filename)[0] # removes the extension
        if gene_name not in genes:
            genes.append(gene_name)

    print(f"Found {len(fasta_files)} FASTA files.")
    print(f"Loaded {len(genes)} unique genes for processing.\n")

    # 3. Process each gene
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
        
        success = download_pdb(pdb_id, gene, output_folder)
        if success:
            print(f"  [✓] Downloaded {gene}_{pdb_id}.pdb")
        else:
            print(f"  [x] Failed to download.")
            
        # 1-second delay so we don't get blocked by the databases for spamming
        time.sleep(1)
        print()

    print("-" * 50)
    print(f"✅ Finished! Check the '{output_folder}' folder.")

if __name__ == "__main__":
    main()
