import os
import json
import urllib.request
import urllib.parse
import time
import pandas as pd
import warnings

# Suppress openpyxl warnings that may appear when reading Excel files
warnings.filterwarnings('ignore', category=UserWarning, module='openpyxl')

# ==========================================
# 1. CONFIGURATION
# ==========================================
# Define the main project directory on your Desktop
PROJECT_DIR = os.path.join(os.path.expanduser("~"), "Desktop", "protein_project")
OUTPUT_DIR = "alphafold_best_pdbs"

# Ensure the output directory exists within the project folder
os.makedirs(os.path.join(PROJECT_DIR, OUTPUT_DIR), exist_ok=True)

# ==========================================
# 2. HELPER: GET UNIPROT ID & OFFICIAL GENE NAME
# ==========================================
def get_best_uniprot_id(gene_name):
    """
    Searches UniProt for the gene name or alias.
    Uses a multi-pass approach to ensure the correct primary gene is selected
    over a secondary synonym if they share the same name (e.g., NRP1 vs NELL1).
    """
    # Search for exact gene name matches first
    query = f"(gene_exact:{gene_name}) AND (organism_id:9606) AND (reviewed:true)"
    url = f"https://rest.uniprot.org/uniprotkb/search?query={urllib.parse.quote(query)}&size=5&format=json"
    
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req) as response:
            data = json.loads(response.read().decode('utf-8'))
            
            # Fallback to broader search if exact search is completely empty
            if not data.get("results"):
                broad_query = f"(gene:{gene_name}) AND (organism_id:9606) AND (reviewed:true)"
                broad_url = f"https://rest.uniprot.org/uniprotkb/search?query={urllib.parse.quote(broad_query)}&size=5&format=json"
                req2 = urllib.request.Request(broad_url, headers={'User-Agent': 'Mozilla/5.0'})
                with urllib.request.urlopen(req2) as response2:
                    data = json.loads(response2.read().decode('utf-8'))

            if data.get("results"):
                results = data["results"]
                best_result = None
                
                # PASS 1: Look for exact match in PRIMARY gene name
                for res in results:
                    if "genes" in res and len(res["genes"]) > 0:
                        primary_name = res["genes"][0].get("geneName", {}).get("value", "").upper()
                        if primary_name == gene_name.upper():
                            best_result = res
                            break
                
                # PASS 2: Look for exact match in ANY gene synonym (Alias)
                if not best_result:
                    for res in results:
                        if "genes" in res and len(res["genes"]) > 0:
                            synonyms = [s.get("value", "").upper() for s in res["genes"][0].get("synonyms", [])]
                            if gene_name.upper() in synonyms:
                                best_result = res
                                break
                
                # PASS 3: Fallback to the highest-scoring result returned by UniProt
                if not best_result:
                    best_result = results[0]

                uniprot_id = best_result["primaryAccession"]
                
                # Extract the OFFICIAL Primary Gene Name from UniProt
                official_gene_name = gene_name # Fallback
                if "genes" in best_result and len(best_result["genes"]) > 0:
                    if "geneName" in best_result["genes"][0]:
                        official_gene_name = best_result["genes"][0]["geneName"]["value"]
                        
                return uniprot_id, official_gene_name
                
    except Exception as e:
        print(f"    [!] UniProt API error for {gene_name}: {e}")
        
    return None, None

# ==========================================
# 3. HELPER: GET ALPHAFOLD PDB
# ==========================================
def download_alphafold_pdb(input_name, official_name, uniprot_id):
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    
    try:
        req = urllib.request.Request(api_url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req) as response:
            data = json.loads(response.read().decode('utf-8'))
            
            if data:
                pdb_url = data[0].get("pdbUrl")
                if not pdb_url:
                    print(f"    [!] No .pdb URL found in AlphaFold for {uniprot_id}")
                    return False
                    
                # Standardize the filename using the OFFICIAL name and save to the project directory
                filename = f"{official_name}_{uniprot_id}.pdb"
                filepath = os.path.join(PROJECT_DIR, OUTPUT_DIR, filename)
                
                # Download the file
                urllib.request.urlretrieve(pdb_url, filepath)
                print(f"    ✅ Downloaded: {filename}")
                return True
                
    except urllib.error.HTTPError as e:
        if e.code == 404:
            print(f"    [!] AlphaFold does not have a prediction for {uniprot_id} ({official_name})")
        else:
            print(f"    [!] AlphaFold API HTTP Error: {e}")
    except Exception as e:
        print(f"    [!] Error downloading {uniprot_id}: {e}")
        
    return False

# ==========================================
# 4. HELPER TO READ GENES FROM A FILE
# ==========================================
def read_genes_from_file(filepath):
    """Reads the first column from an Excel, CSV, or TXT file."""
    genes = []
    try:
        if filepath.endswith('.xlsx'):
            df = pd.read_excel(filepath, engine='openpyxl')
        elif filepath.endswith('.csv'):
            df = pd.read_csv(filepath)
        elif filepath.endswith('.txt'):
            df = pd.read_csv(filepath, header=None)
        else:
            print(f"❌ Unsupported file format: {os.path.basename(filepath)}")
            return []
            
        # Use the first column, drop empty rows, and convert to a list
        if not df.empty:
            genes = df.iloc[:, 0].dropna().astype(str).tolist()
            
    except Exception as e:
        print(f"❌ Error reading file {os.path.basename(filepath)}: {e}")
        
    return genes

# ==========================================
# 5. MAIN BATCH DOWNLOADER
# ==========================================
def process_genes(genes_to_download):
    """The core logic to process a list of gene names."""
    if not genes_to_download:
        print("No genes to process.")
        return

    print(f"🔍 Starting AlphaFold Downloader for {len(genes_to_download)} genes...")
    print(f"📁 Saving to: {os.path.join(PROJECT_DIR, OUTPUT_DIR)}\n")
    
    success_count = 0
    fail_count = 0

    for idx, gene in enumerate(genes_to_download, 1):
        gene_cleaned = str(gene).strip()
        print(f"[{idx}/{len(genes_to_download)}] Searching: {gene_cleaned}")

        # 1. Map to UniProt & Get Official Name
        uniprot_id, official_name = get_best_uniprot_id(gene_cleaned)
        
        if not uniprot_id:
            print(f"    ❌ Could not find a reviewed human UniProt ID for {gene_cleaned}")
            fail_count += 1
            continue
            
        if gene_cleaned.upper() != official_name.upper():
            print(f"    🔄 Alias Detected! Standardizing '{gene_cleaned}' -> '{official_name}'")
            
        print(f"    🧬 Found UniProt ID: {uniprot_id}")

        # 2. Download from AlphaFold
        success = download_alphafold_pdb(gene_cleaned, official_name, uniprot_id)
        if success:
            success_count += 1
        else:
            fail_count += 1
            
        # Be polite to the APIs
        time.sleep(1.0)

    print("\n" + "=" * 50)
    print("🎉 Batch Download Complete!")
    print(f"📊 Summary: {success_count} downloaded, {fail_count} failed.")

# ==========================================
# 6. MAIN EXECUTION BLOCK
# ==========================================
def main():
    print("=" * 60)
    print("🧬 AlphaFold PDB Downloader")
    print("=" * 60)
    
    user_input = input(
        "Enter a single gene name (e.g., EGFR) or a filename\n"
        f"(e.g., my_genes.xlsx) located in '{PROJECT_DIR}':\n> "
    ).strip()
    
    genes_to_process = []
    
    # Check if the input is likely a filename
    if '.' in user_input and not ' ' in user_input:
        filepath = os.path.join(PROJECT_DIR, user_input)
        if os.path.exists(filepath):
            print(f"\nReading genes from file: {user_input}...")
            genes_to_process = read_genes_from_file(filepath)
        else:
            print(f"\n❌ Error: File not found at '{filepath}'")
            print("Please make sure the file is in your Protein_Project folder.")
    
    # Otherwise, treat it as a single gene or a space/comma-separated list
    else:
        # Split by comma or space to handle multiple gene entries
        genes_to_process = [g.strip() for g in user_input.replace(',', ' ').split() if g.strip()]

    # Run the processing logic with the collected gene list
    process_genes(genes_to_process)

if __name__ == "__main__":
    # Ensure the main project directory exists before starting
    if not os.path.exists(PROJECT_DIR):
        print(f"Creating project directory: {PROJECT_DIR}")
        os.makedirs(PROJECT_DIR)
        
    main()