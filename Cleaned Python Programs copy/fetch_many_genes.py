import os
import time
import json
import urllib.request
import urllib.parse
from Bio import Entrez
from Bio import SeqIO

# ==========================================
# 1. HELPER: GET OFFICIAL GENE NAME (Alias Resolution)
# ==========================================
def get_official_gene_name(gene_name):
    """
    Searches UniProt to resolve aliases and return the official primary gene symbol.
    Uses the 3-pass validation method to ensure accuracy.
    """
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
                
                # PASS 3: Fallback to the highest-scoring result returned
                if not best_result:
                    best_result = results[0]

                # Extract the OFFICIAL Primary Gene Name
                official_gene_name = gene_name # Fallback
                if "genes" in best_result and len(best_result["genes"]) > 0:
                    if "geneName" in best_result["genes"][0]:
                        official_gene_name = best_result["genes"][0]["geneName"]["value"]
                        
                return official_gene_name
                
    except Exception as e:
        print(f"    [!] UniProt API error for {gene_name}: {e}")
        
    return gene_name # Fallback to original name if API fails

# ==========================================
# 2. HELPER: GET NCBI ORF (GenBank)
# ==========================================
def get_gene_orf(gene_name, email, species="human"):
    """
    Retrieves the Open Reading Frame (ORF) of a gene from GenBank.
    Returns the ORF sequence or an error string.
    """
    Entrez.email = email
    # Use standard brackets for NCBI search term mapping
    search_term = f'({gene_name}[Gene Name]) AND {species}[Organism]'
    
    try:
        # Search for the gene
        handle = Entrez.esearch(db="nucleotide", term=search_term, retmax="1")
        record = Entrez.read(handle)
        handle.close()
        
        if not record["IdList"]:
            return f"Error: Gene '{gene_name}' not found for species '{species}'."
        
        # Fetch the full record
        gene_id = record["IdList"][0]
        handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype="gb", retmode="text")
        genbank_record = SeqIO.read(handle, "genbank")
        handle.close()
        
        # Find the coding sequence (CDS) and extract it
        for feature in genbank_record.features:
            if feature.type == "CDS":
                orf_sequence = feature.location.extract(genbank_record.seq)
                return str(orf_sequence)
                
        return f"Error: ORF (CDS) not found for gene '{gene_name}' in record {gene_id}."
        
    except Exception as e:
        return f"Error: An exception occurred for gene '{gene_name}'. Details: {e}"

# ==========================================
# 3. MAIN EXECUTION BLOCK
# ==========================================
if __name__ == '__main__':
    print("-" * 60)
    print("🧬 GenBank ORF Fetcher (with Smart Alias Resolution)")
    print("-" * 60)
    
    # 1. Ask the user for the list of genes
    print("Enter your list of genes separated by commas.")
    print("Example: EGFR, ErbB3, HER2, Ace, ABCA1, TNFR\n")
    
    user_input = input("> Gene List: ")
    
    # Clean up the input: split by comma, remove extra spaces, and ignore empty entries
    target_genes = [gene.strip() for gene in user_input.split(',') if gene.strip()]
    
    if not target_genes:
        print("❌ No genes were entered. Exiting program.")
        exit()
        
    # 2. Configuration
    target_species = "human"
    user_email = "crypticepitopepipeline@gmail.com"
    
    # --- PATH SETUP ---
    desktop_path = os.path.expanduser("~/Desktop")
    project_path = os.path.join(desktop_path, "Protein_Project")
    output_folder = os.path.join(project_path, "gene_summaries") # Use gene_summaries for sequence storage
    
    # Create the folder if it doesn't exist
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
        print(f"[+] Created directory: {output_folder}")
    
    # --- SCRIPT EXECUTION ---
    print(f"\nStarting ORF retrieval for {len(target_genes)} genes.")
    print(f"Results will be saved to: '{output_folder}/'\n")
    
    # Loop through each gene name in your list
    for i, gene_name in enumerate(target_genes):
        print(f"[{i + 1}/{len(target_genes)}] Processing: {gene_name}")
        
        # --- NEW: Alias Resolution Step ---
        official_name = get_official_gene_name(gene_name)
        if gene_name.upper() != official_name.upper():
            print(f"    🔄 Alias Detected! Standardizing '{gene_name}' -> '{official_name}'")
        else:
            print(f"    🧬 Official Name Confirmed: {official_name}")
        
        # Call our function to get the ORF using the OFFICIAL name
        orf_sequence = get_gene_orf(official_name, user_email, target_species)
        
        # Write the result to its own individual file in FASTA format
        if not orf_sequence.startswith("Error:"):
            file_path = os.path.join(output_folder, f"{official_name}.fasta")
            
            with open(file_path, 'w') as output_file:
                # FASTA header format: >official_name [species]
                fasta_header = f">{official_name} [{target_species}]"
                output_file.write(fasta_header + "\n") # Write the header
                output_file.write(orf_sequence + "\n") # Write the sequence
            print(f"    ✅ Successfully saved to: {official_name}.fasta")
        else:
            # If there was an error, print it to the screen
            print(f"    ❌ -> {orf_sequence}")
            
        # Be polite to the NCBI & UniProt servers
        time.sleep(1.0)
        print()
        
    print("🎉 All processing complete. Check your 'gene_summaries' folder!")