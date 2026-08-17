import os
import re
import textwrap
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
def get_gene_orf_details(gene_name, email, species="human"):
    """
    Retrieves the ORF and standard gene symbol from GenBank.
    """
    Entrez.email = email
    search_term = f'({gene_name}[Gene Name]) AND {species}[Organism]'
    
    try:
        handle = Entrez.esearch(db="nucleotide", term=search_term, retmax="1")
        record = Entrez.read(handle)
        handle.close()
    except Exception as e:
        return None, f"NCBI Entrez search failed. Error: {e}"

    if not record["IdList"]:
        return None, f"Gene '{gene_name}' not found in NCBI Nucleotide for species '{species}'."

    gene_id = record["IdList"][0]
    
    try:
        handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype="gb", retmode="text")
        genbank_record = SeqIO.read(handle, "genbank")
        handle.close()
    except Exception as e:
        return None, f"Could not retrieve GenBank record {gene_id}. Error: {e}"

    for feature in genbank_record.features:
        if feature.type == "CDS":
            orf_sequence = str(feature.location.extract(genbank_record.seq))
            return orf_sequence, "Success"
            
    return None, f"ORF (CDS) not found in GenBank record {gene_id}."

# ==========================================
# 3. HELPER: FASTA FORMATTER
# ==========================================
def format_standard_fasta(header, sequence, line_length=80):
    """
    Formats the sequence into a standard FASTA format with wrapped lines.
    """
    lines = [f">{header}"]
    lines.extend(textwrap.wrap(sequence, width=line_length))
    return "\n".join(lines)

# ==========================================
# 4. MAIN EXECUTION BLOCK
# ==========================================
def main():
    print("-" * 60)
    print("🧬 Fetch ORF Engine (with Smart Alias Resolution)")
    print("-" * 60)
    
    # --- INTERACTIVE TERMINAL PROMPT ---
    print("Enter your list of genes separated by commas.")
    print("Example: EGFR, ErbB3, HER2, Ace, ABCA1, TNFR\n")
    
    user_input = input("> Gene List: ")
    
    # Clean up the input
    target_genes = [gene.strip() for gene in user_input.split(',') if gene.strip()]
    
    if not target_genes:
        print("❌ No genes were entered. Exiting program.")
        return
        
    # --- CONFIGURATION ---
    target_species = "human"
    user_email = "crypticepitopepipeline@gmail.com" # Required by NCBI
    
    # --- PATH SETUP ---
    desktop_path = os.path.expanduser("~/Desktop")
    # CORRECTED: lowercase 'p' in protein_project
    project_path = os.path.join(desktop_path, "protein_project")
    output_folder = os.path.join(project_path, "gene_summaries") 
    
    os.makedirs(output_folder, exist_ok=True)
    
    # --- SCRIPT EXECUTION ---
    print(f"\nStarting ORF retrieval for {len(target_genes)} genes.")
    print(f"Results will be saved to: '{output_folder}/'\n")
    
    for i, gene_name in enumerate(target_genes, 1):
        print(f"[{i}/{len(target_genes)}] Processing: {gene_name}")
        
        # 1. Alias Resolution Step
        official_name = get_official_gene_name(gene_name)
        if gene_name.upper() != official_name.upper():
            print(f"    🔄 Alias Detected! Standardizing '{gene_name}' -> '{official_name}'")
        else:
            print(f"    🧬 Official Name Confirmed: {official_name}")
        
        # 2. Fetch ORF using the OFFICIAL name
        orf_sequence, message = get_gene_orf_details(official_name, user_email, target_species)
        
        # 3. Save the result
        if orf_sequence:
            # Use the official name for the file and header for consistency
            file_path = os.path.join(output_folder, f"{official_name}.fasta")
            fasta_header = f"{official_name} [{target_species}]"
            file_content = format_standard_fasta(fasta_header, orf_sequence)
            
            with open(file_path, 'w', encoding="utf-8") as output_file:
                output_file.write(file_content)
                
            print(f"    ✅ Successfully saved to: {official_name}.fasta")
        else:
            print(f"    ❌ -> {message}")
            
        # Be polite to the servers
        time.sleep(1.0)
        print()
        
    print("🎉 All processing complete. Check your 'gene_summaries' folder!")

if __name__ == '__main__':
    main()