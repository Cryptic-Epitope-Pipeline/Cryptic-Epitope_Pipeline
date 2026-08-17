import os
import time
import pandas as pd
from Bio import Entrez
from Bio import SeqIO

def get_gene_orf(gene_name, email, species="human"):
    Entrez.email = email
    
    # NEW: Strictly filter for mRNA and RefSeq curated databases to avoid pulling whole chromosomes
    search_term = f'({gene_name}[Gene Name]) AND {species}[Organism] AND biomol_mrna[PROP] AND srcdb_refseq[PROP]'
    
    try:
        handle = Entrez.esearch(db="nucleotide", term=search_term, retmax="1")
        record = Entrez.read(handle)
        handle.close()
        
        # Fallback: If RefSeq mRNA isn't found, try general mRNA
        if not record["IdList"]:
            fallback_search = f'({gene_name}[Gene Name]) AND {species}[Organism] AND biomol_mrna[PROP]'
            handle = Entrez.esearch(db="nucleotide", term=fallback_search, retmax="1")
            record = Entrez.read(handle)
            handle.close()
            
            if not record["IdList"]:
                return f"Error: No mRNA record found for '{gene_name}'."
        
        gene_id = record["IdList"][0]
        handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype="gb", retmode="text")
        genbank_record = SeqIO.read(handle, "genbank")
        handle.close()
        
        for feature in genbank_record.features:
            if feature.type == "CDS":
                orf_sequence = feature.location.extract(genbank_record.seq)
                return str(orf_sequence)
                
        return f"Error: ORF (CDS) not found in mRNA record {gene_id}."
        
    except Exception as e:
        return f"Error: An exception occurred. Details: {e}"

if __name__ == '__main__':
    print("-" * 50)
    print("🧬 Bulk GenBank ORF Fetcher (Smart Resume Edition)")
    print("-" * 50)
    
    csv_file = "surfaceome_genes_pipeline_input.csv"
    
    if not os.path.exists(csv_file):
        print(f"❌ Error: Could not find '{csv_file}'.")
        exit()
        
    try:
        df = pd.read_csv(csv_file)
        target_genes = df['UniProt gene'].dropna().tolist()
    except Exception as e:
        print(f"❌ Error reading CSV: {e}")
        exit()
    
    target_species = "human"
    user_email = "email213@gmail.com"
    
    desktop_path = os.path.expanduser("~/Desktop")
    project_path = os.path.join(desktop_path, "Protein_Project")
    output_folder = os.path.join(project_path, "all_surfaceome_genes")
    
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
    
    print(f"\nScanning {len(target_genes)} genes...")
    
    for i, gene_name in enumerate(target_genes):
        file_path = os.path.join(output_folder, f"{gene_name}.fasta")
        
        # NEW: Skip if the file already exists!
        if os.path.exists(file_path):
            print(f"[{i + 1}/{len(target_genes)}] ⏭️ Skipped: {gene_name} (Already exists)")
            continue
            
        print(f"[{i + 1}/{len(target_genes)}] Processing: {gene_name}...")
        orf_sequence = get_gene_orf(gene_name, user_email, target_species)
        
        if not str(orf_sequence).startswith("Error:"):
            with open(file_path, 'w') as output_file:
                fasta_header = f">{gene_name} [{target_species}]"
                output_file.write(fasta_header + "\n")
                output_file.write(orf_sequence + "\n")
            print(f"  [✓] Successfully saved to: {gene_name}.fasta")
        else:
            print(f"  [x] -> {orf_sequence}")
            
        time.sleep(0.5)
        
    print("\n✅ All processing complete.")
