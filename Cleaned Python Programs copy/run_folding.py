import os
import glob
import subprocess
import shutil
import re

# ==========================================
# ⚙️ CONFIGURATION ZONE
# ==========================================
# FOLDERS
INPUT_DIR = "tag_swaps_for_AF2"
PROJECT_DIR = "protein_project"
OUTPUT_DIR = os.path.join(PROJECT_DIR, "AF2_tag_swap_folds")

# TEMPORARY FOLDERS (Script will manage these)
TEMP_AF2_OUT = "temp_af2_outputs" 
TEMP_PROTEIN_FASTA = "temp_protein_fastas"

# PROGRAM PATH
COLABFOLD_CMD = "/Users/crypticepitopespipeline/protein_project/localcolabfold/.pixi/envs/default/bin/colabfold_batch"
# ==========================================

def translate_dna(dna_seq):
    """Translates a DNA sequence to a Protein sequence."""
    codon_table = {
        'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
        'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
        'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
        'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
        'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V', 'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
        'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E', 'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
        'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
        'TAC':'Y', 'TAT':'Y', 'TAA':'*', 'TAG':'*', 'TGC':'C', 'TGT':'C', 'TGA':'*', 'TGG':'W',
    }
    
    clean_dna = "".join([c for c in dna_seq.upper() if c in "ACGT"])
    protein = ""
    for i in range(0, len(clean_dna) - 2, 3):
        codon = clean_dna[i:i+3]
        amino_acid = codon_table.get(codon, 'X')
        if amino_acid == '*':
            break
        protein += amino_acid
    return protein

def run_af2_pipeline():
    # Create output directories if they don't exist
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(TEMP_AF2_OUT, exist_ok=True)
    os.makedirs(TEMP_PROTEIN_FASTA, exist_ok=True)

    # --- FIREWALL BYPASS (PERMANENT FIX) ---
    # Create a new environment for the subprocess that includes the path to security certificates.
    custom_env = os.environ.copy()
    cert_path = os.path.expanduser("~/.mac-ca-roots")
    # First, we need to generate this certificate file if it doesn't exist
    if not os.path.exists(cert_path):
        print("🛠️ First-time setup: Generating NCI certificate file...")
        cmd_cert = '(security find-certificate -a -p /System/Library/Keychains/SystemRootCertificates.keychain && security find-certificate -a -p /Library/Keychains/System.keychain) > ' + cert_path
        subprocess.run(cmd_cert, shell=True)
        print(f"✅ Created certificate file at: {cert_path}")
    
    # Now, point the subprocess environment to these certificates
    custom_env["REQUESTS_CA_BUNDLE"] = cert_path
    custom_env["SSL_CERT_FILE"] = cert_path
    # --- END OF BYPASS CODE ---

    # Find DNA Input Files
    dna_files = glob.glob(os.path.join(INPUT_DIR, "*.fasta")) + glob.glob(os.path.join(INPUT_DIR, "*.fa"))
    
    if not dna_files:
        print(f"❌ No FASTA files found in '{INPUT_DIR}'. Please check your input folder.")
        return

    print(f"Found {len(dna_files)} DNA FASTA file(s). Starting translation & prediction pipeline...\n")

    for filepath in dna_files:
        filename = os.path.basename(filepath)
        fasta_name = os.path.splitext(filename)[0]
        print(f"▶ Processing {fasta_name}...")
        
        try:
            with open(filepath, 'r') as f:
                lines = f.readlines()
            if not lines: continue
        except Exception as e:
            print(f"  ⚠️ Could not read file {filename}. Skipping. Reason: {e}")
            continue
            
        header = lines[0].strip() if lines[0].startswith(">") else f">{fasta_name}"
        raw_sequence = "".join([line.strip() for line in lines if not line.startswith(">")])
        
        trim_match = re.search(r"\[trim=(\d+)\]", header)
        trim_length = int(trim_match.group(1)) if trim_match else 0
        
        full_protein = translate_dna(raw_sequence)
        
        if trim_length > 0:
            mature_protein = full_protein[trim_length:]
            print(f"  ✓ Translated & trimmed {trim_length} amino acids.")
        else:
            mature_protein = full_protein
            print(f"  ✓ Translated to Protein ({len(mature_protein)} aa).")

        protein_fasta_path = os.path.join(TEMP_PROTEIN_FASTA, filename)
        with open(protein_fasta_path, 'w') as f:
            clean_header = re.sub(r"\s*\[trim=\d+\]", "", header)
            f.write(f"{clean_header}_Mature_Translated\n")
            f.write(f"{mature_protein}\n")
            
        colabfold_cmd_list = [COLABFOLD_CMD, protein_fasta_path, TEMP_AF2_OUT]
        
        try:
            print(f"  ⏳ Running AlphaFold2...")
            # Run the command with the custom environment containing the certificate path
            subprocess.run(colabfold_cmd_list, check=True, env=custom_env, capture_output=True, text=True)
            
            # --- Extract Top 2 Folds ---
            rank1_files = glob.glob(os.path.join(TEMP_AF2_OUT, f"{fasta_name}*rank_1_*.pdb")) + glob.glob(os.path.join(TEMP_AF2_OUT, f"{fasta_name}*rank_001_*.pdb"))
            rank2_files = glob.glob(os.path.join(TEMP_AF2_OUT, f"{fasta_name}*rank_2_*.pdb")) + glob.glob(os.path.join(TEMP_AF2_OUT, f"{fasta_name}*rank_002_*.pdb"))
            
            if rank1_files:
                dest_rank1 = os.path.join(OUTPUT_DIR, f"{fasta_name}_rank1.pdb")
                shutil.copy(rank1_files[0], dest_rank1)
                print(f"  ✓ Saved Top Fold: {os.path.basename(dest_rank1)}")
            
            if rank2_files:
                dest_rank2 = os.path.join(OUTPUT_DIR, f"{fasta_name}_rank2.pdb")
                shutil.copy(rank2_files[0], dest_rank2)
                print(f"  ✓ Saved Second Fold: {os.path.basename(dest_rank2)}")

            print("-" * 40)
                
        except subprocess.CalledProcessError as e:
            print(f"  ❌ Error running ColabFold for {fasta_name}.")
            # The full error from ColabFold will be printed below
            print("\n--- COLABFOLD ERROR LOG ---")
            print(e.stderr)
            print("---------------------------\n")
        except FileNotFoundError:
            print(f"❌ Could not find '{COLABFOLD_CMD}'.")
            break

    # Optional: Clean up temporary folders
    # shutil.rmtree(TEMP_AF2_OUT)
    # shutil.rmtree(TEMP_PROTEIN_FASTA)
    print("\n✅ All folding tasks completed!")

if __name__ == "__main__":
    run_af2_pipeline()