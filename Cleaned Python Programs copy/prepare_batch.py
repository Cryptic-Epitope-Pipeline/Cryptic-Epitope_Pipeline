import os
import glob

# --- Configuration ---
INPUT_DIR = "Fasta_Inputs"
OUTPUT_FILE = "colabfold_batch_input.fasta"

def generate_batch_fasta():
    # Find all .fasta and .fa files in the inputs directory
    fasta_files = glob.glob(os.path.join(INPUT_DIR, "*.fasta")) + glob.glob(os.path.join(INPUT_DIR, "*.fa"))
    
    if not fasta_files:
        print(f"❌ Error: No .fasta or .fa files found in '~/Desktop/protein_project/{INPUT_DIR}/'.")
        print("Please place your individual sequence files in that folder first.")
        return

    print(f"Found {len(fasta_files)} individual FASTA files. Merging into a single batch file...")
    
    with open(OUTPUT_FILE, "w") as outfile:
        for fpath in fasta_files:
            filename = os.path.basename(fpath)
            # Use the filename (minus the extension) as the sequence header
            header_name = os.path.splitext(filename)[0].replace(" ", "_")
            
            sequence_lines = []
            with open(fpath, "r") as infile:
                for line in infile:
                    # Skip any existing headers in the files; we will generate a clean one
                    if line.startswith(">"):
                        continue
                    if line.strip():
                        sequence_lines.append(line.strip().upper()) # Keep sequences capitalized
            
            # Write in multi-FASTA format (Header followed by the sequence)
            outfile.write(f">{header_name}\n")
            outfile.write("".join(sequence_lines) + "\n\n")
            
    print(f"🎉 Success! Generated '{OUTPUT_FILE}' containing {len(fasta_files)} sequences.")
    print("👉 You can now upload this single file directly to ColabFold to run them all.")

if __name__ == "__main__":
    generate_batch_fasta()
