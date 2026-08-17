import os
import re
import sys
from Bio import SeqIO
from Bio.Seq import Seq

# ANSI color codes for Terminal output
RED = '\033[91m'
RESET = '\033[0m'
CYAN = '\033[96m'

def find_nglyco_sites(sequence):
    """Finds N-glycosylation motifs: N-X-S/T where X is not Proline."""
    pattern = re.compile(r'(?=(N[^P][ST]))')
    return [m.start() for m in pattern.finditer(sequence)]

def is_likely_dna(sequence):
    """Checks if the sequence is primarily DNA nucleotides."""
    sample = sequence[:500].upper()
    if not sample:
        return False
    # Count how many characters are standard nucleotides
    dna_count = sum(1 for char in sample if char in "ACGTN")
    # If more than 85% of the sequence is A, C, G, T, or N, treat it as DNA
    return (dna_count / len(sample)) > 0.85

def find_largest_orf(dna_sequence):
    """Finds the largest Open Reading Frame (ORF) in all 6 reading frames."""
    seq = Seq(dna_sequence)
    longest_protein = ""
    
    # Check 3 forward frames (+1) and 3 reverse complement frames (-1)
    for strand, nuc in [(+1, seq), (-1, seq.reverse_complement())]:
        for frame in range(3):
            # Ensure the sequence length is a multiple of 3 to prevent translation warnings
            length = len(nuc) - frame
            valid_len = length - (length % 3)
            
            # Translate the frame
            translated = str(nuc[frame:frame+valid_len].translate())
            
            # Split the translation by stop codons ('*')
            peptides = translated.split('*')
            
            for pep in peptides:
                # A valid ORF starts with a Methionine ('M')
                if 'M' in pep:
                    orf = pep[pep.find('M'):]
                    if len(orf) > len(longest_protein):
                        longest_protein = orf
                        
    return longest_protein

def assess_misfolding_impact(filename, record_id, sequence, sites, is_translated=False, local_radius=5):
    """Highlights the local region around the missing glycan in RED."""
    affected_indices = set()
    
    for site in sites:
        start_impact = max(0, site - local_radius)
        end_impact = min(len(sequence), site + 3 + local_radius)
        for i in range(start_impact, end_impact):
            affected_indices.add(i)

    print(f"\n=========================================")
    print(f"📁 FILE: {filename}")
    print(f"🧬 SEQUENCE ID: {record_id}")
    if is_translated:
        print(f"🔄 STATUS: {CYAN}DNA Detected - Translated from Largest ORF{RESET}")
    print(f"📏 LENGTH: {len(sequence)} amino acids")
    print(f"📍 DETECTED MOTIFS AT POSITIONS: {[s + 1 for s in sites]}")
    print("-----------------------------------------")
    print("Misfolding Assessment Output (Protein Sequence):")
    print("------------------------------------------------")
    print("Standard structure = Default text")
    print(f"Potentially misfolded local regions = {RED}RED text{RESET}\n")

    formatted_output = ""
    for i, char in enumerate(sequence):
        if i % 60 == 0:
            if i != 0:
                formatted_output += "\n"
            formatted_output += f"{i + 1:<5} "
        
        if i in affected_indices:
            formatted_output += f"{RED}{char}{RESET}"
        else:
            formatted_output += char

    print(formatted_output)
    print("\n=========================================\n")

def main():
    print("=== N-Glycosylation Local Misfolding Folder Assessor ===\n")
    desktop_folder = os.path.expanduser("~/Desktop/My_gene_sequences")
    
    if not os.path.exists(desktop_folder):
        print(f"❌ Error: The folder 'My_gene_sequences' was not found on your Desktop.")
        sys.exit(1)

    extensions = ('.fasta', '.fa')
    fasta_files = [f for f in os.listdir(desktop_folder) if f.lower().endswith(extensions)]

    if not fasta_files:
        print(f"❌ No sequence files found in {desktop_folder}.")
        sys.exit(1)

    print(f"✅ Found {len(fasta_files)} sequence file(s). Starting analysis...\n")

    for file_name in fasta_files:
        file_path = os.path.join(desktop_folder, file_name)
        try:
            for record in SeqIO.parse(file_path, "fasta"):
                raw_sequence = str(record.seq).upper()
                
                # Default assumptions
                protein_sequence = raw_sequence
                is_translated = False
                
                # Check if it's DNA, and translate if necessary
                if is_likely_dna(raw_sequence):
                    protein_sequence = find_largest_orf(raw_sequence)
                    is_translated = True
                    
                    if not protein_sequence:
                        print(f"\n📁 FILE: {file_name} | ID: {record.id}")
                        print("❌ Error: Could not find a valid Open Reading Frame (Start codon 'M') in this DNA.")
                        print("-----------------------------------------")
                        continue

                sites = find_nglyco_sites(protein_sequence)
                
                if not sites:
                    print(f"\n📁 FILE: {file_name} | ID: {record.id}")
                    if is_translated:
                        print(f"🔄 STATUS: {CYAN}DNA Detected - Translated from Largest ORF{RESET}")
                    print("Result: No valid N-glycosylation motifs (N-X-S/T) found in the protein.")
                    print("-----------------------------------------")
                else:
                    assess_misfolding_impact(file_name, record.id, protein_sequence, sites, is_translated)
                    
        except Exception as e:
            print(f"❌ Error reading file {file_name}: {e}")

if __name__ == "__main__":
    main()
