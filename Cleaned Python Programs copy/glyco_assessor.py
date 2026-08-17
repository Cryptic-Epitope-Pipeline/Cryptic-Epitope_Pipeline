import re
import sys
from Bio import SeqIO
from io import StringIO

# ANSI color codes for Terminal output
RED = '\033[91m'
RESET = '\033[0m'

def find_nglyco_sites(sequence):
    """Finds N-glycosylation motifs: N-X-S/T where X is not Proline."""
    # The regex looks for 'N', followed by any character except 'P', followed by 'S' or 'T'
    pattern = re.compile(r'(?=(N[^P][ST]))')
    # Return the starting index of each motif found
    return [m.start() for m in pattern.finditer(sequence)]

def assess_misfolding_impact(sequence, sites, local_radius=5):
    """Highlights the local region around the missing glycan in RED."""
    affected_indices = set()
    
    # Calculate the localized "misfolding zone" around the motif
    for site in sites:
        # Highlight the 3-amino acid motif PLUS the surrounding local_radius
        start_impact = max(0, site - local_radius)
        end_impact = min(len(sequence), site + 3 + local_radius)
        for i in range(start_impact, end_impact):
            affected_indices.add(i)

    print(f"\nAnalyzing Protein Sequence ({len(sequence)} amino acids)...")
    print(f"Detected {len(sites)} N-glycosylation motif(s) at positions: {[s + 1 for s in sites]}\n")
    print("Misfolding Assessment Output:")
    print("-----------------------------")
    print("Standard structure = Default text")
    print(f"Potentially misfolded local regions = {RED}RED text{RESET}\n")

    # Format the sequence to print 60 amino acids per line with numbering
    formatted_output = ""
    for i, char in enumerate(sequence):
        # Add line numbering at the start of a new line
        if i % 60 == 0:
            if i != 0:
                formatted_output += "\n"
            formatted_output += f"{i + 1:<5} "
        
        # Color the amino acid RED if it's in the destabilized impact zone
        if i in affected_indices:
            formatted_output += f"{RED}{char}{RESET}"
        else:
            formatted_output += char

    print(formatted_output)
    print("\n")

def main():
    print("=== N-Glycosylation Local Misfolding Assessor ===")
    
    # Prompt user for a raw FASTA sequence directly in the terminal
    print("Please paste your raw amino acid sequence (e.g., from UniProt).")
    print("Press Enter, then press Ctrl+D when finished:")
    
    raw_input = sys.stdin.read().replace('\n', '').replace('\r', '').replace(' ', '').upper()
    
    # Basic validation
    if not raw_input:
        print("Error: No sequence provided.")
        sys.exit(1)
        
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    if not all(char in valid_aa for char in raw_input):
        print("Error: Sequence contains invalid characters. Please use standard amino acid letters.")
        sys.exit(1)

    sites = find_nglyco_sites(raw_input)
    
    if not sites:
        print("\nResult: No valid N-glycosylation motifs (N-X-S/T) found in this sequence.")
        print("Assessment: Protein folding is likely unaffected by N-glycan absence.")
    else:
        # Assume a local misfolding radius of 5 amino acids upstream and downstream of the motif
        assess_misfolding_impact(raw_input, sites, local_radius=5)

if __name__ == "__main__":
    main()
