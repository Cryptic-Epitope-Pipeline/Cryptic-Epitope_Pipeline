import os
from Bio import SeqIO

# Standard DNA to Amino Acid translation table (one-letter code)
CODON_TABLE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', # Using _ for STOP codons
    'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
}

def analyze_and_format_sequence(dna_sequence, rare_codons, cysteine_codons):
    """
    Analyzes a DNA sequence and returns a complete HTML block with aligned DNA, 
    amino acid translation, numbering ruler, N-Glycosylation motifs, and stats.
    """
    final_html = ""
    aa_count = 0
    rare_count = 0
    cysteine_count = 0
    line_length_codons = 50  # Display 50 codons per line

    # 1. Pre-translate the sequence to find N-glycosylation motifs easily
    aa_sequence = []
    for k in range(0, len(dna_sequence), 3):
        codon = dna_sequence[k:k+3]
        if len(codon) == 3:
            aa_sequence.append(CODON_TABLE.get(codon, '?'))
            
    # 2. Find all N-glycosylation sites (N - x - S/T, where x is not P)
    nglyc_site_count = 0
    nglyc_indices = set()
    
    for k in range(len(aa_sequence) - 2):
        aa1 = aa_sequence[k]
        aa2 = aa_sequence[k+1]
        aa3 = aa_sequence[k+2]
        
        if aa1 == 'N' and aa2 != 'P' and aa3 in ['S', 'T']:
            nglyc_site_count += 1
            # Add all three indices to the set so the whole motif turns blue
            nglyc_indices.update([k, k+1, k+2])

    # 3. Process the sequence for HTML rendering
    for i in range(0, len(dna_sequence), line_length_codons * 3):
        dna_chunk = dna_sequence[i:i + line_length_codons * 3]
        
        dna_line_html = ""
        aa_line_html = ""
        ruler_line_html = ""
        
        # Process each codon within the current chunk
        for j in range(0, len(dna_chunk), 3):
            codon = dna_chunk[j:j+3]
            if len(codon) < 3:
                dna_line_html += codon
                continue
            
            absolute_codon_idx = (i + j) // 3
            aa_count += 1
            amino_acid = CODON_TABLE.get(codon, '?')

            # Count rare and cysteine independently of styling
            if codon in rare_codons:
                rare_count += 1
            if codon in cysteine_codons:
                cysteine_count += 1

            # Determine styling (Priority: N-Glyc > Rare > Cysteine)
            style = ""
            if absolute_codon_idx in nglyc_indices:
                style = 'style="color:#0055ff; font-weight:900;"' 
            elif codon in rare_codons:
                style = 'style="color:#cc0000; font-weight:900;"'
            elif codon in cysteine_codons:
                style = 'style="color:#008800; font-weight:900;"'
            
            # Alignment Logic
            dna_line_html += f'<span {style}>{codon}</span> '
            aa_line_html += f' <span {style}>{amino_acid}</span>  '
            
            if aa_count % 10 == 0:
                ruler_line_html += str(aa_count).center(4)
            else:
                ruler_line_html += "    "
                
        # Combine the three lines for this chunk into the final HTML
        final_html += dna_line_html + "\n"
        final_html += aa_line_html + "\n"
        final_html += ruler_line_html + "\n\n"

    # Calculate percentages
    rare_percentage = (rare_count / aa_count * 100) if aa_count > 0 else 0.0
    nglyc_percentage = (nglyc_site_count / aa_count * 100) if aa_count > 0 else 0.0

    # Wrap the entire output
    sequence_block = f'<pre style="font-family: \'Courier New\', Courier, monospace; font-weight: bold; font-size: 14px; line-height: 1.2; background-color: #ffffff; color: #222222; padding: 20px; border: 1px solid #ddd; border-radius: 5px;">{final_html}</pre>'
    
    # Create the summary statistics HTML block
    summary_block = f"""
    <div style="font-family: Arial, sans-serif; margin-top: 20px; padding: 15px; border: 1px solid #ccc; background-color: #f9f9f9; width: max-content; border-radius: 5px;">
        <h3 style="margin-top: 0;">Sequence Summary</h3>
        <ul style="margin-bottom: 0;">
            <li><strong>Total Codons:</strong> {aa_count}</li>
            <li><strong style="color:#008800;">Cysteine Residues/Codons (Green):</strong> {cysteine_count}</li>
            <li><strong style="color:#cc0000;">Rare Codons (Red):</strong> {rare_count}</li>
            <li><strong>Percentage of Rare Codons:</strong> {rare_percentage:.2f}%</li>
            <li style="margin-top: 10px;"><strong style="color:#0055ff;">N-Glycosylation Sites (NxS/T) (Blue):</strong> {nglyc_site_count}</li>
            <li><strong>Percentage of N-Glycosylation Sites:</strong> {nglyc_percentage:.2f}%</li>
        </ul>
    </div>
    """
    
    return sequence_block + summary_block


def find_folder_fast_and_insensitive(target_folder_name):
    """
    Searches your computer (starting from your User Home folder) for a directory, 
    ignoring exact capitalization. Skips deep system folders to be lightning fast.
    """
    home_dir = os.path.expanduser("~")
    target_lower = target_folder_name.lower()
    
    for root, dirs, files in os.walk(home_dir):
        # Prune the search tree: skip hidden folders and massive system folders
        dirs[:] = [d for d in dirs if not d.startswith('.') and d not in ['Library', 'Applications', 'Public', 'Pictures', 'Music', 'Movies']]
        
        for directory in dirs:
            if directory.lower() == target_lower:
                # We found a match! Return the exact path to it.
                return os.path.join(root, directory)
                
    return None


# --- Main part of the script ---
if __name__ == '__main__':
    # --- PARAMETERS TO CHANGE ---
    input_folder_name = "My_Gene_Sequences"
    output_folder_name = "Final_Aligned_Analysis"
    
    RARE_CODONS_TO_FIND = {
        "ATA", "GTA", "CAT", "TCG", "CCG", "ACG",
        "CTA", "CTG", "GCG", "CAA", "TCA", "CGT",              
        "TTA", "CGA", "AGT", "AGA"                             
    }
    
    CYSTEINE_CODONS = {"TGT", "TGC"}

    # --- SCRIPT EXECUTION ---
    print("🔍 Searching for your input folder. This will just take a second...")
    
    # Intelligently find the folder regardless of capitalization or location
    input_folder_path = find_folder_fast_and_insensitive(input_folder_name)

    if not input_folder_path:
        print(f"❌ Error: Could not find any folder named '{input_folder_name}' (case-insensitive) in your user directory.")
        print("Please ensure the folder exists inside your Protein_Project (or anywhere else in your user folder).")
        exit()

    print(f"✅ Found input folder at: {input_folder_path}")

    # Set the output folder to be in the exact same parent directory as the input folder
    parent_directory = os.path.dirname(input_folder_path)
    output_folder_path = os.path.join(parent_directory, output_folder_name)

    if not os.path.exists(output_folder_path):
        os.makedirs(output_folder_path)

    print(f"📁 Saving HTML results to: {output_folder_path}\n")

    fasta_files = [f for f in os.listdir(input_folder_path) if f.endswith('.fasta') or f.endswith('.fa')]

    if not fasta_files:
        print(f"⚠️ No .fasta files found inside '{input_folder_path}'.")
        exit()

    for filename in fasta_files:
        input_filepath = os.path.join(input_folder_path, filename)
        print(f"Processing: {filename}...")
        
        for record in SeqIO.parse(input_filepath, "fasta"):
            dna_sequence = str(record.seq).upper()
            html_output = analyze_and_format_sequence(dna_sequence, RARE_CODONS_TO_FIND, CYSTEINE_CODONS)
            
            html_filename = os.path.splitext(filename)[0] + ".html"
            output_filepath = os.path.join(output_folder_path, html_filename)
            
            with open(output_filepath, 'w') as f:
                f.write(f'<h1 style="font-family: Arial;">Analysis for {record.id}</h1>')
                f.write(html_output)
            
            break # Breaks after processing the first sequence per fasta file

    print("\n✅ Analysis complete. Check the output folder!")
