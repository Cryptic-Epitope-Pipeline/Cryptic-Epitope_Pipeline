import os
import urllib.request
import frustratometer
from frustratometer.frustration import frustration

# ==========================================
# 1. DEFINE YOUR INPUTS
# ==========================================
pdb_file = "6okd.pdb"  # File name to look for
chain_name = "A"       # Chain to analyze
distance_cutoff = 6.5  # Standard Angstrom cutoff for contacts

# ==========================================
# 2. AUTO-DOWNLOAD PDB IF MISSING
# ==========================================
if not os.path.exists(pdb_file):
    print(f"🔍 {pdb_file} not found in directory. Downloading from RCSB PDB database...")
    pdb_id = pdb_file.split(".")[0]
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    try:
        urllib.request.urlretrieve(url, pdb_file)
        print(f"✅ Successfully downloaded and saved: {pdb_file}")
    except Exception as e:
        print(f"❌ Failed to download from PDB database: {e}")
        print("Please place the '6okd.pdb' file in your folder manually.")

print(f"Loading PDB: {pdb_file} (Chain {chain_name})")

# ==========================================
# 3. INITIALIZE THE MODEL (Repair Bypassed)
# ==========================================
# Added repair_pdb=False to avoid OpenMM / PDBFixer dependency!
structure = frustratometer.Structure(pdb_file, chain=chain_name, repair_pdb=False)

# Pass the parsed structure object into the AWSEM model
model = frustratometer.AWSEM(structure)

print("Calculating frustration energies (this may take a minute)...")

# Retrieve sequence and distance matrix from the loaded model
seq = model.sequence
dist_matrix = model.distance_matrix

# Calculate the interaction mask
mask = frustration.compute_mask(dist_matrix, maximum_contact_distance=distance_cutoff)

# ==========================================
# 4. RUN CALCULATIONS
# ==========================================
# Compute Single Residue and Pair (Mutational) Frustration
single_frust = model.frustration(kind='singleresidue')
pair_frust = model.frustration(kind='mutational')

# ==========================================
# 5. OUTPUT 1: THE VMD GRAPHICS SCRIPT
# ==========================================
tcl_output = f"{pdb_file.split('.')[0]}_visualize.tcl"

frustration.write_tcl_script(
    pdb_file=pdb_file,
    chain=chain_name,
    mask=mask,
    distance_matrix=dist_matrix,
    distance_cutoff=distance_cutoff,
    single_frustration=single_frust,
    pair_frustration=pair_frust,
    tcl_script=tcl_output
)
print(f"✅ Saved VMD visual graphics script to: {tcl_output}")

# ==========================================
# 6. OUTPUT 2: THE NUMERICAL TEXT DATA
# ==========================================
txt_output = f"{pdb_file.split('.')[0]}_residue_data.txt"

frustration.write_frustration_txt(
    seq=seq,
    single_frustration=single_frust,
    pair_frustration=pair_frust,
    distance_matrix=dist_matrix,
    mask=mask,
    distance_cutoff=distance_cutoff,
    output_file=txt_output
)
print(f"✅ Saved numerical text data to: {txt_output}")
print("Analysis Complete!")
