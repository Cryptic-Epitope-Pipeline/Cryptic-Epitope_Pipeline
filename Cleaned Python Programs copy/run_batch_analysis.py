import os
import glob
import prody
import frustratometer
from frustratometer.frustration import frustration

# Disable prody verbose outputs to keep terminal clean
prody.confProDy(verbosity='none')

# Create the output directory if it doesn't exist
OUTPUT_DIR = "cryptic_hotspot_targets"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ==========================================
# 1. HELPER: EXTRACT GENE/PROTEIN NAME
# ==========================================
def get_protein_name(pdb_filepath):
    try:
        with open(pdb_filepath, 'r') as f:
            for line in f:
                if line.startswith("COMPND") and "MOLECULE:" in line:
                    raw_name = line.split("MOLECULE:")[1].split(";")[0].strip()
                    clean_name = "".join(c for c in raw_name if c.isalnum() or c in " -_")
                    clean_name = clean_name.replace(" ", "_")
                    return clean_name
    except Exception as e:
        pass
    return "Unknown_Gene"

# ==========================================
# 2. HELPER: FIND FIRST VALID CHAIN
# ==========================================
def get_valid_chain(pdb_filepath, preferred_chain="A"):
    try:
        atoms = prody.parsePDB(pdb_filepath)
        if atoms is None:
            return None
        chains = list(set(atoms.getChids()))
        chains = [c.strip() for c in chains if c.strip()]
        
        if not chains:
            return None
        if preferred_chain in chains:
            return preferred_chain
        return chains[0]
    except Exception:
        return None

# ==========================================
# 3. MAIN BATCH PROCESSING FUNCTION
# ==========================================
def run_batch_analysis(folder_path="pdb_structures", preferred_chain="A", distance_cutoff=6.5):
    pdb_files = glob.glob(os.path.join(folder_path, "*.pdb")) + glob.glob(os.path.join(folder_path, "*.PDB"))
    pdb_files = list(set(pdb_files)) # Remove duplicates
    
    if len(pdb_files) == 0:
        print(f"❌ No PDB files found inside the '{folder_path}' folder.")
        return

    print(f"🔍 Found {len(pdb_files)} PDB files inside '{folder_path}'.")
    print(f"📁 All outputs will be saved directly into: '{OUTPUT_DIR}'")
    print("=" * 70)

    success_count = 0
    fail_count = 0

    for idx, pdb_file in enumerate(pdb_files, 1):
        pdb_id = os.path.basename(pdb_file).split('.')[0]
        gene_name = get_protein_name(pdb_file)
        output_prefix = f"{gene_name}_{pdb_id}"
        
        print(f"[{idx}/{len(pdb_files)}] Processing: {pdb_id} ({gene_name})")
        
        chain_to_use = get_valid_chain(pdb_file, preferred_chain)
        if not chain_to_use:
            print(f"   ❌ Skip: Could not find any valid protein chains.")
            fail_count += 1
            print("-" * 70)
            continue
            
        if chain_to_use != preferred_chain:
            print(f"   ℹ️ Chain '{preferred_chain}' not found. Using Chain '{chain_to_use}' instead.")

        try:
            # ----------------------------------------------------
            # 🌟 NEW: Automatic Repair Fallback for Incomplete PDBs
            # ----------------------------------------------------
            try:
                # First attempt: No repair (fastest)
                structure = frustratometer.Structure(pdb_file, chain=chain_to_use, repair_pdb=False)
                model = frustratometer.AWSEM(structure)
            except Exception as e:
                if "incomplete" in str(e).lower():
                    print("   ⚠️ Incomplete PDB detected. Attempting to repair...")
                    # Second attempt: Try with repair tools enabled
                    structure = frustratometer.Structure(pdb_file, chain=chain_to_use, repair_pdb=True)
                    model = frustratometer.AWSEM(structure)
                else:
                    raise e # If it's a different error, raise it normally
            # ----------------------------------------------------
            
            # Retrieve Sequence and Mask
            seq = model.sequence
            dist_matrix = model.distance_matrix
            mask = frustration.compute_mask(dist_matrix, maximum_contact_distance=distance_cutoff)
            
            # Calculate Frustration
            single_frust = model.frustration(kind='singleresidue')
            pair_frust = model.frustration(kind='mutational')
            
            # Save files inside the cryptic_hotspot_targets directory
            tcl_output = os.path.join(OUTPUT_DIR, f"{output_prefix}_visualize.tcl")
            txt_output = os.path.join(OUTPUT_DIR, f"{output_prefix}_residue_data.txt")
            
            # Save Visual Script (.tcl)
            frustration.write_tcl_script(
                pdb_file=pdb_file,
                chain=chain_to_use,
                mask=mask,
                distance_matrix=dist_matrix,
                distance_cutoff=distance_cutoff,
                single_frustration=single_frust,
                pair_frustration=pair_frust,
                tcl_script=tcl_output
            )
            
            # Save Text Data (.txt)
            frustration.write_frustration_txt(
                seq=seq,
                single_frustration=single_frust,
                pair_frustration=pair_frust,
                distance_matrix=dist_matrix,
                mask=mask,
                distance_cutoff=distance_cutoff,
                output_file=txt_output
            )
            
            print(f"   ✅ Saved outputs inside '{OUTPUT_DIR}/'")
            success_count += 1
            
        except Exception as e:
            print(f"   ❌ Error during calculation: {e}")
            fail_count += 1
            
        print("-" * 70)

    print(f"\n🎉 Batch processing finished!")
    print(f"📊 Summary: {success_count} succeeded, {fail_count} failed/skipped.")

if __name__ == "__main__":
    run_batch_analysis(folder_path="pdb_structures", preferred_chain="A")
