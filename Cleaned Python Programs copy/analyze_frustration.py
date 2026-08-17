import os
import glob
import subprocess
import shutil

def clean_old_files(pdb_id, output_folder, current_dir):
    """Deletes old results and leftover R/LAMMPS temporary files."""
    
    # 1. Clean the output folder
    if os.path.exists(output_folder):
        old_results = glob.glob(os.path.join(output_folder, f"*{pdb_id}*"))
        for file in old_results:
            try:
                if os.path.isdir(file):
                    shutil.rmtree(file)
                else:
                    os.remove(file)
            except Exception:
                pass
                
    # 2. Clean the current working directory of LAMMPS junk
    junk_files = glob.glob(os.path.join(current_dir, f"*{pdb_id}*.in"))
    junk_files.extend(glob.glob(os.path.join(current_dir, "*.dat")))
    junk_files.extend(glob.glob(os.path.join(current_dir, "log.lammps")))
    
    for file in junk_files:
        try:
            os.remove(file)
        except Exception:
            pass

def main():
    print("🔬 Initializing the Wolynes Lab Frustratometer via Command Line...")

    base_dir = os.path.abspath(os.getcwd())
    input_folder = os.path.join(base_dir, "matching_pdbs_to_fastas")
    output_folder = os.path.join(base_dir, "frustration_results")

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
        print(f"📁 Created results folder: {output_folder}")

    if not os.path.exists(input_folder):
        print(f"❌ Error: Could not find input folder at '{input_folder}'.")
        return

    # Fix the .ent issue
    ent_files = glob.glob(os.path.join(input_folder, "*.ent"))
    for ent_file in ent_files:
        os.rename(ent_file, ent_file.replace(".ent", ".pdb"))

    pdb_files = glob.glob(os.path.join(input_folder, "*.pdb"))
    
    if not pdb_files:
        print(f"⚠️ No PDB files found in '{input_folder}'.")
        return

    print(f"\n🚀 Found {len(pdb_files)} proteins to analyze. Starting batch process...\n")
    
    for pdb_path in pdb_files:
        filename = os.path.basename(pdb_path)
        pdb_id = filename.replace(".pdb", "")
        
        print(f"⚙️  Analyzing {pdb_id}...")
        
        # WIPE PREVIOUS BROKEN FILES BEFORE STARTING
        clean_old_files(pdb_id, output_folder, base_dir)
        
        r_command = f"""
        suppressMessages(library(frustratometeR))
        calculate_frustration(PdbFile='{pdb_path}', Mode='mutational', ResultsDir='{output_folder}')
        """
        
        try:
            process = subprocess.run(
                ["Rscript", "-e", r_command],
                capture_output=True, text=True
            )
            
            search_pattern = os.path.join(output_folder, f"*{pdb_id}*.pdb_mutational")
            found_files = glob.glob(search_pattern)
            
            if process.returncode == 0:
                print(f"   ✅ Success: Hotspots for {pdb_id} mapped!")
            elif found_files:
                print(f"   ✅ Partial Success: Data calculated for {pdb_id} (R graph plotting skipped).")
            else:
                print(f"   ❌ Error analyzing {pdb_id}.")
                print(f"   --- R ERROR LOG ---")
                print(process.stderr.strip())
                print(f"   -------------------")
                
        except Exception as e:
             print(f"   ❌ System error: {e}")

    print("\n🎉 Batch Analysis Complete!")

if __name__ == "__main__":
    main()
