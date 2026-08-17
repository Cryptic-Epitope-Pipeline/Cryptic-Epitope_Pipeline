import os
import shutil
import glob

# --- Configuration ---
INPUT_DIR = "AF2_Raw_Results"
OUTPUT_DIR = "Best_Structures"
HTML_REPORT = "AF2_Confidence_Report.html"
TAG_LIBRARY = {
    "ALFA": {"sequence": "SRLEEELRRRLTE", "best_for": "Alpha Helix", "avoid": "Beta Sheets, Flexible Loops (if mobility is required)", "charge": "Neutral", "desc": "Forms a highly stable, rigid alpha-helix. Excellent for helices as it will not disrupt local helical hydrogen bonding."},
    "HIS": {"sequence": "HHHHHH", "best_for": "Alpha Helix, Solvent-Exposed Surface", "avoid": "Beta Sheets, Acidic loops, Metal-binding sites", "charge": "Positive/Neutral (pH-dependent)", "desc": "Small and highly versatile, but avoid placing near dense clusters of negative charges or active sites."},
    "FLAG": {"sequence": "DYKDDDDK", "best_for": "Highly Exposed Flexible Loops", "avoid": "Alpha Helices, Beta Sheets, Acidic environments", "charge": "Highly Negative (-5)", "desc": "Extremely hydrophilic and soluble. Excellent for projecting out of loops; causes severe helical/sheet disruption."},
    "HA": {"sequence": "YPYDVPDYA", "best_for": "Beta-Turns, Flexible Loops", "avoid": "Alpha Helices", "charge": "Moderately Negative (-2)", "desc": "Contains proline residues which naturally induce structural turns, making it a classic 'helix-breaker'."},
    "c-Myc": {"sequence": "EQKLISEEDL", "best_for": "Loops, Helix-to-Loop Transitions", "avoid": "Core Beta Sheets", "charge": "Moderately Negative (-2)", "desc": "Amphipathic character. Bulky hydrophobic and heavily charged residues will disrupt tight beta-strand packing."},
    "Strep II": {"sequence": "WSHPQFEK", "best_for": "Surface Loops, Outer Beta Sheets", "avoid": "Buried Hydrophobic Cores", "charge": "Neutral", "desc": "Highly balanced and biophysically inert. One of the least disruptive tags for baseline native stability."},
    "V5": {"sequence": "GKPIPNPLLGLDST", "best_for": "Highly Exposed Flexible Loops", "avoid": "Alpha Helices", "charge": "Neutral / Mixed", "desc": "A newer, highly robust loop tag with extremely low background binding in mammalian lysates."},
    "Spot": {"sequence": "PDRVRAVSHWSS", "best_for": "Beta-Turns, Beta-Hairpins", "avoid": "Alpha Helices", "charge": "Neutral / Mixed", "desc": "Folds into a stable beta-hairpin conformation. Perfect for placing at the vertex of turn-connecting sheets."}
}

def calculate_average_plddt(pdb_path):
    plddt_scores = []
    try:
        with open(pdb_path, 'r') as f:
            for line in f:
                if line.startswith("ATOM  "):
                    try:
                        b_factor = float(line[60:66].strip())
                        plddt_scores.append(b_factor)
                    except ValueError:
                        continue
    except Exception as e:
        print(f"Error reading {pdb_path}: {e}")
        return 0.0
    return sum(plddt_scores) / len(plddt_scores) if plddt_scores else 0.0

def run_interactive_recommender():
    print("\\n" + "="*60)
    print("🧬 INTERACTIVE EPITOPE TAG RECOMMENDER (NEXT-BATCH DESIGN) 🧬")
    print("="*60)
    hotspot_name = input("Enter the name of your target hotspot (e.g., Loop_A): ").strip() or "Hotspot_Region"

    print("\\n1. Secondary Structure of Native Hotspot:")
    print("   [1] Alpha Helix\\n   [2] Beta Sheet\\n   [3] Flexible Loop\\n   [4] Beta Turn / Hairpin")
    sec_choice = input("Select (1-4): ")
    struct_map = {"1": "Alpha Helix", "2": "Beta Sheet", "3": "Flexible Loop", "4": "Beta Turn / Hairpin"}
    sec_struct = struct_map.get(sec_choice, "Flexible Loop")

    print("\\n2. Estimated Exposure % (Is it buried or on the surface?):")
    print("   [1] Highly Exposed (>50%)\\n   [2] Partially Exposed (20-50%)\\n   [3] Buried (<20%)")
    exp_choice = input("Select (1-3): ")
    exp_map = {"1": "Highly Exposed", "2": "Partially Exposed", "3": "Buried"}
    exposure = exp_map.get(exp_choice, "Highly Exposed")

    print("\\n3. Local Environment Charge (Flanking Amino Acids):")
    print("   [1] Positive (Basic - K, R)\\n   [2] Negative (Acidic - D, E)\\n   [3] Neutral / Mixed")
    charge_choice = input("Select (1-3): ")
    charge_map = {"1": "Positive", "2": "Negative", "3": "Neutral"}
    local_charge = charge_map.get(charge_choice, "Neutral")

    recommended = []
    avoid = []

    for tag, props in TAG_LIBRARY.items():
        if "Helix" in sec_struct and "Helix" not in props["best_for"]:
            avoid.append((tag, f"Structurally incompatible with {sec_struct} (will disrupt hydrogen bonding)."))
            continue
        if "Sheet" in sec_struct and "Sheet" in props["avoid"]:
            avoid.append((tag, f"Actively breaks Beta Sheets due to steric/electrostatic clashes."))
            continue
        if "Loop" in sec_struct and "Helix" in props["best_for"] and tag == "ALFA":
            avoid.append((tag, "ALFA tag forms a rigid helix, which may restrict required loop flexibility."))
            continue
            
        if local_charge == "Negative" and "Negative" in props["charge"]:
            avoid.append((tag, "Electrostatic repulsion (negative tag flanking an acidic pocket)."))
            continue
            
        if exposure == "Buried" and tag in ["FLAG", "V5", "c-Myc"]:
            avoid.append((tag, f"Tag sequence is too bulky/hydrophilic for a {exposure} region."))
            continue
        recommended.append((tag, props["sequence"], props["desc"]))

    rec_filename = f"{hotspot_name.replace(' ', '_')}_Tag_Design_Strategy.html"

    html = f"""
    <html>
    <head>
        <title>Design Strategy: {hotspot_name}</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f9f9f9; color: #333; }}
            h2 {{ border-bottom: 2px solid #0056b3; padding-bottom: 10px; color: #0056b3; }}
            .param {{ background-color: #e9ecef; padding: 15px; border-radius: 5px; margin-bottom: 25px; line-height: 1.6; }}
            table {{ border-collapse: collapse; width: 100%; margin-bottom: 30px; background-color: white; }}
            th, td {{ border: 1px solid #ddd; text-align: left; padding: 12px; }}
            th {{ background-color: #0056b3; color: white; }}
            .good {{ color: green; font-weight: bold; }}
            .bad {{ color: red; font-weight: bold; }}
        </style>
    </head>
    <body>
        <h2>🎯 Custom Epitope Design Strategy: {hotspot_name}</h2>
        <div class="param">
            <strong>Target Constraints:</strong><br>
            • Native Secondary Structure: <b>{sec_struct}</b><br>
            • Solvent Accessibility: <b>{exposure}</b><br>
            • Surrounding Local Charge: <b>{local_charge}</b>
        </div>
        
        <h3>✅ Recommended Tag Options</h3>
        <table>
            <tr><th>Epitope Tag</th><th>Amino Acid Sequence</th><th>Biophysical Rationale</th></tr>
    """
    for tag, seq, desc in recommended:
        html += f"<tr><td class='good'>{tag}</td><td><code>{seq}</code></td><td>{desc}</td></tr>"
    
    html += """
        </table>
        <h3>❌ Tags to Avoid</h3>
        <table>
            <tr><th>Epitope Tag</th><th>Reason for Avoidance</th></tr>
    """
    for tag, reason in avoid:
        html += f"<tr><td class='bad'>{tag}</td><td>{reason}</td></tr>"
        
    html += "</table></body></html>"
    
    with open(rec_filename, "w") as f:
        f.write(html)
        
    print(f"\\n🎉 Done! Saved custom report to: './{rec_filename}'")

def process_results():
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)

    html_content = f"""
    <html>
    <head>
        <title>AlphaFold2 Tag-Swap Confidence Report</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f4f6f9; color: #333; }}
            h2 {{ color: #1e3a8a; border-bottom: 3px solid #1e3a8a; padding-bottom: 10px; margin-top: 40px; }}
            h3 {{ color: #2563eb; margin-top: 30px; }}
            table {{ border-collapse: collapse; width: 100%; margin-bottom: 25px; background-color: white; box-shadow: 0 2px 5px rgba(0,0,0,0.05); }}
            th, td {{ border: 1px solid #e2e8f0; text-align: left; padding: 12px; }}
            th {{ background-color: #1e3a8a; color: white; }}
            .high-conf {{ color: #15803d; font-weight: bold; }}
            .med-conf {{ color: #b45309; font-weight: bold; }}
            .low-conf {{ color: #b91c1c; font-weight: bold; }}
            .desc-box {{ background-color: #eff6ff; padding: 15px; border-left: 5px solid #2563eb; margin-bottom: 30px; border-radius: 4px; }}
        </style>
    </head>
    <body>
        <h2>🔬 Cryptic Epitope Tag-Swap Results</h2>
        <div class="desc-box">
            This dashboard details the model rankings of your completed tag-swap runs. Structures are extracted and ranked based on average pLDDT scores directly parsed from the PDB structure files.
        </div>
    """

    # --- NEW: Check for loose PDB files directly in 'AF2_Raw_Results' ---
    loose_pdbs = glob.glob(os.path.join(INPUT_DIR, "*.pdb"))
    
    # Check for subfolders in raw results
    run_folders = [f.path for f in os.scandir(INPUT_DIR) if f.is_dir()]
    data_found = False

    # Process loose files first if they exist
    if loose_pdbs:
        data_found = True
        scored_models = []
        for pdb_path in loose_pdbs:
            filename = os.path.basename(pdb_path)
            plddt = calculate_average_plddt(pdb_path)
            scored_models.append((filename, plddt, pdb_path))
            
        # Sort loose models (highest average pLDDT first)
        scored_models.sort(key=lambda x: x[1], reverse=True)
        
        if scored_models:
            # Copy the #1 best loose structure to Best_Structures
            best_filename, best_plddt, best_path = scored_models[0]
            dest_name = f"Direct_Upload_BEST_{best_filename}"
            dest_path = os.path.join(OUTPUT_DIR, dest_name)
            
            shutil.copy(best_path, dest_path)
            print(f"Processed loose file: {best_filename} -> {dest_name} (Avg pLDDT: {best_plddt:.2f})")
            html_content += "<h3>Directly Uploaded PDB Files</h3>"
            html_content += "<table><tr><th>Rank (by pLDDT)</th><th>Structure Filename</th><th>Parsed Average pLDDT (0-100)</th></tr>"
            
            for rank, (fname, plddt, _) in enumerate(scored_models, start=1):
                if plddt >= 90: conf_class = "high-conf"
                elif plddt >= 70: conf_class = "med-conf"
                else: conf_class = "low-conf"
                html_content += f"<tr><td>Rank {rank}</td><td>{fname}</td><td class='{conf_class}'>{plddt:.2f}</td></tr>"
            html_content += "</table>"

    # Process subfolders
    for folder in run_folders:
        run_name = os.path.basename(folder)
        pdb_files = glob.glob(os.path.join(folder, "*.pdb")) # More flexible: grabs any PDB in folder
        
        if not pdb_files:
            continue
            
        data_found = True
        scored_models = []
        for pdb_path in pdb_files:
            filename = os.path.basename(pdb_path)
            
            # Extract rank (e.g. rank_001) or default to filename
            rank_str = "Model"
            if "rank_" in filename:
                idx = filename.find("rank_")
                rank_str = filename[idx:idx+8].replace('_', ' ').title()
                
            plddt = calculate_average_plddt(pdb_path)
            scored_models.append((rank_str, filename, plddt, pdb_path))
            
        # Sort: Try to sort by "Rank" if present, otherwise sort by pLDDT
        if any("Rank" in m[0] for m in scored_models):
            scored_models.sort(key=lambda x: x[0])
        else:
            scored_models.sort(key=lambda x: x[2], reverse=True)
            
        if scored_models:
            best_rank, best_filename, best_plddt, best_path = scored_models[0]
            dest_name = f"{run_name}_BEST_structure.pdb"
            dest_path = os.path.join(OUTPUT_DIR, dest_name)
            
            shutil.copy(best_path, dest_path)
            print(f"Processed folder: {run_name} -> {dest_name} (Avg pLDDT: {best_plddt:.2f})")
            html_content += f"<h3>Perturbation Folder: {run_name}</h3>"
            html_content += "<table><tr><th>Model Rank</th><th>Structure Filename</th><th>Parsed Average pLDDT (0-100)</th></tr>"
            
            for rank_label, fname, plddt, _ in scored_models[:5]:
                if plddt >= 90: conf_class = "high-conf"
                elif plddt >= 70: conf_class = "med-conf"
                else: conf_class = "low-conf"
                    
                html_content += f"<tr><td>{rank_label}</td><td>{fname}</td><td class='{conf_class}'>{plddt:.2f}</td></tr>"
            html_content += "</table>"

    if not data_found:
        print(f"⚠️ No PDB files found in '{INPUT_DIR}' (either loose or in subfolders). Skipping table generation.")
        html_content += "<p style='color:red;'>No PDB structures were detected. Please ensure your files end in '.pdb'.</p>"

    # --- Append the Epitope Master Library reference to the bottom ---
    html_content += """
        <h2>📚 Epitope Tag Reference Library</h2>
        <p>Use this reference table to evaluate which tags to select for future insertions based on localized target structural constraints.</p>
        <table>
            <tr><th>Tag Name</th><th>Amino Acid Sequence</th><th>Target Structure</th><th>Structures to Avoid</th><th>Net Charge</th><th>Biophysical Profile</th></tr>
    """
    for t_name, info in TAG_LIBRARY.items():
        html_content += f"""
            <tr>
                <td><b>{t_name}</b></td>
                <td><code>{info['sequence']}</code></td>
                <td>{info['best_for']}</td>
                <td>{info['avoid']}</td>
                <td>{info['charge']}</td>
                <td>{info['desc']}</td>
            </tr>
        """
    html_content += "</table></body></html>"
    
    with open(HTML_REPORT, "w") as html_file:
        html_file.write(html_content)
        
    print(f"\\n🎉 Dashboard generated: '~/Desktop/protein_project/{HTML_REPORT}'")

if __name__ == "__main__":
    process_results()
    
    choice = input("\\nWould you like to run the Interactive Tag Recommender for a new hotspot? (y/n): ").strip().lower()
    if choice == 'y':
        run_interactive_recommender()