import os
import glob
import time
import requests
import re
import csv

# ==========================================
# 1. CONFIGURATION & DIRECTORIES
# ==========================================
SCRIPT_NAME = "find_gene_summaries.py"

# Dynamically point to the Desktop/protein_project folder
desktop_dir = os.path.expanduser("~/Desktop")
PROJECT_DIR = os.path.join(desktop_dir, "protein_project")

# Dedicated sandbox folder for small-scale testing
INPUT_DIR = os.path.join(PROJECT_DIR, "gene_summaries") 

# Save outputs to the main project folder
OUTPUT_HTML_REPORT = os.path.join(PROJECT_DIR, "Target_Biological_Summary.html")
OUTPUT_CSV_REPORT = os.path.join(PROJECT_DIR, "Target_Biological_Summary.csv")

HEADERS = {
    "Accept": "application/json"
}

# ==========================================
# 2. OLIGOMERIC PARSING LOGIC
# ==========================================
def extract_oligomeric_state(text):
    """
    Scans the UniProt subunit text to extract the specific oligomeric state.
    Defaults to 'Likely Monomer' if no multimeric keywords are found.
    """
    if not text or text == "Oligomeric state unknown.":
        return "Unspecified (Likely Monomer)"
        
    keywords = ["monomer", "homodimer", "heterodimer", "dimer", "trimer", "tetramer", 
                "pentamer", "hexamer", "heptamer", "octamer", "multimer", "oligomer"]
    
    found_states = []
    text_lower = text.lower()
    
    for kw in keywords:
        # Use regex to find whole words matching the keywords
        if re.search(rf'\b{kw}[a-z]*\b', text_lower):
            found_states.append(kw.capitalize())
            
    if found_states:
        # Clean up redundancies (e.g., if it finds both 'Homodimer' and 'Dimer', just keep 'Homodimer')
        if ("Homodimer" in found_states or "Heterodimer" in found_states) and "Dimer" in found_states:
            found_states.remove("Dimer")
        return ", ".join(found_states)
    else:
        return "Unspecified (Likely Monomer)"

# ==========================================
# 3. UNIPROT API QUERY ENGINE
# ==========================================
def fetch_uniprot_biology(gene_symbol):
    """
    Queries the UniProt REST API for human, reviewed proteins.
    """
    url = "https://rest.uniprot.org/uniprotkb/search"
    query = f"(gene_exact:{gene_symbol}) AND (reviewed:true) AND (organism_id:9606)"
    params = {
        "query": query,
        "fields": "accession,protein_name,cc_function,cc_subunit,cc_interaction",
        "format": "json",
        "size": 1 
    }

    try:
        res = requests.get(url, params=params, headers=HEADERS, timeout=10)
        res.raise_for_status()
        data = res.json()
        
        if not data.get("results"):
            return None
            
        protein_data = data["results"][0]
        
        func_text = "No functional description available."
        subunit_text = "Oligomeric state unknown."
        interactions = []

        comments = protein_data.get("comments", [])
        for comment in comments:
            c_type = comment.get("commentType")
            
            if c_type == "FUNCTION":
                texts = comment.get("texts", [])
                if texts:
                    func_text = texts[0].get("value", "")
            
            elif c_type == "SUBUNIT":
                texts = comment.get("texts", [])
                if texts:
                    subunit_text = texts[0].get("value", "")
                    
            elif c_type == "INTERACTION":
                interactants = comment.get("interactions", [])
                for interaction in interactants:
                    target = interaction.get("interactantTwo", {}).get("geneName")
                    if target and target not in interactions:
                        interactions.append(target)

        # Truncate overly long functional descriptions
        if len(func_text) > 400:
            func_text = func_text[:397] + "..."

        # Extract the short state for the dedicated column
        extracted_state = extract_oligomeric_state(subunit_text)

        return {
            "function": func_text,
            "predicted_state": extracted_state,
            "subunit_details": subunit_text,
            "interactions": ", ".join(interactions) if interactions else "None heavily curated."
        }

    except Exception as e:
        print(f"  [!] API Error for {gene_symbol}: {e}")
        return None

# ==========================================
# 4. SMART FILENAME PARSER
# ==========================================
def extract_gene_from_filename(filename):
    base = os.path.basename(filename).replace('.fasta', '').replace('.fa', '')
    parts = re.split(r'[_-]', base)
    if parts:
        return parts[0].upper()
    return base.upper()

# ==========================================
# 5. MAIN EXECUTION & HTML GENERATION
# ==========================================
def main():
    print("=" * 60)
    print("🧬 TARGET BIOLOGY & OLIGOMERIC STATE SUMMARIZER")
    print("=" * 60)

    if not os.path.exists(PROJECT_DIR):
        os.makedirs(PROJECT_DIR)

    if not os.path.exists(INPUT_DIR):
        os.makedirs(INPUT_DIR)
        print(f"\n📁 Created new sandbox folder: '{INPUT_DIR}'")
        print("👉 ACTION REQUIRED: Copy your .fasta files into the 'gene_summaries' folder and run again.")
        return

    fasta_files = glob.glob(os.path.join(INPUT_DIR, "*.fasta")) + glob.glob(os.path.join(INPUT_DIR, "*.fa"))
    
    if not fasta_files:
        print(f"\n⚠️ No .fasta files found in '{INPUT_DIR}'.")
        return

    print(f"🔍 Found {len(fasta_files)} FASTA files. Extracting gene names and querying UniProt...\n")
    
    results = []
    for filepath in fasta_files:
        gene_name = extract_gene_from_filename(filepath)
        print(f"Fetching data for: {gene_name}...")
        
        bio_data = fetch_uniprot_biology(gene_name)
        if bio_data:
            results.append({
                "gene": gene_name,
                "function": bio_data["function"],
                "predicted_state": bio_data["predicted_state"],
                "subunit_details": bio_data["subunit_details"],
                "interactions": bio_data["interactions"]
            })
            print(f"  ✅ Success.")
        else:
            print(f"  ❌ No curated data found for {gene_name}.")
            
        time.sleep(0.5) 

    if not results:
        return

    # --- WRITE CSV ---
    with open(OUTPUT_CSV_REPORT, mode='w', newline='', encoding='utf-8') as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["Gene", "Primary Function", "Predicted State", "Subunit Details", "Known Interacting Proteins"])
        for r in results:
            writer.writerow([r["gene"], r["function"], r["predicted_state"], r["subunit_details"], r["interactions"]])

    # --- WRITE HTML DASHBOARD ---
    html = f"""
    <html>
    <head>
        <title>Target Biology Summary</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f4f6f9; color: #333; }}
            h1 {{ color: #1e3a8a; border-bottom: 3px solid #1e3a8a; padding-bottom: 10px; margin-bottom: 20px; }}
            
            .script-info {{ background-color: #2b2b2b; color: #4ade80; padding: 15px; border-radius: 6px; font-family: monospace; font-size: 14px; margin-bottom: 25px; border-left: 5px solid #1e3a8a; }}
            
            table {{ border-collapse: collapse; width: 100%; background-color: white; box-shadow: 0 2px 5px rgba(0,0,0,0.05); }}
            th, td {{ border: 1px solid #e2e8f0; text-align: left; padding: 15px; vertical-align: top; }}
            th {{ background-color: #1e3a8a; color: white; }}
            
            .gene-col {{ font-weight: bold; color: #d93025; font-size: 16px; }}
            .highlight-state {{ background-color: #e0f2fe; color: #1d4ed8; font-weight: bold; padding: 4px 8px; border-radius: 4px; display: inline-block; text-align: center; border: 1px solid #bfdbfe; }}
            .monomer-state {{ background-color: #f1f5f9; color: #475569; font-weight: bold; padding: 4px 8px; border-radius: 4px; display: inline-block; border: 1px solid #cbd5e1; }}
        </style>
    </head>
    <body>
        <h1>🔬 Target Biology & Oligomeric State Summary</h1>
        
        <div class="script-info">
            <b>[System]</b> Execution Script: {SCRIPT_NAME}<br>
            <b>[Input]</b> Source Directory: {INPUT_DIR}
        </div>
        
        <p>This report summarizes the baseline biological function, oligomeric architecture, and known interaction networks of your current targets, retrieved dynamically from the UniProtKB database.</p>
        
        <table>
            <tr>
                <th style="width: 8%;">Gene</th>
                <th style="width: 12%;">Predicted State</th>
                <th style="width: 30%;">Primary Function</th>
                <th style="width: 30%;">Subunit Details</th>
                <th style="width: 20%;">Key Interacting Proteins</th>
            </tr>
    """

    for r in results:
        # Determine badge color based on whether it is a monomer or multimer
        if "Monomer" in r["predicted_state"]:
            state_badge = f"<span class='monomer-state'>{r['predicted_state']}</span>"
        else:
            state_badge = f"<span class='highlight-state'>{r['predicted_state']}</span>"

        html += f"""
            <tr>
                <td class="gene-col">{r['gene']}</td>
                <td>{state_badge}</td>
                <td style="font-size: 13px;">{r['function']}</td>
                <td style="font-size: 13px; color: #555;"><i>{r['subunit_details']}</i></td>
                <td style="font-size: 13px;">{r['interactions']}</td>
            </tr>
        """

    html += "</table></body></html>"

    with open(OUTPUT_HTML_REPORT, "w", encoding='utf-8') as f:
        f.write(html)

    print("\n" + "=" * 60)
    print(f"🎉 Complete! Generated two reports in your Protein_Project folder:")
    print(f"  1. HTML Dashboard: {OUTPUT_HTML_REPORT}")
    print(f"  2. Spreadsheet: {OUTPUT_CSV_REPORT}")

if __name__ == "__main__":
    main()