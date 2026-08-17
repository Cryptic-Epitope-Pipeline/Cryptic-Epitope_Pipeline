import os
import glob
import time
import requests
import re
import csv
from Bio.Seq import Seq

# ==========================================
# 1. CONFIGURATION & DIRECTORIES
# ==========================================
SCRIPT_NAME = "af2_target_prioritizer.py"

desktop_dir = os.path.expanduser("~/Desktop")
PROJECT_DIR = os.path.join(desktop_dir, "Protein_Project")
INPUT_DIR = os.path.join(PROJECT_DIR, "gene_summaries") # Folder with your FASTA files

OUTPUT_HTML = os.path.join(PROJECT_DIR, "AF2_Target_Priority_Rankings.html")
OUTPUT_CSV = os.path.join(PROJECT_DIR, "AF2_Target_Priority_Rankings.csv")

HEADERS = {"Accept": "application/json"}

# ==========================================
# 2. UNIPROT API QUERY (For Oligomeric State)
# ==========================================
def fetch_uniprot_subunit(gene_symbol):
    url = "https://rest.uniprot.org/uniprotkb/search"
    query = f"(gene_exact:{gene_symbol}) AND (reviewed:true) AND (organism_id:9606)"
    params = {"query": query, "fields": "cc_subunit", "format": "json", "size": 1}

    try:
        res = requests.get(url, params=params, headers=HEADERS, timeout=10)
        res.raise_for_status()
        data = res.json()
        if not data.get("results"): return "Unknown"
        
        comments = data["results"][0].get("comments", [])
        for comment in comments:
            if comment.get("commentType") == "SUBUNIT":
                texts = comment.get("texts", [])
                if texts: return texts[0].get("value", "")
        return "Unknown"
    except Exception:
        return "API Error"

# ==========================================
# 3. SEQUENCE PARSING & AF2 RANKING LOGIC
# ==========================================
def extract_gene_from_filename(filename):
    base = os.path.basename(filename).replace('.fasta', '').replace('.fa', '')
    parts = re.split(r'[_-]', base)
    return parts[0].upper() if parts else base.upper()

def analyze_sequence(fasta_path):
    """Reads a FASTA file, auto-translates DNA to Protein, and counts Cys/N-Glyc."""
    with open(fasta_path, 'r') as f:
        lines = f.readlines()
    
    # Rebuild sequence ignoring headers
    seq = "".join([l.strip().upper() for l in lines if not l.startswith(">")])
    seq = re.sub(r'[^A-Z]', '', seq) # Keep only letters
    
    if len(seq) == 0: return 0, 0, 0

    # AUTO-DETECT DNA AND TRANSLATE TO PROTEIN
    if set(seq).issubset(set('ATCGN')):
        longest_pep = ""
        # Check all 3 forward reading frames
        for frame in range(3):
            dna_frame = seq[frame:]
            dna_frame = dna_frame[:len(dna_frame) - (len(dna_frame) % 3)]
            translated = str(Seq(dna_frame).translate())
            peptides = translated.split('*')
            
            for pep in peptides:
                if 'M' in pep:
                    m_idx = pep.find('M')
                    pep_orf = pep[m_idx:]
                    if len(pep_orf) > len(longest_pep):
                        longest_pep = pep_orf
                        
        if longest_pep:
            seq = longest_pep
        else:
            # Fallback if no Methionine found
            seq = str(Seq(seq[:len(seq) - (len(seq) % 3)]).translate())
    
    seq_len = len(seq)
    cys_count = seq.count('C')
    # N-Glyc Motif: N followed by anything but P, followed by S or T
    nglyc_matches = re.findall(r'(?=N[^P][ST])', seq)
    nglyc_count = len(nglyc_matches)
    
    return seq_len, cys_count, nglyc_count

def determine_af2_tier(seq_len, cys_count, nglyc_count, subunit_text):
    """
    Ranks targets into 4 Tiers based on the provided AF2 accuracy criteria.
    """
    sub_lower = subunit_text.lower()
    multimer_keywords = ["dimer", "trimer", "tetramer", "pentamer", "multimer", "oligomer"]
    is_multimer = any(kw in sub_lower for kw in multimer_keywords)
    
    is_heavily_glycosylated = nglyc_count >= 4 or (seq_len > 0 and (nglyc_count / seq_len) > 0.01)
    has_disulfides = cys_count >= 4
    
    # Tier 4: Heavily Glycosylated 
    if is_heavily_glycosylated:
        return 4, "Low Physiological Accuracy", "Heavily Glycosylated (>3 motifs or >1% density). AF2 ignores bulky glycans."
    
    # Tier 3: Multimeric / Hetero-oligomeric
    elif is_multimer:
        return 3, "Moderate Accuracy", "Multimeric complex detected. AF2-Multimer required; interfaces may be inaccurate."
    
    # Tier 2: Canonical Disulfide-Bonded
    elif has_disulfides:
        return 2, "High Accuracy", "Disulfide-bonded. AF2 places Cys pairs well, but complex knotting requires validation."
    
    # Tier 1: Unmodified, Monomeric Globular Domains
    else:
        return 1, "Highest Accuracy", "Unmodified monomeric globular domain. Ideal candidate for AF2."

# ==========================================
# 4. MAIN EXECUTION & HTML GENERATION
# ==========================================
def main():
    print("=" * 60)
    print("🧬 ALPHAFOLD2 TARGET PRIORITIZATION ENGINE")
    print("=" * 60)

    if not os.path.exists(INPUT_DIR):
        print(f"❌ Error: Cannot find FASTA directory: '{INPUT_DIR}'")
        return

    fasta_files = glob.glob(os.path.join(INPUT_DIR, "*.fasta")) + glob.glob(os.path.join(INPUT_DIR, "*.fa"))
    if not fasta_files:
        print(f"⚠️ No FASTA files found in '{INPUT_DIR}'.")
        return

    print(f"🔍 Analyzing {len(fasta_files)} sequences for Cysteines, Glycans, and Subunit structure...\n")
    results = []
    
    for filepath in fasta_files:
        gene_name = extract_gene_from_filename(filepath)
        print(f"Profiling: {gene_name}...")
        
        # 1. Sequence Analysis (Now auto-translates DNA!)
        seq_len, cys_count, nglyc_count = analyze_sequence(filepath)
        
        # 2. Subunit Analysis
        subunit_text = fetch_uniprot_subunit(gene_name)
        
        # 3. AF2 Tier Ranking
        tier_num, tier_label, rationale = determine_af2_tier(seq_len, cys_count, nglyc_count, subunit_text)
        
        results.append({
            "gene": gene_name,
            "tier": tier_num,
            "label": tier_label,
            "rationale": rationale,
            "len": seq_len,
            "cys": cys_count,
            "nglyc": nglyc_count,
            "subunit": subunit_text
        })
        time.sleep(0.3)

    # Sort by Tier (1 to 4)
    results.sort(key=lambda x: x["tier"])

    # --- WRITE CSV ---
    with open(OUTPUT_CSV, mode='w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(["Gene", "AF2 Tier", "Confidence Label", "Rationale", "Length", "Cysteines", "N-Glyc Sites", "Oligomeric State"])
        for r in results:
            writer.writerow([r["gene"], r["tier"], r["label"], r["rationale"], r["len"], r["cys"], r["nglyc"], r["subunit"]])

    # --- WRITE HTML DASHBOARD ---
    html = f"""
    <html>
    <head>
        <title>AlphaFold2 Priority Rankings</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f4f6f9; color: #333; }}
            h1 {{ color: #1e3a8a; border-bottom: 3px solid #1e3a8a; padding-bottom: 10px; margin-bottom: 20px; }}
            table {{ border-collapse: collapse; width: 100%; margin-top: 20px; background-color: white; box-shadow: 0 2px 5px rgba(0,0,0,0.05); }}
            th, td {{ border: 1px solid #e2e8f0; text-align: left; padding: 12px; }}
            th {{ background-color: #1e3a8a; color: white; }}
            
            .script-info {{ background-color: #2b2b2b; color: #4ade80; padding: 12px 15px; border-radius: 4px; font-family: monospace; font-size: 13px; margin-bottom: 20px; line-height: 1.5; border-left: 5px solid #1e3a8a; }}
            .legend-box {{ background-color: #e8f0fe; padding: 15px; border-left: 5px solid #1a73e8; margin-bottom: 20px; font-size: 14px; line-height: 1.6; border-radius: 4px; }}
            
            .tier-1 {{ background-color: #dcfce7; color: #166534; font-weight: bold; padding: 4px 8px; border-radius: 4px; }} /* Green */
            .tier-2 {{ background-color: #e0f2fe; color: #1e40af; font-weight: bold; padding: 4px 8px; border-radius: 4px; }} /* Blue */
            .tier-3 {{ background-color: #fef08a; color: #854d0e; font-weight: bold; padding: 4px 8px; border-radius: 4px; }} /* Yellow */
            .tier-4 {{ background-color: #fee2e2; color: #991b1b; font-weight: bold; padding: 4px 8px; border-radius: 4px; }} /* Red */
        </style>
    </head>
    <body>
        <h1>🧬 AlphaFold2 Target Prioritization Dashboard</h1>
        
        <div class="script-info">
            <b>[System]</b> Execution Script: {SCRIPT_NAME}<br>
            <b>[Input]</b> Source Directory: {INPUT_DIR}<br>
            <b>[Output]</b> Report Saved To: {PROJECT_DIR}
        </div>
        
        <div class="legend-box">
            <b>Ranking Criteria (Based on AF2 Performance Literature):</b><br>
            • <span class="tier-1">Tier 1: Highest Accuracy</span> - Unmodified, Monomeric Globular Domains (Low Cys, Low Glyco, Monomeric).<br>
            • <span class="tier-2">Tier 2: High Accuracy</span> - Canonical Disulfide-Bonded Proteins (High Cys, Low Glyco). AF2 places pairs well but complex knots need review.<br>
            • <span class="tier-3">Tier 3: Moderate Accuracy</span> - Multimeric / Hetero-oligomeric Complexes. Interfaces predicted by AF2-Multimer must be heavily scrutinized.<br>
            • <span class="tier-4">Tier 4: Low Physiological Accuracy</span> - Heavily Glycosylated Proteins (High N-Glyc). AF2 is blind to PTMs; backbone conformations in these regions are highly suspect.
        </div>

        <table>
            <tr>
                <th style="width: 8%;">Gene</th>
                <th style="width: 16%;">AF2 Accuracy Tier</th>
                <th style="width: 29%;">Biophysical Rationale</th>
                <th style="width: 8%;">Cys Count</th>
                <th style="width: 8%;">N-Glyc Count</th>
                <th style="width: 25%;">UniProt Subunit Data</th>
            </tr>
    """

    for r in results:
        tier_class = f"tier-{r['tier']}"
        html += f"""
            <tr>
                <td style="font-weight: bold;">{r['gene']}</td>
                <td><span class="{tier_class}">Tier {r['tier']}: {r['label']}</span></td>
                <td style="font-size: 13px;">{r['rationale']}</td>
                <td style="text-align: center; font-weight: bold;">{r['cys']}</td>
                <td style="text-align: center; font-weight: bold;">{r['nglyc']}</td>
                <td style="font-size: 12px; color: #555;">{r['subunit'][:150]}...</td>
            </tr>
        """

    html += "</table></body></html>"

    with open(OUTPUT_HTML, "w", encoding='utf-8') as f: f.write(html)
    print("\n" + "=" * 60)
    print(f"🎉 Rankings Complete! Open '{OUTPUT_HTML}' to view.")

if __name__ == "__main__":
    main()