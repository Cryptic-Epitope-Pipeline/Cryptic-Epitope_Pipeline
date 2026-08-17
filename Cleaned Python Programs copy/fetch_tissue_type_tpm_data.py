import os
import math
import csv
import sys
import time
import requests
import urllib3

# Bypass firewall SSL warnings
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

HEADERS = {
    "Content-Type": "application/json",
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"
}

# =======================================================
# 1. BIOLOGICAL GENE GROUPINGS
# =======================================================
# Master list grouping HGNC symbols by Biological Function
GENE_GROUPS = {
    "1. Master Chaperones & NEFs (Core Engines)": {
        "HSPA5": "Grp78", "HSP90B1": "Grp94", "HYOU1": "Grp170"
    },
    "2. ERdj Family (Grp78 Co-Chaperones)": {
        "DNAJC1": "Erdj1", "DNAJC2": "Erdj2", "DNAJC3": "Erdj3", 
        "DNAJC4": "Erdj4", "DNAJC5": "Erdj5", "DNAJC6": "Erdj6", "DNAJC7": "Erdj7"
    },
    "3. Glycoprotein Quality Control (Lectin Cycle)": {
        "CANX": "Calnexin", "CALR": "Calreticulin", "UGGT1": "UGGT1", "UGGT2": "UGGT2"
    },
    "4. Oxidoreductases (Disulfide Bond Formation)": {
        "P4HB": "PDI", "PDIA3": "PDIA3", "PDIA4": "PDIA4", "PDIA6": "PDIA6"
    },
    "5. Peptidyl-Prolyl Isomerases (Twisting/Folding)": {
        "FKBP2": "FKBP2", "FKBP7": "FKBP7", "FKBP10": "FKBP10"
    },
    "6. Cell Cycle / Atypical": {
        "CCNB1": "Cyclin B"
    }
}

# Create a flat list of just the gene symbols for the API/CSV parsers to use
GENE_NAMES = {gene: name for group in GENE_GROUPS.values() for gene, name in group.items()}

# =======================================================
# 2. DYNAMIC CANCER CELL LINE FINDER (With Popularity & Quality Control)
# =======================================================
def get_popularity_score(row):
    """Heuristic to score how 'classic' or 'popular' a cell line is."""
    score = 0
    name = row.get("CellLineName", "").strip().upper()
    if not name: name = row.get("StrippedCellLineName", "").strip().upper()
    ccle_name = row.get("CCLE_Name", "").strip()
    if ccle_name and ccle_name != "Unknown" and ccle_name != "NA": score += 1000
    score -= len(name) * 10
    if any(x in name for x in ["CLONE", "KO", "WT", "MUT", "CAS9", "RESISTANT"]): score -= 500
    if name.startswith("ACH-"): score -= 1000
    return score

def get_dynamic_cell_lines(model_csv_path, expr_csv_path, target_tissue, max_lines=15):
    if not os.path.exists(model_csv_path) or not os.path.exists(expr_csv_path):
        print(f"❌ Error: Missing DepMap files. Ensure Model.csv and the Expression CSV are present.")
        sys.exit(1)
        
    print(f"\n🔎 Searching DepMap Metadata for '{target_tissue.title()}' cell lines...")
    aliases = [target_tissue]
    if target_tissue == "colon": aliases.extend(["colorectal", "bowel", "large intestine"])
    elif target_tissue == "kidney": aliases.extend(["renal"])
    elif target_tissue == "stomach": aliases.extend(["gastric"])
    elif target_tissue == "blood": aliases.extend(["leukemia", "lymphoma", "myeloma", "lymphoid", "myeloid"])
    elif target_tissue == "brain": aliases.extend(["cns", "glioma", "glioblastoma", "nervous system"])
    elif target_tissue == "liver": aliases.extend(["hepatic", "hepatocellular", "hcc", "hepatoma"])
    
    all_matched_rows = []
    with open(model_csv_path, mode='r', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        desc_cols = [col for col in reader.fieldnames if col.lower() in ["oncotreelineage", "oncotreeprimarydisease", "oncotreesubtype", "lineage", "primary_disease", "lineage_subtype", "tissue"]]
        if not desc_cols:
            print("❌ Error: Could not identify any lineage/disease columns in Model.csv.")
            sys.exit(1)
        for row in reader:
            for col in desc_cols:
                if any(alias in str(row.get(col, "")).lower() for alias in aliases):
                    all_matched_rows.append(row)
                    break
                    
    if not all_matched_rows:
        print(f"⚠️ Could not find any cancer cell lines matching '{target_tissue}' in Model.csv.")
        sys.exit(1)
        
    all_matched_rows.sort(key=get_popularity_score, reverse=True)
    print("✔️ Found potential candidates. Now validating for data completeness...")
    
    final_cell_lines = []
    final_depmap_mapping = {}
    
    full_expression_data = {}
    with open(expr_csv_path, mode='r', encoding='utf-8') as file:
        reader = csv.reader(file)
        header = next(reader)
        gene_to_full_col_name = {col.split(" ")[0]: col for col in header if col.split(" ")[0] in GENE_NAMES}
        col_name_to_idx = {name: i for i, name in enumerate(header)}
        
        for row in reader:
            if not row: continue
            model_id = row[0].strip()
            full_expression_data[model_id] = {
                gene: row[col_name_to_idx[full_name]] for gene, full_name in gene_to_full_col_name.items() if full_name in col_name_to_idx
            }

    for row in all_matched_rows:
        model_id = row.get("ModelID", "").strip()
        cell_name = row.get("CellLineName", "").strip() or row.get("StrippedCellLineName", model_id).strip()

        if not model_id or not cell_name or model_id in final_depmap_mapping or cell_name in final_cell_lines:
            continue

        if model_id in full_expression_data:
            expression_values = [full_expression_data[model_id].get(gene) for gene in GENE_NAMES.keys()]
            na_count = sum(1 for val in expression_values if not val or val == "N/A")

            if (na_count / len(GENE_NAMES)) > 0.20:
                print(f"   - Skipping '{cell_name}': Too much missing data ({na_count}/{len(GENE_NAMES)} genes).")
                continue
        else:
             print(f"   - Skipping '{cell_name}': No expression data found for this model ID.")
             continue

        final_depmap_mapping[model_id] = cell_name
        final_cell_lines.append(cell_name)

        if len(final_cell_lines) >= max_lines:
            break
            
    if not final_cell_lines:
        print(f"❌ Aborting: Could not find enough high-quality cell lines for '{target_tissue}'.")
        sys.exit(1)

    print(f"\n   ✅ Top {len(final_cell_lines)} High-Quality Cell Lines Selected: {', '.join(final_cell_lines)}")
    return final_cell_lines, final_depmap_mapping

# =======================================================
# 3. GTEX API ENGINE (AUTOMATIC BASELINE MATCHER)
# =======================================================
def get_gtex_gencode_id(gene_symbol):
    url = "https://gtexportal.org/api/v2/reference/gene"
    params = {"geneId": gene_symbol, "datasetId": "gtex_v8"}
    try:
        res = requests.get(url, params=params, headers=HEADERS, verify=False, timeout=10)
        res.raise_for_status()
        data = res.json().get("data", [])
        if data: return data[0].get("gencodeId")
    except Exception:
        pass
    return None

def fetch_dynamic_gtex_baseline(target_tissue):
    print(f"\n📡 Querying GTEx API for Healthy '{target_tissue.title()}' Baselines...")
    url = "https://gtexportal.org/api/v2/expression/medianGeneExpression"
    baselines = {}
    
    gtex_target = target_tissue
    if target_tissue == "colorectal": gtex_target = "colon"
    elif target_tissue == "renal": gtex_target = "kidney"
    elif target_tissue == "gastric": gtex_target = "stomach"
    
    for i, gene in enumerate(GENE_NAMES.keys(), 1):
        print(f"   [{i}/{len(GENE_NAMES)}] Fetching {gene}...", end="\r")
        gencode_id = get_gtex_gencode_id(gene)
        if not gencode_id:
            baselines[gene] = "N/A"
            time.sleep(0.2)
            continue
        params = {"datasetId": "gtex_v8", "gencodeId": gencode_id}
        try:
            res = requests.get(url, params=params, headers=HEADERS, verify=False, timeout=10)
            data = res.json().get("data", [])
            matched_tpms = [item.get("median", 0.0) for item in data if gtex_target in item.get("tissueSiteDetailId", "").lower().replace("_", " ")]
            baselines[gene] = int(round(sum(matched_tpms) / len(matched_tpms))) if matched_tpms else "N/A"
        except Exception:
            baselines[gene] = "N/A"
        time.sleep(0.2)
    print(f"\n✅ Successfully retrieved dynamic healthy baselines for {target_tissue.title()}!")
    return baselines

# =======================================================
# 4. LOCAL CSV PARSER (DepMap Data Engine)
# =======================================================
def parse_depmap_csv(csv_path, cell_lines, depmap_mapping, target_genes):
    results = {gene: {line: "N/A" for line in cell_lines} for gene in target_genes}
    print("\n📊 Extracting Clean Expression Data for HTML...")
    with open(csv_path, mode='r', encoding='utf-8') as file:
        reader = csv.reader(file)
        header = next(reader)
        gene_to_col_idx = {col.split(" ")[0]: i for i, col in enumerate(header) if col.split(" ")[0] in target_genes}
        for row in reader:
            if not row: continue
            row_id = row[0].strip()
            if row_id in depmap_mapping:
                cell_line_name = depmap_mapping[row_id]
                for gene_symbol, col_idx in gene_to_col_idx.items():
                    raw_val = row[col_idx].strip()
                    try:
                        if raw_val:
                            results[gene_symbol][cell_line_name] = int(round((2 ** float(raw_val)) - 1))
                    except (ValueError, IndexError):
                        pass
    return results

# =======================================================
# 5. MAIN EXECUTION & HTML GENERATION
# =======================================================
def main():
    print("=" * 75)
    print("🧬 100% DYNAMIC ER CHAPERONE TPM PROFILER (GROUPED)")
    print("=" * 75)
    
    raw_input_val = input("Enter ANY target tissue lineage (e.g., 'Colon', 'Pancreas', 'Liver'): ")
    target_tissue = raw_input_val.replace("\\", "").replace("/", "").strip().lower()
    
    if not target_tissue:
        print("❌ Invalid input.")
        sys.exit(1)
    
    desktop_path = os.path.expanduser("~/Desktop")
    protein_project_path = os.path.join(desktop_path, "protein_project")
    model_csv_path = os.path.join(protein_project_path, "Model.csv")
    expr_csv_path = os.path.join(protein_project_path, "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    
    # --- Execute Pipeline ---
    cell_lines, depmap_mapping = get_dynamic_cell_lines(model_csv_path, expr_csv_path, target_tissue)
    baselines = fetch_dynamic_gtex_baseline(target_tissue)
    cancer_data_master = parse_depmap_csv(expr_csv_path, cell_lines, depmap_mapping, list(GENE_NAMES.keys()))
    
    output_folder_path = os.path.join(protein_project_path, "tpm_reports")
    os.makedirs(output_folder_path, exist_ok=True)
    output_filepath = os.path.join(output_folder_path, f"{target_tissue}_chaperones_tpm_report.html")
    
    html_output = f"""
    <!DOCTYPE html>
    <html>
    <head>
        <title>{target_tissue.title()} Lineage TPM Expression Data</title>
        <style>
            body {{ font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; background-color: #f4f7f6; color: #333; margin: 20px; }}
            h1 {{ color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 10px; }}
            table {{ width: 100%; border-collapse: collapse; margin-top: 20px; box-shadow: 0 2px 15px rgba(0,0,0,0.1); background-color: #fff; }}
            th, td {{ border: 2px solid #2c3e50; text-align: center; padding: 10px; font-size: 14px; }}
            th {{ background-color: #3498db; color: white; position: sticky; top: 0; }}
            tr:nth-child(even) {{ background-color: #e8f4f8; }}
            tr:nth-child(odd) {{ background-color: #ffffff; }}
            tr:hover {{ background-color: #d1ecf1; }}
            .gene-col {{ font-weight: bold; background-color: #2c3e50 !important; color: white; text-align: left; }}
            .normal-col {{ background-color: #f3eef7 !important; }}
            .text-normal-lavender {{ color: #a881c2; font-weight: bold; font-size: 15px; }}
            .text-default {{ color: #333333; }}
            .dec-cyan {{ color: #008B8B; font-weight: 900; font-size: 19px; }}
            .dec-red {{ color: #FF0000; font-weight: 900; font-size: 19px; }}
            .inc-green {{ color: #00BA00; font-weight: 900; font-size: 19px; }}
        </style>
    </head>
    <body>
        <h1>ER Chaperones TPM Data: Normal {target_tissue.title()} vs {target_tissue.title()} Cancer Lines</h1>
        <p>Values rounded to nearest integer (Linear TPM). Normal tissue data anchored to live <b>GTEx API (Median TPM)</b> baselines. Cancer data parsed from local <b>DepMap CCLE Database</b>.<br>
           Normal tissue is <span style="color:#a881c2; font-weight:bold;">Light Lavender</span>. <br>
           Significant variations are enlarged: 
           <span style="color:#008B8B; font-weight:bold; font-size:16px;">&gt;50% Decrease (Cyan)</span>, 
           <span style="color:#FF0000; font-weight:bold; font-size:16px;">&gt;75% Decrease (Red)</span>, 
           <span style="color:#00BA00; font-weight:bold; font-size:16px;">&gt;3x Increase (Bright Green)</span>.
        </p>
        <table>
            <tr>
                <th class="gene-col">Biological Pathway / Gene</th>
                <th>Normal {target_tissue.title()} (GTEx)</th>
    """
    
    # Add Cell Line Headers
    for cell in cell_lines:
        html_output += f"<th>{cell}</th>"
    html_output += "</tr>\n"
    
    # --- HTML GROUPING ENGINE ---
    for group_name, genes in GENE_GROUPS.items():
        # Inject Sub-Header row for the biological group
        colspan = len(cell_lines) + 2
        html_output += f"<tr><td colspan='{colspan}' style='background-color: #2c3e50; color: #f1c40f; font-weight: bold; text-align: left; padding-left: 20px; font-size: 16px;'>{group_name}</td></tr>\n"
        
        for hgnc_symbol, common_name in genes.items():
            norm_val = baselines.get(hgnc_symbol, "N/A")
            cancer_data = cancer_data_master.get(hgnc_symbol, {})
            
            table_rows = f"<tr><td class='gene-col'>{common_name} ({hgnc_symbol})</td>"
            table_rows += f"<td class='normal-col'><span class='text-normal-lavender'>{norm_val}</span></td>"
            
            for cell in cell_lines:
                canc_val = cancer_data.get(cell, "N/A")
                color_class = "text-default"
                
                if isinstance(norm_val, (int, float)) and isinstance(canc_val, (int, float)):
                    if norm_val > 0:
                        if canc_val < (0.25 * norm_val): color_class = "dec-red"
                        elif canc_val < (0.5 * norm_val): color_class = "dec-cyan"
                        elif canc_val > (3.0 * norm_val): color_class = "inc-green"
                    elif norm_val == 0 and canc_val > 0:
                        color_class = "inc-green"
                
                table_rows += f"<td><span class='{color_class}'>{canc_val}</span></td>"
                
            table_rows += "</tr>\n"
            html_output += table_rows

    html_output += """
        </table>
    </body>
    </html>
    """
    
    with open(output_filepath, "w", encoding="utf-8") as f:
        f.write(html_output)
        
    print("\n" + "=" * 75)
    print(f"🎉 Grouped Dynamic Dashboard Generated!")
    print(f"📄 Dashboard Path: {output_filepath}")

if __name__ == "__main__":
    main()
