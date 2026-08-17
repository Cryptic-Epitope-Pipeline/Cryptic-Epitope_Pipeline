import os
import time
import requests
import urllib3
import xlsxwriter

# Bypass firewall SSL warnings
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# Standardize headers so firewalls don't block the script
HEADERS = {
    "Content-Type": "application/json",
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"
}

def get_gtex_gencode_id(gene_symbol):
    url = "https://gtexportal.org/api/v2/reference/gene"
    params = {"geneId": gene_symbol, "datasetId": "gtex_v8"}
    for attempt in range(3):
        try:
            res = requests.get(url, params=params, headers=HEADERS, verify=False, timeout=10)
            if res.status_code == 429:
                time.sleep(1)
                continue
            res.raise_for_status()
            data = res.json().get("data", [])
            if data: return data[0].get("gencodeId")
            return None
        except Exception:
            time.sleep(0.5)
    return None

def get_expressing_tissues_gtex(gencode_id):
    """Fetches all median tissue expressions for a gene."""
    url = "https://gtexportal.org/api/v2/expression/medianGeneExpression"
    params = {"datasetId": "gtex_v8", "gencodeId": gencode_id}
    try:
        res = requests.get(url, params=params, headers=HEADERS, verify=False, timeout=15)
        res.raise_for_status()
        data = res.json().get("data", [])
        if not data: return []
            
        tissues = []
        for item in data:
            tissue_name = item.get("tissueSiteDetailId", "Unknown").replace("_", " ")
            tpm_val = item.get("median", 0.0)
            if tpm_val > 0:
                tissues.append((tissue_name, int(round(tpm_val))))
                
        # Sort tissues by expression level descending
        tissues.sort(key=lambda x: x[1], reverse=True)
        return tissues
    except Exception:
        return []

def estimate_receptor_density(tpm):
    if tpm > 100: return "High (>100k copies) -> DANGER"
    elif tpm > 25: return "Medium (25k-100k) -> CAUTION"
    elif tpm > 5: return "Low (5k-25k)"
    elif tpm > 1: return "Very Low (<5k)"
    else: return "Negative"

def get_ansi_color(density):
    if "DANGER" in density: return "\033[91m"   # Red
    if "CAUTION" in density: return "\033[93m"  # Yellow/Orange
    return "\033[92m"                           # Green

format_cache = {}
def get_excel_format(wb, top_thick, bottom_thick, left_thick, right_thick, bg_color):
    key = (top_thick, bottom_thick, left_thick, right_thick, bg_color)
    if key not in format_cache:
        fmt = wb.add_format({
            'top': 2 if top_thick else 1,
            'bottom': 2 if bottom_thick else 1,
            'left': 2 if left_thick else 1,
            'right': 2 if right_thick else 1,
            'valign': 'vcenter'
        })
        if bg_color:
            fmt.set_bg_color(bg_color)
        format_cache[key] = fmt
    return format_cache[key]

def main():
    print("=" * 70)
    print("🔬 INTERACTIVE 71-GENE HEALTHY TISSUE SAFETY PROFILER")
    print("=" * 70)
    
    # --- STEP 1: INTERACTIVE USER FILTER ---
    print("\nHow would you like to run the Safety Profile?")
    print("  [1] Complete Scan (Top 5 highest expressing tissues per gene)")
    print("  [2] Targeted Scan (Filter by a specific tissue of interest, e.g., 'Brain', 'Liver', 'Lung')")
    
    choice = input("\nSelect Mode (1-2): ").strip()
    
    target_filter = None
    num_top_tissues = 5
    
    if choice == "2":
        target_filter = input("Enter target tissue name (case-insensitive, e.g., 'Brain' or 'Liver'): ").strip().lower()
        print(f"🎯 Tissue Filter Enabled: Scanning 71 genes for expression in '{target_filter}'...")
    else:
        print("🌍 Complete Scan Enabled: Retrieving top 5 expressing tissues per gene...")

    gene_map = [
        "EGFR", "ERBB2", "ERBB3", "FGFR1", "FGFR2", "INSR", "KDR", "NTRK1", 
        "CD4", "CD28", "CD80", "CD86", "CTLA4", "IFNAR2", "IL6R", "PDCD1", 
        "TNFRSF1A", "ADRB2", "CXCR4", "FZD4", "KISS1R", "PTH1R", "MUC1", "PVR", 
        "CDH1", "CDH2", "ICAM1", "ITGA2B", "ITGB3", "JAM3", "NECTIN1", "ABCA1", 
        "ABCG2", "AQP1", "CACNA1S", "KCNH2", "SCN5A", "SLC1A5", "SLC2A1", "ACE", 
        "ENPP1", "GGT1", "MMP9", "MMP14", "PLD1", "ACE2", "CD63", "FAS", 
        "PCNA", "ROBO1", "TFRC", "AGER", "CLDN1", "FAP", "GPC3", "NOTCH1", 
        "ROR1", "SORT1", "LIFR", "IL10RA", "OPRM1", "CD22", "ALPI", "CD79A", 
        "FCGR2A", "FCGR3A", "HTT", "DPP4", "BST2", "PROM1"
    ]
    
    final_results = []
    print(f"\n📡 Querying GTEx database... This will take a moment.\n")
    
    for idx, gene in enumerate(gene_map, start=1):
        gencode_id = get_gtex_gencode_id(gene)
        if gencode_id:
            all_tissues = get_expressing_tissues_gtex(gencode_id)
            if not all_tissues:
                print(f"[{idx}/{len(gene_map)}] ⚠️ Found ID for {gene}, but no expression data.")
                continue
                
            # Filter Logic
            if target_filter:
                # Find any tissues matching the user keyword (e.g., 'Brain - Cortex' contains 'brain')
                matched_tissues = [(t, val) for t, val in all_tissues if target_filter in t.lower()]
                if matched_tissues:
                    print(f"[{idx}/{len(gene_map)}] ✅ Processed {gene} (Found {len(matched_tissues)} matching tissue regions).")
                    for rank, (tissue, tpm) in enumerate(matched_tissues, start=1):
                        final_results.append({
                            "Gene": gene,
                            "Rank": rank,
                            "Tissue": tissue,
                            "TPM": tpm,
                            "Density": estimate_receptor_density(tpm)
                        })
                else:
                    print(f"[{idx}/{len(gene_map)}] ℹ️ {gene} has no expression in tissues matching '{target_filter}'.")
            else:
                # Default behavior: Grab top 5
                top_tissues = all_tissues[:num_top_tissues]
                print(f"[{idx}/{len(gene_map)}] ✅ Processed {gene} successfully.")
                for rank, (tissue, tpm) in enumerate(top_tissues, start=1):
                    final_results.append({
                        "Gene": gene,
                        "Rank": rank,
                        "Tissue": tissue,
                        "TPM": tpm,
                        "Density": estimate_receptor_density(tpm)
                    })
        else:
            print(f"[{idx}/{len(gene_map)}] ❌ Gene {gene} could not be found in GTEx reference.")
        time.sleep(0.2)

    if not final_results:
        print(f"\n❌ Finished. No results generated. Check if the tissue keyword '{target_filter}' was spelled correctly.")
        return

    final_results.sort(key=lambda x: (x['Gene'], x['Rank']))

    # --- OUTPUT 1: TERMINAL PRINT ---
    print(f"\n{'Gene':<10} | {'#':<2} | {'Tissue Region':<25} | {'TPM':<5} | {'Est. Surface Density'}")
    print("-" * 85)
    for r in final_results:
        tissue_display = r['Tissue'][:23] + ".." if len(r['Tissue']) > 25 else r['Tissue']
        c = get_ansi_color(r['Density'])
        reset = "\033[0m"
        print(f"{r['Gene']:<10} | {r['Rank']:<2} | {tissue_display:<25} | {r['TPM']:<5} | {c}{r['Density']}{reset}")
    print("-" * 85)

    # --- OUTPUT 2: DYNAMIC EXCEL WRITE ---
    output_folder = "safety_profiles_output"
    os.makedirs(output_folder, exist_ok=True)
    
    # Customize the Excel filename based on the user's targeted tissue
    file_suffix = f"_{target_filter.replace(' ', '_')}" if target_filter else ""
    output_file = os.path.join(output_folder, f"gtex_safety_profile{file_suffix}.xlsx")
    
    try:
        workbook = xlsxwriter.Workbook(output_file)
        worksheet = workbook.add_worksheet("Safety Profile")
        
        worksheet.set_column('A:A', 12)
        worksheet.set_column('B:B', 6)
        worksheet.set_column('C:C', 30)
        worksheet.set_column('D:D', 8)
        worksheet.set_column('E:E', 35)
        
        header_fmt = workbook.add_format({'bold': True, 'bottom': 2, 'bg_color': '#D3D3D3'})
        headers = ["Gene", "Rank (in Filter)", "Tissue", "TPM", "Density"]
        for col_num, header in enumerate(headers):
            worksheet.write(0, col_num, header, header_fmt)
            
        grouped_genes = {}
        for r in final_results:
            grouped_genes.setdefault(r['Gene'], []).append(r)
            
        current_row = 1
        for gene, rows in grouped_genes.items():
            num_rows = len(rows)
            for i, r in enumerate(rows):
                is_top = (i == 0)
                is_bottom = (i == num_rows - 1)
                
                bg_color = None
                if "DANGER" in r['Density']: bg_color = '#FFC7CE'
                elif "CAUTION" in r['Density']: bg_color = '#FFEB9C'
                else: bg_color = '#C6EFCE'
                
                fmt_a = get_excel_format(workbook, is_top, is_bottom, left_thick=True, right_thick=False, bg_color=None)
                worksheet.write(current_row, 0, r['Gene'], fmt_a)
                
                fmt_inner = get_excel_format(workbook, is_top, is_bottom, left_thick=False, right_thick=False, bg_color=None)
                worksheet.write(current_row, 1, r['Rank'], fmt_inner)
                worksheet.write(current_row, 2, r['Tissue'], fmt_inner)
                worksheet.write(current_row, 3, r['TPM'], fmt_inner)
                
                fmt_e = get_excel_format(workbook, is_top, is_bottom, left_thick=False, right_thick=True, bg_color=bg_color)
                worksheet.write(current_row, 4, r['Density'], fmt_e)
                current_row += 1
                
        workbook.close()
        print(f"\n🎉 Safety Profile Complete!")
        print(f"💾 Custom Excel saved to: {output_file}\n")
    except Exception as e:
        print(f"\n❌ Error saving Excel file: {e}\n")

if __name__ == "__main__":
    main()
