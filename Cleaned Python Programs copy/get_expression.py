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

def resolve_gene_symbol(gene_query):
    """
    Uses mygene.info API to find the official gene symbol for a given query (alias, common name, etc.).
    Returns the best match or None if not found.
    """
    url = "https://mygene.info/v3/query"
    # Query for the symbol, looking for human genes, and ask for the official symbol field in the return
    params = {"q": gene_query, "species": "human", "fields": "symbol"}
    try:
        res = requests.get(url, params=params, headers=HEADERS, timeout=10)
        res.raise_for_status()
        data = res.json()
        # 'hits' contains the search results, sorted by relevance. We take the top hit.
        if data.get("hits"):
            official_symbol = data["hits"][0].get("symbol")
            return official_symbol
    except Exception:
        # If the API fails for any reason, we can't resolve the name.
        return None
    return None

def get_gtex_gencode_id(gene_symbol):
    """Fetches the specific gencodeId used by GTEx, which is needed for expression lookups."""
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

def get_top_expressing_tissues_gtex(gencode_id, num_tissues=5):
    """Fetches and ranks the top expressing tissues for a given gencodeId from GTEx."""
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
                # Round TPM to the nearest whole number
                tissues.append((tissue_name, int(round(tpm_val))))
                
        tissues.sort(key=lambda x: x[1], reverse=True)
        return tissues[:num_tissues]
    except Exception:
        return []

def estimate_receptor_density(tpm):
    """Categorizes TPM expression level into a qualitative density estimate."""
    if tpm > 100: return "High (>100k copies) -> DANGER"
    elif tpm > 25: return "Medium (25k-100k) -> CAUTION"
    elif tpm > 5: return "Low (5k-25k)"
    elif tpm > 1: return "Very Low (<5k)"
    else: return "Negative"

# Helper for terminal colors
def get_ansi_color(density):
    if "DANGER" in density: return "\033[91m"   # Red
    if "CAUTION" in density: return "\033[93m"  # Orange/Yellow
    return "\033[92m"                           # Green

# Helper to cache Excel formats to avoid creating duplicate format objects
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
    print("🔬 Initializing Healthy Tissue Safety Profiler (Excel Formatted)...\n")
    
    raw_input = input("Enter a comma-separated list of gene symbols (e.g., VEGF, PGF, EGFR): ")
    
    # Process the input: split by comma, strip whitespace, and keep original for display
    user_genes = [g.strip() for g in raw_input.split(",") if g.strip()]
    
    if not user_genes:
        print("⚠️ No genes provided. Exiting program.")
        return

    final_results = []
    num_top_tissues = 5 

    print(f"\n📡 Resolving official gene symbols and fetching data from GTEx...\n")
    
    for idx, gene_query in enumerate(user_genes, start=1):
        print(f"[{idx}/{len(user_genes)}] Searching for '{gene_query}'...")
        
        # --- NEW: Resolve gene symbol ---
        official_symbol = resolve_gene_symbol(gene_query.upper())
        
        if not official_symbol:
            print(f"  ❌ Could not resolve an official symbol for '{gene_query}'. Skipping.")
            continue
        
        if official_symbol.upper() != gene_query.upper():
            print(f"  ✅ Corrected '{gene_query}' to official symbol: '{official_symbol}'")
        
        gencode_id = get_gtex_gencode_id(official_symbol)
        
        if gencode_id:
            top_tissues = get_top_expressing_tissues_gtex(gencode_id, num_tissues=num_top_tissues)
            if not top_tissues:
                print(f"  ⚠️ Found ID for {official_symbol}, but no expression data was returned.")
            else:
                print(f"  ✅ Processed {official_symbol} successfully.")
                for rank, (tissue, tpm) in enumerate(top_tissues, start=1):
                    final_results.append({
                        "Gene": official_symbol,
                        "Rank": rank,
                        "Tissue": tissue,
                        "TPM": tpm,
                        "Density": estimate_receptor_density(tpm)
                    })
        else:
            # This case is less likely now but kept for robustness
            print(f"  ❌ Gene {official_symbol} could not be found in GTEx reference, though it was resolved.")
        
        time.sleep(0.2) # Small delay to be polite to APIs

    if not final_results:
        print("\n⚠️ No data was successfully retrieved for the provided genes. Exiting.")
        return

    final_results.sort(key=lambda x: (x['Gene'], x['Rank']))

    # 1. PRINT TO TERMINAL
    print(f"\n{'Gene':<10} | {'#':<2} | {'Top Healthy Tissue':<25} | {'TPM':<5} | {'Est. Surface Density'}")
    print("-" * 85)
    for r in final_results:
        tissue_display = r['Tissue'][:23] + ".." if len(r['Tissue']) > 25 else r['Tissue']
        c = get_ansi_color(r['Density'])
        reset = "\033[0m"
        print(f"{r['Gene']:<10} | {r['Rank']:<2} | {tissue_display:<25} | {r['TPM']:<5} | {c}{r['Density']}{reset}")
    print("-" * 85)

    # 2. SAVE TO EXCEL
    output_folder = "safety_profiles_output"
    os.makedirs(output_folder, exist_ok=True)
    output_file = os.path.join(output_folder, "gtex_safety_profile.xlsx")
    
    try:
        workbook = xlsxwriter.Workbook(output_file)
        worksheet = workbook.add_worksheet("Safety Profile")
        
        # Set column widths
        worksheet.set_column('A:A', 12)
        worksheet.set_column('B:B', 6)
        worksheet.set_column('C:C', 30)
        worksheet.set_column('D:D', 8)
        worksheet.set_column('E:E', 35)
        
        # Write Header
        header_fmt = workbook.add_format({'bold': True, 'bottom': 2, 'bg_color': '#D3D3D3'})
        headers = ["Gene", "Rank", "Tissue", "TPM", "Density"]
        worksheet.write_row(0, 0, headers, header_fmt)
        
        # Group data by gene to apply borders
        grouped_genes = {}
        for r in final_results:
            grouped_genes.setdefault(r['Gene'], []).append(r)
            
        current_row = 1
        for gene, rows in grouped_genes.items():
            num_rows = len(rows)
            for i, r in enumerate(rows):
                is_top = (i == 0)
                is_bottom = (i == num_rows - 1)
                
                # Determine Background Color based on Density
                bg_color = '#C6EFCE' # Default Light Green
                if "DANGER" in r['Density']: bg_color = '#FFC7CE'    # Light Red
                elif "CAUTION" in r['Density']: bg_color = '#FFEB9C' # Light Orange
                
                # Write data with appropriate formatting
                fmt_a = get_excel_format(workbook, is_top, is_bottom, True, False, None)
                worksheet.write(current_row, 0, r['Gene'], fmt_a)
                
                fmt_inner = get_excel_format(workbook, is_top, is_bottom, False, False, None)
                worksheet.write(current_row, 1, r['Rank'], fmt_inner)
                worksheet.write(current_row, 2, r['Tissue'], fmt_inner)
                worksheet.write(current_row, 3, r['TPM'], fmt_inner)
                
                fmt_e = get_excel_format(workbook, is_top, is_bottom, False, True, bg_color)
                worksheet.write(current_row, 4, r['Density'], fmt_e)
                
                current_row += 1
                
        workbook.close()
        print(f"\n🎉 Safety Profile Complete!")
        print(f"💾 Excel File with borders and colors saved to: {output_file}\n")
    except Exception as e:
        print(f"\n❌ Error saving Excel file: {e}\n")

if __name__ == "__main__":
    main()