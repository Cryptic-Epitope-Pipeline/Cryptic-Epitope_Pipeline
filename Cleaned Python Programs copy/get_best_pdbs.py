import os
import requests
import json
import urllib3
from Bio.PDB import PDBList

# Bypass firewall warnings
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

def get_best_pdb_for_gene(gene_symbol):
    """
    Uses the RCSB REST Search API to find the best resolution structure for a human gene.
    """
    search_url = "https://search.rcsb.org/rcsbsearch/v2/query"
    search_payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.rcsb_gene_name.value",
                        "operator": "exact_match",
                        "value": gene_symbol
                    }
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.taxonomy_lineage.id",
                        "operator": "exact_match",
                        "value": "9606"  # Human
                    }
                }
            ]
        },
        "return_type": "entry",
        "request_options": {
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]
        }
    }

    try:
        search_res = requests.post(search_url, json=search_payload, verify=False, timeout=10)
        if search_res.status_code == 204:
            return None
        search_res.raise_for_status()
        data = search_res.json()
        if "result_set" not in data or len(data["result_set"]) == 0:
            return None
        best_pdb_id = data["result_set"][0]["identifier"]
    except Exception as e:
        print(f"  ❌ Error searching {gene_symbol}: {e}")
        return None

    data_url = f"https://data.rcsb.org/rest/v1/core/entry/{best_pdb_id}"
    try:
        data_res = requests.get(data_url, verify=False, timeout=10)
        data_res.raise_for_status()
        entry_data = data_res.json()
        res_val = entry_data.get("rcsb_entry_info", {}).get("resolution_combined", ["Unknown"])[0]
        method = entry_data.get("exptl", [{}])[0].get("method", "UNKNOWN")
        return {
            "pdb_id": best_pdb_id,
            "resolution": res_val,
            "method": method
        }
    except Exception:
        return {"pdb_id": best_pdb_id, "resolution": "Unknown", "method": "Unknown"}


def main():
    print("🔬 Initializing All-in-One PDB Search & Download Pipeline...\n")
    
    gene_list = [
        "EGFR", "ERBB2", "ERBB3", "FGFR1", "FGFR2", "INSR", "KDR", "NTRK1", 
        "CD4", "CD28", "CD80", "CD86", "CTLA4", "IFNAR2", "IL6R", "PDCD1", 
        "TNFRSF1A", "ADRB2", "CXCR4", "FZD4", "GPR54", "PTH1R", "MUC1", "PVR", 
        "CDH1", "CDH2", "ICAM1", "ITGA2B", "ITGB3", "JAM3", "PVRL1", "ABCA1", 
        "ABCG2", "AQP1", "CACNA1S", "KCNH2", "SCN5A", "SLC1A5", "SLC2A1", "ACE", 
        "ENPP1", "GGT1", "MMP9", "MMP14", "PLD1", "ACE2", "CD63", "FAS", 
        "PCNA", "ROBO1", "TFRC", "AGER", "CLDN1", "FAP", "GPC3", "NOTCH1", 
        "ROR1", "SORT1", "CD118", "CD210", "MOP", "BL-CAM", "IAP", "MB1", 
        "CD32", "CD16", "MU", "HTT", "DPPIV", "BA2", "MCDR2"
    ]
    
    # Define folder for saving files (using Absolute Paths to prevent errors)
    base_dir = os.path.abspath(os.getcwd())
    download_folder = os.path.join(base_dir, "pdb_structures")
    if not os.path.exists(download_folder):
        os.makedirs(download_folder)
        print(f"📁 Created folder: {download_folder}")

    # Initialize the Biopython downloader
    pdbl = PDBList()
    best_structures = []
    
    print(f"🚀 Processing {len(gene_list)} genes. Searching and downloading...")

    for gene in gene_list:
        print(f"\n🔍 Gene: {gene}")
        best_hit = get_best_pdb_for_gene(gene)
        
        if best_hit:
            pdb_id = best_hit['pdb_id']
            print(f"  ✅ Found best PDB: {pdb_id} (Resolution: {best_hit['resolution']} Å)")
            
            # Download the PDB file directly into the folder
            try:
                print(f"  📥 Downloading {pdb_id} to folder...")
                pdbl.retrieve_pdb_file(pdb_id, pdir=download_folder, file_format='pdb')
                best_structures.append({
                    "Gene": gene,
                    "PDB": pdb_id,
                    "Resolution": best_hit['resolution']
                })
            except Exception as e:
                print(f"  ❌ Download failed for {pdb_id}: {e}")
        else:
            print(f"  ❌ No high-resolution structures found.")
            
    # Summary table
    print("\n📊 Final Pipeline Summary:")
    print("-" * 45)
    print(f"{'Gene':<10} | {'Downloaded PDB':<12} | {'Resolution (Å)'}")
    print("-" * 45)
    for item in best_structures:
         print(f"{item['Gene']:<10} | {item['PDB']:<12} | {item['Resolution']}")
    print("-" * 45)
    print(f"\n🎉 Process Complete! Files are ready in '{download_folder}'.")

if __name__ == "__main__":
    main()
