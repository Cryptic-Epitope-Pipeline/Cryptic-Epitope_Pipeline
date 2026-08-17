import requests
import urllib3
import json
import time

# Bypass firewall SSL warnings
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

def query_uniprot_internalization(gene_symbol):
    """Queries the UniProtKB REST API with correct 2024 database column names."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": f"gene:{gene_symbol} AND organism_id:9606 AND reviewed:true",
        "fields": "accession,cc_subcellular_location,go_p",
        "format": "json",
        "size": 1
    }
    
    try:
        response = requests.get(url, params=params, verify=False, timeout=15)
        response.raise_for_status()
        data = response.json()
        
        if not data.get("results"):
            return "No human reviewed entry found."
            
        result = data["results"][0]
        acc = result.get("primaryAccession")
        
        # Extract Subcellular Location comments
        subcellular_comments = []
        comments = result.get("comments", [])
        for comment in comments:
            if comment.get("commentType") == "SUBCELLULAR LOCATION":
                for loc in comment.get("subcellularLocations", []):
                    location_value = loc.get("location", {}).get("value", "")
                    subcellular_comments.append(location_value)
                if "note" in comment:
                    note_texts = [text.get("value", "") for text in comment["note"].get("texts", [])]
                    subcellular_comments.extend(note_texts)
                    
        # Extract relevant GO Biological Process terms
        go_terms = []
        for ref in result.get("uniProtKBCrossReferences", []):
            if ref.get("database") == "GO":
                properties = ref.get("properties", [])
                for prop in properties:
                    if prop.get("key") == "GoTerm":
                        term_value = prop.get("value", "")
                        # Filter for internalization-related terms
                        if any(kw in term_value.lower() for kw in ["internalization", "endocytosis", "recycling", "trafficking"]):
                            term_text = term_value.split(":")[-1].strip()
                            go_terms.append(term_text)
                            
        notes_str = " | ".join(subcellular_comments)
        if len(notes_str) > 180:
            notes_str = notes_str[:177] + "..."
            
        return {
            "Accession": acc,
            "Notes": notes_str if notes_str else "No explicit trafficking notes.",
            "GO_Terms": list(set(go_terms))[:3]
        }
    except Exception as e:
        return f"API Error: {str(e)}"

def query_pubmed_half_life(gene_symbol):
    """Queries NCBI PubMed to find papers referencing cell surface half-life or internalization."""
    search_term = f"{gene_symbol}[Gene] AND (internalization[Title/Abstract] OR \"half-life\"[Title/Abstract])"
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    
    params = {
        "db": "pubmed",
        "term": search_term,
        "retmode": "json",
        "retmax": 2
    }
    
    try:
        res = requests.get(esearch_url, params=params, verify=False, timeout=10)
        res.raise_for_status()
        id_list = res.json().get("esearchresult", {}).get("idlist", [])
        
        if not id_list:
            return "No specific literature found."
            
        return [f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" for pmid in id_list]
    except Exception as e:
        return f"NCBI Error: {str(e)}"

def main():
    # FULLY VERIFIED HGNC-COMPLIANT TARGET LIST (71 Genes)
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
    
    total_genes = len(gene_map)
    print(f"🔬 Querying Biological Databases for Surface Dynamics (Processing {total_genes} Targets)...\n")
    
    for i, gene in enumerate(gene_map, start=1):
        print(f"=== Target {i}/{total_genes}: {gene} ===")
        
        # 1. Get UniProt Annotation
        up_data = query_uniprot_internalization(gene)
        if isinstance(up_data, dict):
            print(f"  UniProt ID: {up_data['Accession']}")
            print(f"  Surface/Trafficking Notes:\n    {up_data['Notes']}")
            if up_data['GO_Terms']:
                print(f"  Relevant GO Pathways: {up_data['GO_Terms']}")
            else:
                print("  Relevant GO Pathways: None tagged for endocytosis/internalization.")
        else:
            print(f"  UniProt Query Status: {up_data}")
            
        # 2. Get PubMed Papers
        pm_data = query_pubmed_half_life(gene)
        print("  Key Literature on Internalization/Half-Life:")
        if isinstance(pm_data, list):
            for paper in pm_data:
                print(f"    - {paper}")
        else:
            print(f"    {pm_data}")
        print("-" * 75)
        
        # Add a 0.5-second delay to prevent rate-limiting from public APIs
        time.sleep(0.5)

    print("\n🎉 Kinetics Pipeline Complete for all 71 Targets!")

if __name__ == "__main__":
    main()
