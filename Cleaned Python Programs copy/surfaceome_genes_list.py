import urllib.request
import pandas as pd
import warnings

# Suppress harmless openpyxl warnings
warnings.filterwarnings('ignore', category=UserWarning, module='openpyxl')

def download_surfaceome_data():
    xlsx_url = "https://wlab.ethz.ch/surfaceome/table_S3_surfaceome.xlsx"
    xlsx_filename = "table_S3_surfaceome.xlsx"
    output_csv = "surfaceome_genes_pipeline_input.csv"
    
    print(f"Downloading dataset from {xlsx_url}...")
    try:
        urllib.request.urlretrieve(xlsx_url, xlsx_filename)
        print("Download complete.")
    except Exception as e:
        print(f"Error downloading file: {e}")
        return

    print("Extracting gene names from 'in silico surfaceome only'...")
    try:
        # skiprows=1 bypasses the title/metadata row so the actual headers are read
        df = pd.read_excel(
            xlsx_filename, 
            sheet_name="in silico surfaceome only", 
            header=1, # This sets the second row as the header row
            engine='openpyxl'
        )
        
        # Look for the gene symbol column
        # The Wollscheid lab data typically uses 'UniProt gene' or 'Gene Symbol'
        possible_cols = [
            col for col in df.columns 
            if isinstance(col, str) and ('gene' in col.lower() or 'symbol' in col.lower())
        ]
        
        if possible_cols:
            target_col = possible_cols[0]
            print(f" -> Found gene column: '{target_col}'")
            
            # Extract gene list, clean it, and drop duplicates
            gene_list = df[[target_col]].dropna().drop_duplicates()
            
            # Sort alphabetically for a cleaner pipeline input
            gene_list = gene_list.sort_values(by=target_col)
            
            gene_list.to_csv(output_csv, index=False)
            print(f"✅ Success! Extracted {len(gene_list)} unique surfaceome genes.")
            print(f"✅ Saved to: {output_csv}")
        else:
            print("❌ Could not find the gene column. Here are the headers found:")
            print(list(df.columns))
            
    except Exception as e:
        print(f"Error processing the file: {e}")

if __name__ == "__main__":
    download_surfaceome_data()