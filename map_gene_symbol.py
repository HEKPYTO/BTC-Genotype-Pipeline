import pandas as pd
import numpy as np
import re

gtf_file = "gencode.v49.annotation.gtf"
csv_file = "limma_output.csv"
output_file = "limma_mapped_genes.csv"

print("Parsing GENCODE GTF...")
genes = []
with open(gtf_file, "r") as f:
    for line in f:
        if line.startswith("#"): continue
        parts = line.split("\t")
        if parts[2] != "gene": continue
        
        chrom = parts[0].replace("chr", "")
        start = int(parts[3])
        end = int(parts[4])
        attr = parts[8]
        
        try:
            gene_id = re.search(r'gene_id "(.*?)";', attr).group(1)
            name_match = re.search(r'gene_name "(.*?)";', attr)
            gene_name = name_match.group(1) if name_match else ""
            genes.append([chrom, start, end, gene_id, gene_name])
        except AttributeError:
            continue

gene_ref = pd.DataFrame(genes, columns=['CHROM', 'GStart', 'GEnd', 'GeneID', 'GeneSymbol'])

df = pd.read_csv(csv_file)
df['CHROM'] = df['CHROM'].astype(str)

mapped_list = []
print("Mapping SNPs...")
for chrom in df['CHROM'].unique():
    snp_sub = df[df['CHROM'] == chrom].sort_values('POS')
    gene_sub = gene_ref[gene_ref['CHROM'] == chrom].sort_values('GStart')
    
    if gene_sub.empty:
        snp_sub['GeneID'], snp_sub['GeneSymbol'] = "", ""
        mapped_list.append(snp_sub)
        continue

    matched = pd.merge_asof(
        snp_sub, 
        gene_sub, 
        left_on='POS', 
        right_on='GStart', 
        direction='backward'
    )
    
    mask = (matched['POS'] > matched['GEnd']) | (matched['GeneID'].isna())
    matched.loc[mask, ['GeneID', 'GeneSymbol']] = ""
    mapped_list.append(matched)

final_df = pd.concat(mapped_list)

if 'CHROM_x' in final_df.columns:
    final_df['CHROM'] = final_df['CHROM_x']
    final_df = final_df.drop(columns=['CHROM_x', 'CHROM_y'], errors='ignore')

final_df = final_df.drop(columns=['GStart', 'GEnd'], errors='ignore')
final_df = final_df.fillna("")

final_df.to_csv(output_file, index=False)
print(f"Success! Saved to {output_file}")

print("\n" + "="*40)
print("MAPPING STATISTICS")
print("="*40)

total_snps = len(final_df)
mapped_snps = len(final_df[final_df['GeneID'] != ""])
symbol_snps = len(final_df[final_df['GeneSymbol'] != ""])
intergenic_snps = len(final_df[final_df['GeneID'] == ""])

print(f"Total SNPs processed:  {total_snps:,}")
print(f"Mapped to Gene IDs:    {mapped_snps:,} ({(mapped_snps/total_snps)*100:.2f}%)")
print(f"With Gene Symbols:     {symbol_snps:,} ({(symbol_snps/total_snps)*100:.2f}%)")
print(f"Intergenic (No Gene):  {intergenic_snps:,} ({(intergenic_snps/total_snps)*100:.2f}%)")

print("-" * 40)
sig_snps = final_df[final_df['adj.P.Val'] < 0.05]
print(f"Significant SNPs (adj.P < 0.05): {len(sig_snps)}")
print(f"Significant & Mapped to Symbol:  {len(sig_snps[sig_snps['GeneSymbol'] != ''])}")

if not sig_snps.empty:
    print("\nTop 5 Significant Hits:")
    print(sig_snps.head(5)[['ID', 'CHROM', 'POS', 'GeneSymbol', 'adj.P.Val']])
print("="*40)