import pandas as pd
import numpy as np

vcf_file = "GSE211627_merged_BTC_HD.vcf"
header_line = 0

with open(vcf_file, 'r') as f:
    for i, line in enumerate(f):
        if line.startswith("#CHROM"):
            header_line = i
            break

df = pd.read_csv(vcf_file, sep='\t', skiprows=header_line, low_memory=False)
df.rename(columns={'#CHROM': 'CHROM'}, inplace=True)

def simplify_genotype(val):
    if pd.isna(val) or val.startswith('./.'):
        return np.nan
    gt = val.split(':')[0]
    if gt == '0/0': return 0
    if gt in ['0/1', '1/0', '0|1', '1|0']: return 1
    if gt in ['1/1', '1|1']: return 2
    return np.nan

sample_cols = [col for col in df.columns if 'BTC' in col or 'HD' in col]
clean_df = df[['CHROM', 'POS', 'ID', 'REF', 'ALT']].copy()

for col in sample_cols:
    clean_df[col] = df[col].apply(simplify_genotype)

clean_df.to_csv("GSE211627_numeric_genotypes.csv", index=False)