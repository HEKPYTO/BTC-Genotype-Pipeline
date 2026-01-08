import pandas as pd

input_file = "limma_mapped_genes.csv"
df = pd.read_csv(input_file).fillna("")

with_symbol = df[df['GeneSymbol'] != ""]

no_symbol = df[df['GeneSymbol'] == ""]

with_symbol.to_csv("limma_with_gene_symbol.csv", index=False)
no_symbol.to_csv("limma_no_gene_symbol.csv", index=False)

print(f"Split complete:")
print(f"- SNPs with Symbol:    {len(with_symbol):,}")
print(f"- SNPs without Symbol: {len(no_symbol):,}")