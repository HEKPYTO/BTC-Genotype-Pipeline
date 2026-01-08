import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

df = pd.read_csv("limma_output.csv")

df['neg_log10_p'] = -np.log10(df['P.Value'] + 1e-300)

df['Group'] = 'No Difference'
df.loc[(df['logFC'] > 0.5) & (df['adj.P.Val'] < 0.05), 'Group'] = 'Up (BTC)'
df.loc[(df['logFC'] < -0.5) & (df['adj.P.Val'] < 0.05), 'Group'] = 'Down (HD)'

plt.figure(figsize=(8, 10))

sns.scatterplot(
    data=df, 
    x='logFC', 
    y='neg_log10_p', 
    hue='Group', 
    palette={'Up (BTC)': '#f8766d', 'Down (HD)': '#7cae00', 'No Difference': 'grey'},
    alpha=0.5, 
    edgecolor=None, 
    s=15
)

plt.axhline(-np.log10(0.05), color='black', linestyle='--', alpha=0.3)
plt.axvline(0.5, color='black', linestyle='--', alpha=0.3)
plt.axvline(-0.5, color='black', linestyle='--', alpha=0.3)

top_snp = df.iloc[0]
plt.text(
    top_snp['logFC'], 
    top_snp['neg_log10_p'], 
    f"  {top_snp['ID']}", 
    fontsize=10, 
    fontweight='bold'
)

plt.title('Volcano Plot: BTC vs Healthy Donors')
plt.xlabel('log2(Fold Change)')
plt.ylabel('-log10(P-Value)')
plt.legend(title='SNP Status', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.grid(axis='both', alpha=0.2)

plt.tight_layout()
plt.savefig('volcano_plot_fixed.png', dpi=300)
plt.show()