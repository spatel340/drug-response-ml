#!/usr/bin/env python3
import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
MET = os.path.join(PROJECT, "results/tables/prism_compound_metrics.csv")
TOP = os.path.join(PROJECT, "results/tables/top_compounds.csv")
BIO = os.path.join(PROJECT, "results/tables/gene_biomarkers_top_compounds.csv")
OUT = os.path.join(PROJECT, "results/figures")
os.makedirs(OUT, exist_ok=True)

sns.set(style="whitegrid")

m = pd.read_csv(MET)
t = pd.read_csv(TOP)

# 1) Pearson distribution
plt.figure(figsize=(7,4))
sns.histplot(m["pearson"].dropna(), bins=40, kde=True)
plt.title("PRISM Repurposing: per-compound CV Pearson (PC features)")
plt.xlabel("Pearson correlation")
plt.ylabel("Count")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "pearson_distribution.png"), dpi=200)
plt.close()

# 2) Top compounds
plt.figure(figsize=(9,6))
top25 = t.head(25).copy()
sns.barplot(data=top25, y="compound_id", x="pearson", orient="h")
plt.title("Top 25 compounds by CV Pearson (PC features)")
plt.xlabel("Pearson correlation")
plt.ylabel("Compound (BRD id)")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "top25_compounds.png"), dpi=200)
plt.close()

# 3) Best compound gene coefficients (if available)
if os.path.exists(BIO):
    b = pd.read_csv(BIO)
    if not b.empty:
        best = t.iloc[0]["compound_id"]
        sub = b[b["compound_id"] == best].copy()
        if not sub.empty:
            # Take strongest abs coefficients
            sub["abscoef"] = sub["coef"].abs()
            sub = sub.sort_values("abscoef", ascending=False).head(30)
            plt.figure(figsize=(8,6))
            sns.barplot(data=sub, y="gene", x="coef", orient="h")
            plt.title(f"Top gene biomarkers (ElasticNet) for {best}")
            plt.xlabel("ElasticNet coefficient")
            plt.ylabel("Gene")
            plt.tight_layout()
            plt.savefig(os.path.join(OUT, f"best_compound_{best}_topgenes.png"), dpi=200)
            plt.close()

print("Wrote figures to:", OUT)
