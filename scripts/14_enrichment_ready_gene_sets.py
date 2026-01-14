#!/usr/bin/env python3
import os
import pandas as pd

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
INP = os.path.join(PROJECT, "results/tables/gene_biomarkers_top_compounds.csv")
OUT = os.path.join(PROJECT, "results/enrichment")
os.makedirs(OUT, exist_ok=True)

df = pd.read_csv(INP)
if df.empty:
    raise SystemExit("gene_biomarkers_top_compounds.csv is empty. Run script 13 first.")

for cid in sorted(df["compound_id"].unique()):
    sub = df[df["compound_id"] == cid]
    for direction in ["positive", "negative"]:
        genes = sub[sub["direction"] == direction].sort_values("coef", ascending=(direction=="negative"))["gene"].tolist()
        genes = [g for g in genes if isinstance(g, str) and g.strip()]
        outp = os.path.join(OUT, f"{cid}_{direction}_genes.txt")
        with open(outp, "w") as f:
            for g in genes:
                f.write(g + "\n")

print("Wrote enrichment gene sets to:", OUT)
