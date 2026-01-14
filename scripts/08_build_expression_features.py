#!/usr/bin/env python3
import os
import polars as pl

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
INP = os.path.join(PROJECT, "data/processed/OmicsExpressionTPMLogp1HumanAllGenes.csv.parquet")
OUT_TOP = os.path.join(PROJECT, "data/processed/features_expr_topvar.parquet")
OUT_PCA = os.path.join(PROJECT, "data/processed/features_expr_pca.parquet")

TOP_N_GENES = int(os.environ.get("TOP_N_GENES", "10000"))  # Large default
N_PCS = int(os.environ.get("N_PCS", "200"))                # Deep baseline default

df = pl.read_parquet(INP)

if "ModelID" not in df.columns:
    raise SystemExit(f"Expected ModelID column in {INP}, found: {df.columns[:20]}")

# Identify numeric feature columns only
schema = df.schema
numeric_cols = []
non_numeric = []
for c, dt in schema.items():
    if c == "ModelID":
        continue
    if dt.is_numeric():
        numeric_cols.append(c)
    else:
        non_numeric.append((c, str(dt)))

print("Loaded expression table:", df.shape)
print("Total columns (excluding ModelID):", df.width - 1)
print("Numeric columns:", len(numeric_cols))
if non_numeric:
    print("Non-numeric columns (first 15):", non_numeric[:15])

if len(numeric_cols) == 0:
    raise SystemExit("No numeric gene columns found; cannot compute variance/PCA.")

# Compute variance per gene using E[x^2] - (E[x])^2 (numeric only)
means = df.select([pl.col(c).mean().alias(c) for c in numeric_cols]).row(0)
means2 = df.select([(pl.col(c) * pl.col(c)).mean().alias(c) for c in numeric_cols]).row(0)

var_pairs = []
for c, m, m2 in zip(numeric_cols, means, means2):
    # handle None just in case
    if m is None or m2 is None:
        continue
    v = float(m2) - float(m) * float(m)
    var_pairs.append((c, v))

var_pairs.sort(key=lambda x: x[1], reverse=True)
top_genes = [g for g, _ in var_pairs[:TOP_N_GENES]]

print(f"Selecting top variable numeric columns: {len(top_genes)}")

df_top = df.select(["ModelID"] + top_genes)
df_top.write_parquet(OUT_TOP, compression="zstd")
print("Wrote:", OUT_TOP, df_top.shape)

# PCA step (uses RAM): keep PCs moderate
import numpy as np
from sklearn.decomposition import PCA

X = df_top.drop("ModelID").to_numpy()
# mean-center
X = X - X.mean(axis=0, keepdims=True)

pca = PCA(n_components=min(N_PCS, X.shape[1]), svd_solver="randomized", random_state=0)
Z = pca.fit_transform(X)

out = pl.DataFrame({"ModelID": df_top["ModelID"]})
for i in range(Z.shape[1]):
    out = out.with_columns(pl.Series(f"PC{i+1}", Z[:, i]))

out.write_parquet(OUT_PCA, compression="zstd")
print("Wrote:", OUT_PCA, out.shape)

ev = pca.explained_variance_ratio_
print("Explained variance (first 10 PCs):", ev[:10])
