#!/usr/bin/env python3
import os, glob
import polars as pl

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PROCESSED = os.path.join(PROJECT, "data/processed")
OUT = os.path.join(PROJECT, "data/processed/id_map.parquet")

# Heuristic: pick the biggest "sample_info" / "Model" / "metadata" file
cands = []
for p in glob.glob(os.path.join(PROCESSED, "*.parquet")):
    bn = os.path.basename(p).lower()
    if any(k in bn for k in ["sample_info", "model", "metadata", "annotation"]):
        cands.append((os.path.getsize(p), p))

if not cands:
    raise SystemExit("Could not find sample_info/model/metadata parquet. Check filenames in data/processed/")

cands.sort(reverse=True)
src = cands[0][1]
print("Using metadata file:", os.path.basename(src))

df = pl.read_parquet(src)

# Try to extract common ID columns
possible = ["DepMap_ID","depmap_id","ModelID","model_id","CCLE_Name","ccle_name","stripped_cell_line_name","cell_line_name"]
cols = [c for c in df.columns if c in possible]

# Also keep any columns that include these tokens
for c in df.columns:
    lc = c.lower()
    if any(t in lc for t in ["depmap", "ccle", "model", "cell_line", "lineage", "primary_disease"]):
        if c not in cols:
            cols.append(c)

idmap = df.select([c for c in cols if c in df.columns]).unique()

# Must have DepMap_ID somewhere
if not any(c.lower()=="depmap_id" for c in idmap.columns):
    raise SystemExit(f"Metadata file lacks DepMap_ID column. Columns were: {df.columns[:50]}")

idmap.write_parquet(OUT, compression="zstd")
print("Wrote:", OUT)
print("Columns:", idmap.columns)
print("Rows:", idmap.height)
