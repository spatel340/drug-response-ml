#!/usr/bin/env python3
import os, glob
import pyarrow.parquet as pq

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PRISM = os.path.join(PROJECT, "data/processed/prism")
MODEL = os.path.join(PROJECT, "data/processed/Model.csv.parquet")

model_cols = set(pq.read_schema(MODEL).names)
print("Model.csv columns that might be joinable (subset):")
for c in ["ModelID","CCLEName","CellLineName","StrippedCellLineName","COSMICID","SangerModelID"]:
    if c in model_cols:
        print(" ", c)

print("\nPRISM files + potential join keys:")
for p in sorted(glob.glob(os.path.join(PRISM, "*.parquet")), key=os.path.getsize, reverse=True)[:20]:
    cols = pq.read_schema(p).names
    hits = [c for c in cols if c in model_cols] + [c for c in cols if c.lower() in {"ccle_name","cell_line","cell_line_name","depmap_id","model_id","modelid"}]
    if hits:
        print(f"{os.path.getsize(p)/1024**3:6.2f} GB  {os.path.basename(p)}")
        print("   keys:", sorted(set(hits))[:30])
