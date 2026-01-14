#!/usr/bin/env python3
import os, glob
import pyarrow.parquet as pq

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PROCESSED = os.path.join(PROJECT, "data/processed")

KEY_CANDIDATES = [
    "ModelID", "modelid",
    "CCLEName", "ccle_name", "CCLE_Name",
    "CellLineName", "cell_line_name",
    "StrippedCellLineName", "stripped_cell_line_name",
    "DepMap_ID", "depmap_id", "DepMapID", "depmapid",
    "COSMICID", "cosmicid",
    "SangerModelID", "sangermodelid",
]

def classify(fn: str) -> str:
    f = fn.lower()
    if "omicsexpression" in f or "expression" in f: return "expression"
    if "cnv" in f or "copy" in f: return "cnv"
    if "mutation" in f or "maf" in f: return "mutations"
    if "drug" in f or "prism" in f or "gdsc" in f or "ctrp" in f or "sensitivity" in f: return "drug_response"
    if "model" in f or "metadata" in f or "annotation" in f: return "metadata"
    return "other"

files = sorted(glob.glob(os.path.join(PROCESSED, "*.parquet")), key=os.path.getsize, reverse=True)
if not files:
    raise SystemExit("No parquet files found in data/processed. Finish CSV->Parquet conversion first.")

print("Scanning parquet schemas for join keys...\n")
for p in files[:60]:  # top 60 biggest should cover all main tables
    bn = os.path.basename(p)
    try:
        cols = pq.read_schema(p).names
    except Exception as e:
        print(f"SKIP {bn}: schema read failed: {e}")
        continue

    cols_set = set(cols)
    found = [k for k in KEY_CANDIDATES if k in cols_set]
    found_ci = []
    cols_lower = {c.lower(): c for c in cols}
    for k in KEY_CANDIDATES:
        if k.lower() in cols_lower and cols_lower[k.lower()] not in found:
            found_ci.append(cols_lower[k.lower()])

    found_all = sorted(set(found + found_ci))
    if found_all:
        print(f"{os.path.getsize(p)/1024**3:7.2f} GB  {classify(bn):12s}  {bn}")
        print("   keys:", ", ".join(found_all))
