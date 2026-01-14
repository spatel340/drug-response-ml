#!/usr/bin/env python3
import os, sys, glob
import polars as pl
from tqdm import tqdm

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
RAW = os.path.join(PROJECT, "data/raw")
OUT = os.path.join(PROJECT, "data/processed")
os.makedirs(OUT, exist_ok=True)

# Convert only "tabular" files; skip obvious non-CSV text if needed
candidates = []
for p in glob.glob(os.path.join(RAW, "*")):
    base = os.path.basename(p).lower()
    if base.endswith((".csv", ".tsv", ".txt")):
        candidates.append(p)

if not candidates:
    print("No CSV/TSV/TXT files found in data/raw")
    sys.exit(0)

def sniff_sep(path: str) -> str:
    # crude but effective: look at first line
    with open(path, "rb") as f:
        line = f.readline().decode("utf-8", errors="ignore")
    if line.count("\t") > line.count(","):
        return "\t"
    return ","

for path in tqdm(sorted(candidates), desc="CSV->Parquet"):
    fn = os.path.basename(path)
    outp = os.path.join(OUT, fn + ".parquet")
    if os.path.exists(outp) and os.path.getsize(outp) > 0:
        continue

    sep = sniff_sep(path)
    try:
        df = pl.read_csv(
            path,
            separator=sep,
            infer_schema_length=2000,
            ignore_errors=True,
            low_memory=True,
        )
    except Exception as e:
        print(f"FAILED reading {fn}: {e}")
        continue

    # Write compressed parquet
    df.write_parquet(outp, compression="zstd")
print("Done. Parquet written to data/processed/")
