#!/usr/bin/env python3
import os, glob

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PROCESSED = os.path.join(PROJECT, "data/processed")

files = sorted(glob.glob(os.path.join(PROCESSED, "*.parquet")), key=os.path.getsize, reverse=True)

def tag(fn: str):
    f = fn.lower()
    if "omicsexpression" in f or "expression" in f: return "expression"
    if "cnv" in f or "copy" in f: return "cnv"
    if "mutation" in f or "maf" in f: return "mutations"
    if "drug" in f or "prism" in f or "gdsc" in f or "ctrp" in f or "sensitivity" in f: return "drug_response"
    if "sample" in f or "model" in f or "metadata" in f: return "metadata"
    return "other"

print("Top processed files by size:")
for p in files[:40]:
    print(f"{os.path.getsize(p)/1024**3:7.2f} GB  {tag(p):12s}  {os.path.basename(p)}")
