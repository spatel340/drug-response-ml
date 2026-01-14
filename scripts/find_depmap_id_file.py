#!/usr/bin/env python3
import os, glob
import pyarrow.parquet as pq

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PROCESSED = os.path.join(PROJECT, "data/processed")

hits = []
for p in sorted(glob.glob(os.path.join(PROCESSED, "*.parquet")), key=os.path.getsize, reverse=True):
    try:
        cols = [c.lower() for c in pq.read_schema(p).names]
    except Exception:
        continue
    if "depmap_id" in cols or "depmapid" in cols:
        hits.append((os.path.getsize(p), os.path.basename(p), cols))

if not hits:
    print("NO FILES CONTAIN depmap_id.")
else:
    for sz, bn, cols in hits[:30]:
        print(f"{sz/1024**3:7.2f} GB  {bn}")
