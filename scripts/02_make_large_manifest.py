#!/usr/bin/env python3
import csv, os, re
from datetime import datetime
from collections import defaultdict

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
INCSV   = os.path.join(PROJECT, "data/cache/depmap_portal_files.csv")
OUTCSV  = os.path.join(PROJECT, "data/cache/manifest_large.csv")

# High-value "large" targets (multi-omics + drug sensitivity)
PATTERNS = {
    "expression_allgenes": [
        r"OmicsExpression.*All.*Genes",
        r"AllGenes.*Expression",
        r"expression.*all.*genes",
    ],
    "expression_any": [
        r"OmicsExpression",
        r"CCLE.*expression",
        r"expression",  # fallback; we'll de-dupe later
    ],
    "cnv": [
        r"CNV",
        r"copy.*number",
        r"log_copy_number",
        r"gene_cn",
    ],
    "mutations": [
        r"mutation",
        r"mutations",
        r"somatic",
        r"MAF",
    ],
    "metadata": [
        r"sample_info",
        r"Model",
        r"DepMap_ID",
        r"cell_line",
        r"metadata",
        r"annotation",
    ],
    "drug_response": [
        r"PRISM",
        r"GDSC",
        r"CTRP",
        r"drug",
        r"compound",
        r"sensitivity",
        r"AUC",
        r"IC50",
    ],
}

def parse_date(s: str):
    # file uses YYYY-MM-DD
    try:
        return datetime.strptime(s, "%Y-%m-%d")
    except Exception:
        return None

with open(INCSV, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

# Keep only DepMap Public releases
public = [r for r in rows if (r.get("release") or "").startswith("DepMap Public")]
if not public:
    raise SystemExit("No rows found with release starting 'DepMap Public'.")

# Pick latest public release by release_date
for r in public:
    r["_dt"] = parse_date(r.get("release_date",""))
latest_dt = max((r["_dt"] for r in public if r["_dt"] is not None))
latest_release = sorted({r["release"] for r in public if r["_dt"] == latest_dt})[0]

latest_rows = [r for r in public if r["release"] == latest_release]

# Compile regexes
compiled = {k: re.compile("|".join(v), re.IGNORECASE) for k,v in PATTERNS.items()}

selected = []
tags = defaultdict(int)

for r in latest_rows:
    fn = r.get("filename","")
    for k, rx in compiled.items():
        if rx.search(fn):
            selected.append(r)
            tags[k] += 1
            break

# De-dupe by filename
by_fn = {}
for r in selected:
    by_fn[r["filename"]] = r
selected = list(by_fn.values())

# Write manifest
os.makedirs(os.path.dirname(OUTCSV), exist_ok=True)
with open(OUTCSV, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["release","release_date","filename","url","md5_hash"])
    for r in sorted(selected, key=lambda x: x["filename"].lower()):
        w.writerow([r.get("release",""), r.get("release_date",""), r.get("filename",""), r.get("url",""), r.get("md5_hash","")])

print(f"Latest DepMap Public release: {latest_release} ({latest_dt.date()})")
print(f"Selected files: {len(selected)}")
print("Selected counts by first-match category:")
for k in sorted(tags.keys()):
    print(f"  {k}: {tags[k]}")

print("\nExample selected filenames (first 25):")
for r in sorted(selected, key=lambda x: x["filename"].lower())[:25]:
    print("  ", r["filename"])

print(f"\nWrote: {OUTCSV}")
