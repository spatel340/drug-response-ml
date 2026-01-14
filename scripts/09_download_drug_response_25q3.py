#!/usr/bin/env python3
import csv, os, re, subprocess

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
FILELIST = os.path.join(PROJECT, "data/cache/depmap_portal_files.csv")
RAW = os.path.join(PROJECT, "data/raw")
os.makedirs(RAW, exist_ok=True)

# Broad match for response tables; we can narrow later if too many
rx = re.compile(r"(PRISM|GDSC|CTRP|drug|compound|sensitivity|AUC|IC50|dose|viability)", re.I)

def run(cmd):
    print(">>", " ".join(cmd))
    subprocess.check_call(cmd)

picked = []
with open(FILELIST, newline="", encoding="utf-8") as f:
    r = csv.DictReader(f)
    for row in r:
        if not row["release"].startswith("DepMap Public 25Q3"):
            continue
        fn = row["filename"]
        if rx.search(fn):
            picked.append((fn, row["url"]))

if not picked:
    print("No drug-response-like files found for DepMap Public 25Q3 in file list.")
    raise SystemExit(1)

print("Will download:")
for fn,_ in picked:
    print(" ", fn)

for fn, url in picked:
    out = os.path.join(RAW, fn)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("SKIP exists:", fn)
        continue
    run(["curl","-L","--fail","--retry","5","--retry-delay","2","-C","-","-o", out, url])

print("Done.")
