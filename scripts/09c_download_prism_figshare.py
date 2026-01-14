#!/usr/bin/env python3
import os, re, json, subprocess, sys
import urllib.request

# Default: Repurposing Public 24Q2 (figshare article id from URL)
ARTICLE_ID = int(os.environ.get("FIGSHARE_ARTICLE_ID", "25917643"))

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
RAW_DIR = os.path.join(PROJECT, "data/raw/prism_figshare")
os.makedirs(RAW_DIR, exist_ok=True)

api = f"https://api.figshare.com/v2/articles/{ARTICLE_ID}"

with urllib.request.urlopen(api) as resp:
    meta = json.loads(resp.read().decode("utf-8"))

files = meta.get("files", [])
if not files:
    print("No files found in figshare article. Check ARTICLE_ID.")
    sys.exit(1)

print(f"Figshare article: {meta.get('title')}")
print(f"Files available: {len(files)}")

# Prefer processed response matrices (AUC/IC50/viability), avoid raw plate-level stuff if present
rx = re.compile(r"(AUC|IC50|viabil|dose|secondary|primary|repurpos|matrix|summary)", re.I)

picked = [f for f in files if rx.search(f.get("name",""))]
if not picked:
    print("No AUC/IC50/viability-like files matched. Listing all filenames:")
    for f in files:
        print(" ", f.get("name"))
    sys.exit(1)

print("\nWill download:")
for f in picked:
    print(" ", f["name"], f"({f.get('size',0)/1024**3:.2f} GB)")

def run(cmd):
    print(">>", " ".join(cmd))
    subprocess.check_call(cmd)

for f in picked:
    name = f["name"]
    url = f["download_url"]
    out = os.path.join(RAW_DIR, name)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("SKIP exists:", name)
        continue
    run(["curl","-L","--fail","--retry","5","--retry-delay","2","-C","-","-o", out, url])

print("\nDone. Downloaded to:", RAW_DIR)
