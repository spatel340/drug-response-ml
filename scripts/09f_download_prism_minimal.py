#!/usr/bin/env python3
import os, json, urllib.request, subprocess

ARTICLE_ID = int(os.environ.get("FIGSHARE_ARTICLE_ID", "25917643"))  # Repurposing Public 24Q2
PROJECT = os.path.expanduser("~/projects/drug-response-ml")
RAW_DIR = os.path.join(PROJECT, "data/raw/prism_figshare")
os.makedirs(RAW_DIR, exist_ok=True)

WANT = {
  "Repurposing_Public_24Q2_LFC_COLLAPSED.csv",
  "Repurposing_Public_24Q2_Treatment_Meta_Data.csv",
  "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv",
  "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv",
  "Repurposing_Public_24Q2_QC_table.csv",
}

api = f"https://api.figshare.com/v2/articles/{ARTICLE_ID}"
with urllib.request.urlopen(api) as resp:
    meta = json.loads(resp.read().decode("utf-8"))

files = {f["name"]: f for f in meta.get("files", [])}
missing = [n for n in WANT if n not in files]
if missing:
    print("Missing expected files in article:", missing)

def run(cmd):
    print(">>", " ".join(cmd))
    subprocess.check_call(cmd)

for name in sorted(WANT):
    if name not in files:
        continue
    url = files[name]["download_url"]
    out = os.path.join(RAW_DIR, name)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("SKIP exists:", name)
        continue
    run(["curl","-L","--fail","--retry","5","--retry-delay","2","-C","-","-o", out, url])

print("Done. Downloaded to:", RAW_DIR)
