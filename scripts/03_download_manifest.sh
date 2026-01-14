#!/usr/bin/env bash
set -euo pipefail

PROJECT="$HOME/projects/drug-response-ml"
MANIFEST="$PROJECT/data/cache/manifest_large.csv"
RAW="$PROJECT/data/raw"
MIN_FREE_GB=120   # guardrail for large mode

mkdir -p "$RAW"

check_space() {
  local free_gb
  free_gb=$(df -BG "$PROJECT" | awk 'NR==2{gsub("G","",$4); print $4}')
  if (( free_gb < MIN_FREE_GB )); then
    echo "ERROR: Only ${free_gb}G free (< ${MIN_FREE_GB}G). Aborting." >&2
    exit 1
  fi
  echo "Disk check OK: ${free_gb}G free (min ${MIN_FREE_GB}G)."
}

check_space

echo "Downloading files listed in: $MANIFEST"
echo "Target directory: $RAW"
echo

python3 - <<'PY'
import csv, os, subprocess

project = os.path.expanduser("~/projects/drug-response-ml")
manifest = os.path.join(project, "data/cache/manifest_large.csv")
rawdir = os.path.join(project, "data/raw")
os.makedirs(rawdir, exist_ok=True)

def run(cmd):
    print(">>", " ".join(cmd))
    subprocess.check_call(cmd)

with open(manifest, newline="", encoding="utf-8") as f:
    r = csv.DictReader(f)
    # Expect columns: release,release_date,filename,url,md5_hash
    for row in r:
        fn = (row.get("filename") or "").strip()
        url = (row.get("url") or "").strip()
        if not fn or not url:
            continue
        out = os.path.join(rawdir, fn)
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print(f"SKIP exists: {fn}")
            continue
        run(["curl","-L","--fail","--retry","5","--retry-delay","2","-C","-","-o", out, url])

print("Done downloads.")
PY
