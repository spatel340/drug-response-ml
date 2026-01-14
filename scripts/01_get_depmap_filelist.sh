#!/usr/bin/env bash
set -euo pipefail

PROJECT="$HOME/projects/drug-response-ml"
CACHE="$PROJECT/data/cache"
mkdir -p "$CACHE"

OUTCSV="$CACHE/depmap_portal_files.csv"

echo "Downloading DepMap portal file table -> $OUTCSV"
curl -L --fail -o "$OUTCSV" "https://depmap.org/portal/api/download/files"

echo "Saved: $OUTCSV"
echo "Head:"
head -n 5 "$OUTCSV" || true

echo
echo "Column names:"
python3 - <<'PY'
import csv
p = "data/cache/depmap_portal_files.csv"
with open(p, newline='', encoding='utf-8') as f:
    r = csv.reader(f)
    hdr = next(r)
print(hdr)
PY
