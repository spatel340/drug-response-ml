#!/usr/bin/env python3
import os, json, urllib.request

ARTICLE_ID = int(os.environ.get("FIGSHARE_ARTICLE_ID", "25917643"))  # Repurposing Public 24Q2
api = f"https://api.figshare.com/v2/articles/{ARTICLE_ID}"

with urllib.request.urlopen(api) as resp:
    meta = json.loads(resp.read().decode("utf-8"))

print("TITLE:", meta.get("title"))
print("ARTICLE_ID:", ARTICLE_ID)
print("N_FILES:", len(meta.get("files", [])))
print()

files = meta.get("files", [])
files = sorted(files, key=lambda f: f.get("size", 0), reverse=True)

for f in files:
    name = f.get("name", "")
    size_gb = f.get("size", 0) / 1024**3
    print(f"{size_gb:7.2f} GB  {name}")
