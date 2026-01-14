#!/usr/bin/env python3
import os, glob, re
import polars as pl

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
PRISM = os.path.join(PROJECT, "data/processed/prism")
TOP = os.path.join(PROJECT, "results/tables/top_compounds.csv")

OUT_ANN = os.path.join(PROJECT, "results/tables/compound_annotations.csv")
OUT_TOP = os.path.join(PROJECT, "results/tables/top_compounds_annotated.csv")

def load_if_exists(path):
    return pl.read_parquet(path) if os.path.exists(path) else None

treat = load_if_exists(os.path.join(PRISM, "Repurposing_Public_24Q2_Treatment_Meta_Data.csv.parquet"))
compl = load_if_exists(os.path.join(PRISM, "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv.parquet"))

frames = []
for df, label in [(treat, "treatment_meta"), (compl, "compound_list")]:
    if df is None:
        continue

    # Find a BRD id column candidate
    id_col = None
    for c in df.columns:
        lc = c.lower()
        if lc in ("broad_id","brd_id","pert_id","compound_id","broadid"):
            id_col = c
            break
    if id_col is None:
        # fallback: anything containing "broad" or "brd"
        for c in df.columns:
            if "broad" in c.lower() or "brd" in c.lower():
                id_col = c
                break
    if id_col is None:
        continue

    df = df.with_columns([
        pl.col(id_col).cast(pl.Utf8).str.split(" ").list.first().alias("compound_id")
    ])

    # Keep annotation-ish columns (best-effort, schema varies)
    keep = ["compound_id"]
    for c in df.columns:
        lc = c.lower()
        if lc in {"name","compound_name","pert_iname","moa","target","targets","gene_target","mechanism","indication"}:
            keep.append(c)
        elif any(tok in lc for tok in ["name","moa","target","mechan","indicat","pathway","smiles","inchi","pubchem","chembl"]):
            keep.append(c)

    keep = list(dict.fromkeys([c for c in keep if c in df.columns]))
    out = df.select(keep).unique().with_columns(pl.lit(label).alias("source"))
    frames.append(out)

if not frames:
    raise SystemExit("No annotation tables found/parsed in data/processed/prism/. (Treatment meta / compound list missing or schema unexpected.)")

ann = pl.concat(frames, how="diagonal_relaxed").unique(subset=["compound_id"])
ann.write_csv(OUT_ANN)
print("Wrote:", OUT_ANN, "rows=", ann.height)

top = pl.read_csv(TOP)
top_ann = top.join(ann, on="compound_id", how="left")
top_ann.write_csv(OUT_TOP)
print("Wrote:", OUT_TOP, "rows=", top_ann.height)

print("\nPreview annotated top compounds:")
print(top_ann.head(10))
