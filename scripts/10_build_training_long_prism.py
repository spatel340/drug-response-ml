#!/usr/bin/env python3
import os
import polars as pl

PROJECT = os.path.expanduser("~/projects/drug-response-ml")

MODEL = os.path.join(PROJECT, "data/processed/Model.csv.parquet")
PCA   = os.path.join(PROJECT, "data/processed/features_expr_pca.parquet")

PRISM_DIR = os.path.join(PROJECT, "data/processed/prism")
RESP = os.path.join(PRISM_DIR, "Repurposing_Public_24Q2_LFC_COLLAPSED.csv.parquet")
CL   = os.path.join(PRISM_DIR, "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv.parquet")
TRT  = os.path.join(PRISM_DIR, "Repurposing_Public_24Q2_Treatment_Meta_Data.csv.parquet")

OUT  = os.path.join(PROJECT, "data/processed/training_long_prism_lfc.parquet")

for p in [MODEL, PCA, RESP]:
    if not os.path.exists(p):
        raise SystemExit(f"Missing required file: {p}")

# Load core tables
model = pl.read_parquet(MODEL)
pca   = pl.read_parquet(PCA)
resp  = pl.read_parquet(RESP)

# ---- Build model metadata keyed by ModelID (ACH-xxxx)
keep_meta = [c for c in [
    "ModelID","CCLEName","CellLineName","StrippedCellLineName",
    "OncotreeLineage","OncotreePrimaryDisease","OncotreeSubtype","OncotreeCode"
] if c in model.columns]
model_meta = model.select(keep_meta).unique()

# ---- Parse response
# schema: row_id, broad_id, dose, compound_plate, screen, culture, LFC
need_cols = {"row_id","broad_id","LFC"}
missing = need_cols - set(resp.columns)
if missing:
    raise SystemExit(f"Response table missing columns {missing}. Columns: {resp.columns}")

# ModelID is first token in row_id before '::'
# compound_id is first token in broad_id before whitespace (drops ' - QC Fail...' etc)
resp2 = resp.with_columns([
    pl.col("row_id").cast(pl.Utf8).str.split("::").list.first().alias("ModelID"),
    pl.col("broad_id").cast(pl.Utf8).str.split(" ").list.first().alias("compound_id"),
    # cast LFC string -> float; invalid becomes null
    pl.col("LFC").cast(pl.Float64, strict=False).alias("LFC_value"),
])

# Drop unusable rows
resp2 = resp2.filter(pl.col("ModelID").is_not_null() & pl.col("compound_id").is_not_null() & pl.col("LFC_value").is_not_null())

# Join Model metadata + PCA features
train = (
    resp2.join(model_meta, on="ModelID", how="inner")
         .join(pca, on="ModelID", how="inner")
)

# Optional: add PRISM cell-line meta if it helps (not required for joining)
if os.path.exists(CL):
    cl = pl.read_parquet(CL)
    # CL has depmap_id; join on ModelID if possible
    if "depmap_id" in cl.columns:
        cl2 = cl.rename({"depmap_id":"ModelID"})
        # keep only a few columns to avoid ballooning
        keep = [c for c in ["ModelID","screen","culture","pool_id"] if c in cl2.columns]
        if keep:
            train = train.join(cl2.select(keep).unique(), on="ModelID", how="left")

# Optional: join treatment metadata to map compound_id -> names/annotations
if os.path.exists(TRT):
    trt = pl.read_parquet(TRT)
    # try common keys
    key = None
    for k in ["broad_id","compound_id","pert_id","BRD_ID"]:
        if k in trt.columns:
            key = k
            break
    if key:
        trt2 = trt.with_columns(pl.col(key).cast(pl.Utf8).str.split(" ").list.first().alias("compound_id"))
        # avoid huge joins; keep a few likely-useful columns
        keep_cols = ["compound_id"] + [c for c in trt2.columns if c.lower() in {
            "name","compound_name","pert_iname","moa","target","smiles","inchi_key","inchi"
        }]
        keep_cols = [c for c in keep_cols if c in trt2.columns]
        train = train.join(trt2.select(keep_cols).unique(), on="compound_id", how="left")

# Final clean modeling table
pc_cols = [c for c in train.columns if c.startswith("PC")]
meta_cols = [c for c in ["OncotreeLineage","OncotreePrimaryDisease","OncotreeSubtype","OncotreeCode"] if c in train.columns]

out_cols = ["ModelID","compound_id","LFC_value","dose","compound_plate","screen","culture"] + pc_cols + meta_cols
out_cols = [c for c in out_cols if c in train.columns]

train_out = train.select(out_cols)

train_out.write_parquet(OUT, compression="zstd")
print("Wrote:", OUT)
print("Shape:", train_out.shape)
print("Unique compounds:", train_out.select(pl.col("compound_id")).n_unique())
print("Unique models:", train_out.select(pl.col("ModelID")).n_unique())
print("PC cols:", len(pc_cols))
