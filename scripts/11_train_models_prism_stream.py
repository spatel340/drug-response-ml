#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import polars as pl
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
import joblib

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
DATA = os.path.join(PROJECT, "data/processed/training_long_prism_lfc.parquet")

OUT_TABLES = os.path.join(PROJECT, "results/tables")
OUT_MODELS = os.path.join(PROJECT, "results/models")
os.makedirs(OUT_TABLES, exist_ok=True)
os.makedirs(OUT_MODELS, exist_ok=True)

# Config
MIN_UNIQUE_MODELS = int(os.environ.get("MIN_UNIQUE_MODELS", "80"))
N_FOLDS = int(os.environ.get("N_FOLDS", "5"))
MAX_COMPOUNDS = int(os.environ.get("MAX_COMPOUNDS", "0"))  # 0 = no cap; else limit to top by n_rows
TOP_SAVE = int(os.environ.get("TOP_SAVE", "25"))           # save richer models for top N by Pearson
SEED = int(os.environ.get("SEED", "0"))

# Safety for BLAS thread explosions
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

def pearsonr(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    if y_true.size < 3:
        return np.nan
    vt = y_true - y_true.mean()
    vp = y_pred - y_pred.mean()
    denom = np.sqrt((vt*vt).sum()) * np.sqrt((vp*vp).sum())
    return float((vt*vp).sum() / denom) if denom != 0 else np.nan

def spearmanr(y_true, y_pred):
    yt = pd.Series(y_true).rank(method="average").to_numpy()
    yp = pd.Series(y_pred).rank(method="average").to_numpy()
    return pearsonr(yt, yp)

print("Scanning training table lazily:", DATA)
lf = pl.scan_parquet(DATA)

required = {"ModelID", "compound_id", "LFC_value"}
cols = set(lf.collect_schema().names())
missing = required - cols
if missing:
    raise SystemExit(f"Missing required columns {missing}. Found columns: {sorted(cols)[:40]}...")

pc_cols = [c for c in cols if c.startswith("PC")]
pc_cols = sorted(pc_cols, key=lambda x: int(x[2:]) if x[2:].isdigit() else 10**9)
if not pc_cols:
    raise SystemExit("No PC columns found (expected PC1..PCn).")

print("PC features:", len(pc_cols))

# 1) Build compound summary without loading full table
summary = (
    lf.select(["compound_id", "ModelID"])
      .group_by("compound_id")
      .agg([
          pl.len().alias("n_rows"),
          pl.col("ModelID").n_unique().alias("n_unique_models"),
      ])
      .filter(pl.col("n_unique_models") >= MIN_UNIQUE_MODELS)
      .sort("n_rows", descending=True)
      .collect()
)

if summary.height == 0:
    raise SystemExit(f"No compounds meet MIN_UNIQUE_MODELS={MIN_UNIQUE_MODELS}")

if MAX_COMPOUNDS and summary.height > MAX_COMPOUNDS:
    summary = summary.head(MAX_COMPOUNDS)

compounds = summary["compound_id"].to_list()
print(f"Eligible compounds: {len(compounds)} (MIN_UNIQUE_MODELS={MIN_UNIQUE_MODELS})")

metrics_path = os.path.join(OUT_TABLES, "prism_compound_metrics.csv")
top_path = os.path.join(OUT_TABLES, "top_compounds.csv")

# Initialize metrics file
if not os.path.exists(metrics_path):
    pd.DataFrame(columns=[
        "compound_id","n_rows","n_unique_models","rmse","mae","r2","pearson","spearman"
    ]).to_csv(metrics_path, index=False)

# 2) Train per compound (Ridge baseline, group CV)
gkf_cache = {}  # cache GroupKFold objects by k

for i, cid in enumerate(compounds, 1):
    # Pull only this compound’s rows
    df = (
        lf.filter(pl.col("compound_id") == cid)
          .select(["ModelID","compound_id","LFC_value"] + pc_cols)
          .collect()
    )
    if df.height == 0:
        continue

    # Ensure float y
    df = df.with_columns(pl.col("LFC_value").cast(pl.Float64, strict=False))
    df = df.drop_nulls(["LFC_value"] + pc_cols + ["ModelID"])

    n_rows = df.height
    n_models = df.select(pl.col("ModelID").n_unique()).item()

    if n_models < MIN_UNIQUE_MODELS or n_rows < 100:
        continue

    X = df.select(pc_cols).to_numpy()
    y = df["LFC_value"].to_numpy()
    groups = df["ModelID"].to_numpy()

    k = min(N_FOLDS, int(n_models))
    if k < 3:
        continue

    if k not in gkf_cache:
        gkf_cache[k] = GroupKFold(n_splits=k)
    gkf = gkf_cache[k]

    yhat = np.full_like(y, np.nan, dtype=float)

    for tr, te in gkf.split(X, y, groups):
        m = Ridge(alpha=1.0, random_state=SEED)
        m.fit(X[tr], y[tr])
        yhat[te] = m.predict(X[te])

    rmse = float(np.sqrt(mean_squared_error(y, yhat)))
    mae  = float(mean_absolute_error(y, yhat))
    r2   = float(r2_score(y, yhat))
    pr   = pearsonr(y, yhat)
    sr   = spearmanr(y, yhat)

    row = pd.DataFrame([{
        "compound_id": cid,
        "n_rows": int(n_rows),
        "n_unique_models": int(n_models),
        "rmse": rmse,
        "mae": mae,
        "r2": r2,
        "pearson": pr,
        "spearman": sr,
    }])

    # Append immediately (checkpointing)
    row.to_csv(metrics_path, mode="a", header=False, index=False)

    if i % 25 == 0:
        print(f"[{i}/{len(compounds)}] wrote metrics up to compound {cid}")

print("Finished baseline training. Metrics:", metrics_path)

# 3) Compute top compounds + save a richer model for top N
m_df = pd.read_csv(metrics_path)
m_df = m_df.sort_values(["pearson","spearman"], ascending=False)

m_df.to_csv(metrics_path, index=False)  # rewrite nicely
top_df = m_df.head(TOP_SAVE).copy()
top_df.to_csv(top_path, index=False)

print("Top 10 compounds by Pearson:")
print(top_df.head(10))

# Save richer (tree) models only for top compounds (still per-compound, still safe)
top_model_dir = os.path.join(OUT_MODELS, f"top_{TOP_SAVE}")
os.makedirs(top_model_dir, exist_ok=True)

for cid in top_df["compound_id"].tolist():
    df = (
        lf.filter(pl.col("compound_id") == cid)
          .select(["ModelID","compound_id","LFC_value"] + pc_cols)
          .collect()
    )
    df = df.with_columns(pl.col("LFC_value").cast(pl.Float64, strict=False)).drop_nulls(["LFC_value"] + pc_cols)

    X = df.select(pc_cols).to_numpy()
    y = df["LFC_value"].to_numpy()

    tree = GradientBoostingRegressor(random_state=SEED)
    tree.fit(X, y)

    model_path = os.path.join(top_model_dir, f"{cid}.gbr.joblib")
    joblib.dump({"model": tree, "pc_cols": pc_cols}, model_path, compress=3)

print("Saved top models to:", top_model_dir)
