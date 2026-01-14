#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import polars as pl
from sklearn.model_selection import KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import ElasticNetCV
from sklearn.metrics import mean_squared_error, r2_score
import joblib

PROJECT = os.path.expanduser("~/projects/drug-response-ml")

TOP = os.path.join(PROJECT, "results/tables/top_compounds.csv")
TRAIN = os.path.join(PROJECT, "data/processed/training_long_prism_lfc.parquet")
XGENE = os.path.join(PROJECT, "data/processed/features_expr_topvar.parquet")

OUT_MET = os.path.join(PROJECT, "results/tables/gene_models_metrics.csv")
OUT_BIO = os.path.join(PROJECT, "results/tables/gene_biomarkers_top_compounds.csv")
OUT_DIR = os.path.join(PROJECT, "results/models/gene_elasticnet")
os.makedirs(OUT_DIR, exist_ok=True)

TOP_N = int(os.environ.get("TOP_N", "10"))         # how many compounds to run gene models for
MIN_SAMPLES = int(os.environ.get("MIN_SAMPLES", "200"))
SEED = int(os.environ.get("SEED", "0"))

# Load top compounds list
top = pl.read_csv(TOP).head(TOP_N)
compounds = top["compound_id"].to_list()
print("Gene-level modeling for compounds:", compounds)

# Load gene feature matrix (1754 x 10000) -> manageable
Xdf = pl.read_parquet(XGENE)
if "ModelID" not in Xdf.columns:
    raise SystemExit("features_expr_topvar.parquet missing ModelID")

gene_cols = [c for c in Xdf.columns if c != "ModelID"]
print("Gene features:", len(gene_cols), "Models:", Xdf.height)

# Load training long table lazily for filtering per compound
lf = pl.scan_parquet(TRAIN)

metrics_rows = []
bio_rows = []

def pearsonr(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    vt = y_true - y_true.mean()
    vp = y_pred - y_pred.mean()
    denom = np.sqrt((vt*vt).sum()) * np.sqrt((vp*vp).sum())
    return float((vt*vp).sum() / denom) if denom != 0 else np.nan

for cid in compounds:
    # Aggregate response to one value per ModelID (median is robust)
    ytab = (
        lf.filter(pl.col("compound_id") == cid)
          .select(["ModelID","LFC_value"])
          .with_columns(pl.col("LFC_value").cast(pl.Float64, strict=False))
          .drop_nulls()
          .group_by("ModelID")
          .agg(pl.median("LFC_value").alias("y"))
          .collect()
    )

    if ytab.height < MIN_SAMPLES:
        print(f"SKIP {cid}: only {ytab.height} samples (<{MIN_SAMPLES})")
        continue

    # Join with gene features
    joined = ytab.join(Xdf, on="ModelID", how="inner")
    if joined.height < MIN_SAMPLES:
        print(f"SKIP {cid}: only {joined.height} after join (<{MIN_SAMPLES})")
        continue

    # Build numpy matrices
    y = joined["y"].to_numpy()
    X = joined.select(gene_cols).to_numpy()

    # ElasticNetCV (interpretable). Uses internal CV for alpha; we also do outer CV for honest metrics.
    outer = KFold(n_splits=5, shuffle=True, random_state=SEED)
    yhat = np.full_like(y, np.nan, dtype=float)

    # Keep settings modest so this doesn't explode compute
    # l1_ratio grid gives sparsity + stability
    for tr, te in outer.split(X):
        model = Pipeline(steps=[
            ("scaler", StandardScaler(with_mean=True, with_std=True)),
            ("enet", ElasticNetCV(
                l1_ratio=[0.1, 0.5, 0.9],
                n_alphas=50,
                cv=3,
                random_state=SEED,
                max_iter=5000,
                n_jobs=1
            ))
        ])
        model.fit(X[tr], y[tr])
        yhat[te] = model.predict(X[te])

    rmse = float(np.sqrt(mean_squared_error(y, yhat)))
    r2 = float(r2_score(y, yhat))
    pr = pearsonr(y, yhat)

    metrics_rows.append({
        "compound_id": cid,
        "n_samples": int(joined.height),
        "rmse": rmse,
        "r2": r2,
        "pearson": pr
    })

    # Fit final model on all data and extract coefficients
    final_model = Pipeline(steps=[
        ("scaler", StandardScaler(with_mean=True, with_std=True)),
        ("enet", ElasticNetCV(
            l1_ratio=[0.1, 0.5, 0.9],
            n_alphas=80,
            cv=5,
            random_state=SEED,
            max_iter=8000,
            n_jobs=1
        ))
    ])
    final_model.fit(X, y)

    enet = final_model.named_steps["enet"]
    coef = enet.coef_
    nz = np.where(coef != 0)[0]

    # Save model
    joblib.dump({"model": final_model, "gene_cols": gene_cols, "compound_id": cid}, os.path.join(OUT_DIR, f"{cid}.joblib"), compress=3)

    # Export top genes (positive and negative)
    if nz.size > 0:
        order_pos = nz[np.argsort(coef[nz])[::-1]]
        order_neg = nz[np.argsort(coef[nz])]

        for idx in order_pos[:25]:
            bio_rows.append({"compound_id": cid, "direction": "positive", "gene": gene_cols[idx], "coef": float(coef[idx])})
        for idx in order_neg[:25]:
            bio_rows.append({"compound_id": cid, "direction": "negative", "gene": gene_cols[idx], "coef": float(coef[idx])})

    print(f"DONE {cid}: n={joined.height} pearson={pr:.3f} r2={r2:.3f} nonzero_genes={int(nz.size)}")

# Write outputs
pd.DataFrame(metrics_rows).to_csv(OUT_MET, index=False)
pd.DataFrame(bio_rows).to_csv(OUT_BIO, index=False)

print("Wrote:", OUT_MET)
print("Wrote:", OUT_BIO)
print("Models in:", OUT_DIR)
