#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import polars as pl
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from sklearn.inspection import permutation_importance
import joblib

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
DATA = os.path.join(PROJECT, "data/processed/training_long_prism_lfc.parquet")

OUT_TABLES = os.path.join(PROJECT, "results/tables")
OUT_MODELS = os.path.join(PROJECT, "results/models")
os.makedirs(OUT_TABLES, exist_ok=True)
os.makedirs(OUT_MODELS, exist_ok=True)

# Config (tweak without editing code)
MIN_UNIQUE_MODELS = int(os.environ.get("MIN_UNIQUE_MODELS", "80"))   # compounds with fewer unique cell lines are skipped
N_FOLDS = int(os.environ.get("N_FOLDS", "5"))
TOP_SAVE = int(os.environ.get("TOP_SAVE", "25"))                     # save models + importance only for top N compounds
RANDOM_STATE = int(os.environ.get("SEED", "0"))

# --- helpers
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
    # Spearman = Pearson of ranks (no scipy needed)
    yt = pd.Series(y_true).rank(method="average").to_numpy()
    yp = pd.Series(y_pred).rank(method="average").to_numpy()
    return pearsonr(yt, yp)

print("Loading:", DATA)
df = pl.read_parquet(DATA)

required = {"ModelID","compound_id","LFC_value"}
missing = required - set(df.columns)
if missing:
    raise SystemExit(f"Missing required columns in training table: {missing}. Columns: {df.columns}")

pc_cols = [c for c in df.columns if c.startswith("PC")]
if not pc_cols:
    raise SystemExit("No PC columns found. Expected PC1..PCn in training table.")

# Use pandas for sklearn
pdf = df.select(["ModelID","compound_id","LFC_value"] + pc_cols).to_pandas()
pdf["LFC_value"] = pd.to_numeric(pdf["LFC_value"], errors="coerce")
pdf = pdf.dropna(subset=["LFC_value"])
print("Rows after dropna:", len(pdf))
print("Unique compounds:", pdf["compound_id"].nunique())
print("Unique models:", pdf["ModelID"].nunique())
print("PC features:", len(pc_cols))

metrics = []
pred_store = []  # optional: store CV predictions for top compounds only later

# Model choice: strong, fast, minimal deps
base_model = HistGradientBoostingRegressor(
    learning_rate=0.05,
    max_depth=6,
    max_iter=400,
    random_state=RANDOM_STATE
)

# Iterate compounds
compounds = pdf["compound_id"].value_counts()
for compound_id, n_rows in compounds.items():
    sub = pdf[pdf["compound_id"] == compound_id].copy()
    n_models = sub["ModelID"].nunique()
    if n_models < MIN_UNIQUE_MODELS:
        continue

    X = sub[pc_cols].to_numpy(dtype=float)
    y = sub["LFC_value"].to_numpy(dtype=float)
    groups = sub["ModelID"].to_numpy()

    # folds cannot exceed unique groups
    k = min(N_FOLDS, n_models)
    if k < 3:
        continue

    gkf = GroupKFold(n_splits=k)

    yhat = np.full_like(y, np.nan, dtype=float)

    # CV loop
    for tr, te in gkf.split(X, y, groups):
        m = HistGradientBoostingRegressor(
            learning_rate=base_model.learning_rate,
            max_depth=base_model.max_depth,
            max_iter=base_model.max_iter,
            random_state=RANDOM_STATE
        )
        m.fit(X[tr], y[tr])
        yhat[te] = m.predict(X[te])

    # Metrics
    rmse = float(np.sqrt(mean_squared_error(y, yhat)))
    mae  = float(mean_absolute_error(y, yhat))
    r2   = float(r2_score(y, yhat))
    pr   = pearsonr(y, yhat)
    sr   = spearmanr(y, yhat)

    metrics.append({
        "compound_id": compound_id,
        "n_rows": int(n_rows),
        "n_unique_models": int(n_models),
        "rmse": rmse,
        "mae": mae,
        "r2": r2,
        "pearson": pr,
        "spearman": sr
    })

# Save metrics
m_df = pd.DataFrame(metrics).sort_values(["pearson","spearman"], ascending=False)
out_metrics = os.path.join(OUT_TABLES, "prism_compound_metrics.csv")
m_df.to_csv(out_metrics, index=False)
print("Wrote:", out_metrics)
print("Top 10 by Pearson:")
print(m_df.head(10))

# Save top list
top_df = m_df.head(TOP_SAVE).copy()
out_top = os.path.join(OUT_TABLES, "top_compounds.csv")
top_df.to_csv(out_top, index=False)
print("Wrote:", out_top)

# Train + save final models + permutation importance for top compounds
imp_rows = []
top_model_dir = os.path.join(OUT_MODELS, f"top_{TOP_SAVE}")
os.makedirs(top_model_dir, exist_ok=True)

for compound_id in top_df["compound_id"].tolist():
    sub = pdf[pdf["compound_id"] == compound_id].copy()
    n_models = sub["ModelID"].nunique()
    X = sub[pc_cols].to_numpy(dtype=float)
    y = sub["LFC_value"].to_numpy(dtype=float)

    model = HistGradientBoostingRegressor(
        learning_rate=0.05, max_depth=6, max_iter=600, random_state=RANDOM_STATE
    )
    model.fit(X, y)

    # Save model
    model_path = os.path.join(top_model_dir, f"{compound_id}.hgb.joblib")
    joblib.dump({"model": model, "pc_cols": pc_cols}, model_path, compress=3)

    # Permutation importance (fast-ish on PCs)
    # Use a subsample if huge
    n = X.shape[0]
    if n > 20000:
        idx = np.random.default_rng(RANDOM_STATE).choice(n, size=20000, replace=False)
        X_pi, y_pi = X[idx], y[idx]
    else:
        X_pi, y_pi = X, y

    pi = permutation_importance(model, X_pi, y_pi, n_repeats=5, random_state=RANDOM_STATE, scoring="neg_root_mean_squared_error")
    order = np.argsort(pi.importances_mean)[::-1][:25]

    for j in order:
        imp_rows.append({
            "compound_id": compound_id,
            "feature": pc_cols[j],
            "importance_mean": float(pi.importances_mean[j]),
            "importance_std": float(pi.importances_std[j])
        })

out_imp = os.path.join(OUT_TABLES, "top_compounds_feature_importance.csv")
pd.DataFrame(imp_rows).to_csv(out_imp, index=False)
print("Wrote:", out_imp)
print("Saved models to:", top_model_dir)
