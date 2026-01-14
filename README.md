# Drug Response ML (PRISM Repurposing)

End-to-end bioinformatics/ML project predicting drug response using PRISM Repurposing data + DepMap expression features.

## What this repo does
- Downloads PRISM Repurposing Public (24Q2) data from Figshare
- Converts large CSVs to Parquet (DuckDB, memory-safe)
- Builds a training table by joining:
  - PRISM response (LFC) keyed by ModelID (ACH-xxxx)
  - DepMap expression-derived features (PCA and top-variable genes)
  - DepMap model metadata (lineage/disease)
- Trains per-compound models (GroupKFold by ModelID) and exports a leaderboard

## Key outputs (generated locally)
- `results/tables/prism_compound_metrics.csv` — per-compound CV metrics
- `results/tables/top_compounds.csv` — best compounds by Pearson
- (optional) compound annotations + gene-level biomarker tables

## Repro (high level)
Run scripts in order:
1. Convert/prepare data (DuckDB CSV->Parquet)
2. Build expression features (top-variable genes + PCA)
3. Build PRISM training table
4. Train per-compound models (streaming / OOM-safe)

See `scripts/` for the exact pipeline.
