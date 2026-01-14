Below is a **proper, portfolio-ready README.md** you can paste in as-is. It’s written to read well to recruiters *and* to a technical reviewer, and it emphasizes: **scale, reproducibility, disk/memory safety, interpretability, and biological framing**.

````markdown
# Drug Response Prediction with PRISM Repurposing + DepMap Expression (Large-Scale, Interpretable ML)

This project builds an end-to-end, reproducible machine learning pipeline to **predict drug response in cancer cell lines** using:
- **PRISM Repurposing** drug screening outcomes (Public 24Q2; Broad/DepMap PRISM)  
- **DepMap expression features** (TPM log1p; top-variable genes + PCA embedding)
- **Model metadata** (lineage/disease annotations)

It produces a **compound-level predictability leaderboard**, trains **leak-safe cross-validated models**, and exports **interpretable feature signals** (PC importance and optional gene-level biomarker models).

---

## Why this project matters

Drug response prediction is a core real-world use case in computational biology and translational ML:
- It mixes **multi-source biological data** (screen outcomes + omics + metadata)
- It requires careful **data joining and leakage control**
- It benefits from **interpretability** (biomarkers / targets / pathways)
- It scales easily (large matrices, many compounds)

This repo emphasizes **engineering reliability** (disk + memory safety) while still delivering ML + biology outcomes.

---

## Data sources

### PRISM Repurposing (labels / drug response)
- Source: **Figshare** “Repurposing Public 24Q2” (PRISM Repurposing release)
- Key response table used here: `Repurposing_Public_24Q2_LFC_COLLAPSED.csv`
  - Contains dose/screen/culture fields and response `LFC`
  - Cell line identifier is embedded in `row_id` as `ACH-...` (DepMap/Achilles ID)

### DepMap expression & model metadata (features)
- DepMap public portal bulk file listing (25Q3) used to download:
  - `OmicsExpressionTPMLogp1HumanAllGenes.csv` (wide expression matrix keyed by `ModelID`)
  - `Model.csv` metadata keyed by `ModelID`

> Note: Some releases do not expose a public `DepMap_ID` mapping table in the bulk file list.  
> This pipeline is designed to work using **ModelID** as the master join key.

---

## Repo structure

```text
drug-response-ml/
├── scripts/                # pipeline scripts (download → preprocess → train → export)
├── results/
│   ├── tables/             # small CSV outputs tracked in git (leaderboards, metrics)
│   ├── figures/            # optional generated plots (usually not tracked)
│   ├── models/             # trained models (not tracked)
│   └── enrichment/         # gene lists for pathway enrichment (optional, not tracked)
└── data/
    ├── raw/                # raw downloads (NOT tracked)
    ├── processed/          # parquet + feature matrices (NOT tracked)
    └── cache/              # temporary files (NOT tracked)
````

---

## Environment

This project was tested on Ubuntu/WSL with Python 3.12 in a local venv.

```bash
cd ~/projects/drug-response-ml
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install polars pyarrow duckdb pandas numpy scikit-learn joblib tqdm
```

---

## Pipeline overview (what each script does)

### 1) Convert large CSVs to Parquet (memory-safe)

We use **DuckDB** to convert CSV → Parquet without loading full matrices into RAM.

* `scripts/04_csv_to_parquet_duckdb.py`
  Converts DepMap raw tables in `data/raw/` into `data/processed/`

* `scripts/09d_prism_to_parquet_duckdb.py`
  Converts PRISM files in `data/raw/prism_figshare/` into `data/processed/prism/`

### 2) Build expression features (Large)

* `scripts/08_build_expression_features.py`

  * Reads `OmicsExpressionTPMLogp1HumanAllGenes.csv.parquet`
  * Keeps **top N variable genes** (default **10,000**)
  * Builds a **PCA embedding** (default **200 PCs**) for scalable modeling

Outputs:

* `data/processed/features_expr_topvar.parquet` (ModelID × 10k genes)
* `data/processed/features_expr_pca.parquet` (ModelID × 200 PCs)

### 3) Build PRISM training table (join + clean)

* `scripts/10_build_training_long_prism.py`

  * Parses `row_id` to extract `ModelID` (ACH-xxxx)
  * Cleans `compound_id` from `broad_id`
  * Casts `LFC` to numeric (`LFC_value`)
  * Joins: PRISM response → DepMap metadata → PCA features

Output:

* `data/processed/training_long_prism_lfc.parquet`

### 4) Train per-compound models (leak-safe, OOM-safe)

* `scripts/11_train_models_prism_stream.py`

  * **Streams** the training parquet (does not load entire dataset to pandas)
  * For each compound:

    * Uses **GroupKFold (groups = ModelID)** to prevent leakage
    * Trains a fast baseline model (Ridge) on PCs
  * Ranks compounds by CV Pearson/Spearman
  * Saves richer models for top N compounds

Outputs:

* `results/tables/prism_compound_metrics.csv`
* `results/tables/top_compounds.csv`
* `results/models/top_<N>/...joblib` (not tracked)

### 5) (Optional) Add compound annotations

* `scripts/12_map_compounds_to_annotations.py`

  * Joins BRD compound IDs to available PRISM metadata tables
  * Produces an annotated leaderboard

Outputs:

* `results/tables/compound_annotations.csv`
* `results/tables/top_compounds_annotated.csv`

### 6) (Optional, flagship) Gene-level biomarkers (interpretable biology)

* `scripts/13_elasticnet_gene_biomarkers.py`

  * For top compounds, aggregates response per ModelID (median LFC)
  * Trains **ElasticNetCV** on **10k gene features**
  * Exports top positive/negative genes (candidate biomarkers)

Outputs:

* `results/tables/gene_models_metrics.csv`
* `results/tables/gene_biomarkers_top_compounds.csv`
* `results/models/gene_elasticnet/...joblib` (not tracked)

### 7) (Optional) Enrichment-ready gene sets + figures

* `scripts/14_enrichment_ready_gene_sets.py`
* `scripts/15_make_figures.py`

---

## Running the pipeline (minimal “works end-to-end”)

1. Ensure PRISM repurposing files are downloaded to `data/raw/prism_figshare/` and converted:

```bash
source .venv/bin/activate
python scripts/09f_download_prism_minimal.py
python scripts/09d_prism_to_parquet_duckdb.py
```

2. Convert DepMap files (if needed) and build expression features:

```bash
python scripts/04_csv_to_parquet_duckdb.py
python scripts/08_build_expression_features.py
```

3. Build training table and train models:

```bash
python scripts/10_build_training_long_prism.py
python scripts/11_train_models_prism_stream.py
```

Check results:

```bash
head -n 15 results/tables/top_compounds.csv
```

---

## Disk + memory safety notes

This repo was built specifically to avoid runaway storage and RAM usage:

* **Parquet conversion via DuckDB** avoids reading huge CSVs into memory.
* **Training script streams** the dataset and processes one compound at a time.
* `.gitignore` prevents accidental pushes of `data/` and large artifacts.

Recommended disk budget: **≤ 350 GB** (typical usage is much lower for this subset).

---

## Key modeling choices

* **Task:** per-compound regression predicting `LFC` from expression-derived PCs
* **Validation:** **GroupKFold by ModelID** (prevents leakage across repeated measures)
* **Baseline model:** Ridge regression (fast, stable, scalable)
* **Optional models:** tree model for top compounds; ElasticNet for gene-level interpretation

Metrics:

* Pearson, Spearman (ranking), RMSE/MAE, R²

---

## Results

The pipeline outputs a leaderboard of compounds ranked by cross-validated Pearson correlation, e.g.:

* `results/tables/top_compounds.csv`
* `results/tables/prism_compound_metrics.csv`

(Your specific values will depend on thresholds and release versions.)

---

## Reproducibility

* All major steps are scripted in `scripts/`
* Outputs in `results/tables/` are small and can be tracked in git
* Large data (`data/raw`, `data/processed`) is intentionally excluded

---

## License / citation

If you use PRISM/DepMap outputs in a public report, please cite the underlying resources per Broad/DepMap guidance and the PRISM publication/release notes.

---

## Author

Shivam Patel (GitHub: `spatel340`)

