#!/usr/bin/env python3
import os, glob, tempfile
import duckdb

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
RAW = os.path.join(PROJECT, "data/raw")
OUT = os.path.join(PROJECT, "data/processed")
os.makedirs(OUT, exist_ok=True)

# Pick CSV/TSV/TXT files
files = []
for p in glob.glob(os.path.join(RAW, "*")):
    bn = os.path.basename(p).lower()
    if bn.endswith((".csv", ".tsv", ".txt")):
        files.append(p)

# Convert largest first (helps you see progress on the big ones)
files.sort(key=lambda p: os.path.getsize(p), reverse=True)

con = duckdb.connect(database=":memory:")
# Tune these to be safe on WSL/laptop. Adjust up if you have lots of RAM.
con.execute("PRAGMA threads=4;")
con.execute("PRAGMA memory_limit='6GB';")  # change to '10GB' if you can
con.execute("PRAGMA temp_directory='{}';".format(os.path.join(PROJECT, "data/cache/duckdb_tmp")))

print(f"Found {len(files)} raw tabular files to convert.")

def sniff_sep(path: str) -> str:
    with open(path, "rb") as f:
        line = f.readline().decode("utf-8", errors="ignore")
    return "\t" if line.count("\t") > line.count(",") else ","

for path in files:
    fn = os.path.basename(path)
    outp = os.path.join(OUT, fn + ".parquet")
    if os.path.exists(outp) and os.path.getsize(outp) > 0:
        print(f"SKIP (exists): {fn}")
        continue

    sep = sniff_sep(path)
    print(f"CONVERT: {fn}  ({os.path.getsize(path)/1024**3:.2f} GB)  sep='{sep}'")

    # Write atomically: temp file then rename
    tmp = outp + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)

    # DuckDB CSV reader (read_csv_auto is robust; we pass delim explicitly)
    # ignore_errors helps survive occasional bad rows
    sql = f"""
    COPY (
      SELECT * FROM read_csv_auto('{path.replace("'", "''")}',
        delim='{sep}',
        header=true,
        ignore_errors=true
      )
    )
    TO '{tmp.replace("'", "''")}'
    (FORMAT PARQUET, COMPRESSION ZSTD);
    """
    con.execute(sql)
    os.replace(tmp, outp)
    print(f"  -> wrote {os.path.basename(outp)} ({os.path.getsize(outp)/1024**3:.2f} GB)")

print("Done. Parquet files are in data/processed/")
