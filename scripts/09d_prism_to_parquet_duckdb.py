#!/usr/bin/env python3
import os, glob
import duckdb

PROJECT = os.path.expanduser("~/projects/drug-response-ml")
RAW = os.path.join(PROJECT, "data/raw/prism_figshare")
OUT = os.path.join(PROJECT, "data/processed/prism")
os.makedirs(OUT, exist_ok=True)

files = []
for p in glob.glob(os.path.join(RAW, "*")):
    bn = os.path.basename(p).lower()
    if bn.endswith((".csv", ".tsv", ".txt")):
        files.append(p)

files.sort(key=os.path.getsize, reverse=True)

con = duckdb.connect(database=":memory:")
con.execute("PRAGMA threads=4;")
con.execute("PRAGMA memory_limit='6GB';")
con.execute(f"PRAGMA temp_directory='{os.path.join(PROJECT,'data/cache/duckdb_tmp')}'")

def sniff_sep(path: str) -> str:
    with open(path, "rb") as f:
        line = f.readline().decode("utf-8", errors="ignore")
    return "\t" if line.count("\t") > line.count(",") else ","

print(f"Found {len(files)} PRISM tabular files.")

for path in files:
    fn = os.path.basename(path)
    outp = os.path.join(OUT, fn + ".parquet")
    if os.path.exists(outp) and os.path.getsize(outp) > 0:
        print("SKIP exists:", fn)
        continue
    sep = sniff_sep(path)
    print(f"CONVERT {fn}  ({os.path.getsize(path)/1024**3:.2f} GB)  sep='{sep}'")
    tmp = outp + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    sql = f"""
    COPY (
      SELECT * FROM read_csv_auto('{path.replace("'", "''")}',
        delim='{sep}', header=true, ignore_errors=true
      )
    )
    TO '{tmp.replace("'", "''")}'
    (FORMAT PARQUET, COMPRESSION ZSTD);
    """
    con.execute(sql)
    os.replace(tmp, outp)
    print("  ->", os.path.basename(outp), f"({os.path.getsize(outp)/1024**3:.2f} GB)")
print("Done. Wrote:", OUT)
