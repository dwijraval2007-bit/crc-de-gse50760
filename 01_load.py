"""
01_load.py - merge the 54 GSE50760 FPKM files into one matrix.

The GEO files are gzipped even though Windows may show them as .txt,
so each one is sniffed and decompressed if needed.

Input : data/raw/   one file per sample, two columns: gene symbol, FPKM
Output: data/merged_fpkm.csv   genes as rows, one column per sample
"""

import gzip
import io
from pathlib import Path

import pandas as pd

RAW = Path("data/raw")
OUT = Path("data/merged_fpkm.csv")


def read_text(path):
    """Return the file as text, gunzipping it if the bytes say it is gzip."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def read_geo(path):
    """Two columns, tab separated in the original files."""
    text = read_text(path)
    for sep in ("\t", None):
        try:
            df = pd.read_csv(
                io.StringIO(text),
                sep=sep,
                engine="python" if sep is None else "c",
            )
            if df.shape[1] >= 2:
                return df
        except Exception:
            continue
    raise ValueError(f"could not parse {path}")


files = sorted(
    p for p in RAW.iterdir() if p.is_file() and p.suffix in (".txt", ".gz", ".tsv")
)
print(f"found {len(files)} files")
assert len(files) == 54, f"expected 54 files in {RAW}, found {len(files)}"

series = {}
for path in files:
    df = read_geo(path)
    gene_col, value_col = df.columns[0], df.columns[1]

    s = df.set_index(gene_col)[value_col]
    s = s[~s.index.duplicated(keep="first")]

    name = str(value_col).replace("_FPKM", "").strip()
    series[name] = s

matrix = pd.DataFrame(series)
matrix.index.name = "gene"
matrix = matrix.dropna(how="any")

print("matrix shape:", matrix.shape)
print(matrix.iloc[:5, :3])
print("first three column names:", list(matrix.columns[:3]))

OUT.parent.mkdir(parents=True, exist_ok=True)
matrix.to_csv(OUT)
print("wrote", OUT)
