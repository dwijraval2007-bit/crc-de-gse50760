"""
02_stats.py - filter, log, paired test, FDR.

Tumour (tissue 1) against normal colon (tissue 2), paired within each patient.

Input : data/merged_fpkm.csv   genes x samples, FPKM
        data/samples.csv       gsm, token, patient, tissue
Output: results/de_paired.csv  one row per gene
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MATRIX = Path("data/merged_fpkm.csv")
KEY = Path("data/samples.csv")
OUT = Path("results/de_paired.csv")

MIN_FPKM = 1.0      # a gene has to reach this in ...
MIN_SAMPLES = 18    # ... at least this many of the 54 samples

MONTHS = {
    "jan": "JAN", "feb": "FEB", "mar": "MARCH", "apr": "APR", "may": "MAY",
    "jun": "JUNE", "jul": "JULY", "aug": "AUG", "sep": "SEPT", "oct": "OCT",
    "nov": "NOV", "dec": "DEC",
}


def fix_gene_name(name):
    """Excel turned MARCH1 into 01-Mar and SEPT2 into 02-Sep. Undo that."""
    m = re.fullmatch(r"(\d{1,2})-([A-Za-z]{3})", str(name).strip())
    if m:
        month = MONTHS.get(m.group(2).lower())
        if month:
            return month + str(int(m.group(1)))
    return name


def benjamini_hochberg(p):
    """BH step-up. Same thing statsmodels does, six lines, no dependency."""
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def tissue_code(value):
    s = str(value).strip().lower()
    if s in {"1", "primary", "primary tumour", "primary tumor", "tumour", "tumor"}:
        return 1
    if s in {"2", "normal", "normal colon"}:
        return 2
    if s in {"3", "metastasis", "liver metastasis", "met"}:
        return 3
    return None


fpkm = pd.read_csv(MATRIX, index_col=0)
key = pd.read_csv(KEY)

fpkm.index = [fix_gene_name(g) for g in fpkm.index]
before = fpkm.shape[0]
fpkm = fpkm[~fpkm.index.duplicated(keep="first")]
print(f"genes after repairing Excel names: {fpkm.shape[0]} (was {before})")

keep = (fpkm >= MIN_FPKM).sum(axis=1) >= MIN_SAMPLES
fpkm = fpkm[keep]
print(f"genes passing the expression filter: {fpkm.shape[0]}")

log = np.log2(fpkm + 1)

key["code"] = key["tissue"].map(tissue_code)
key["patient"] = key["patient"].astype(str)

tumour = key[key["code"] == 1].set_index("patient")["token"]
normal = key[key["code"] == 2].set_index("patient")["token"]
patients = sorted(set(tumour.index) & set(normal.index))
print(f"patients with both tumour and normal: {len(patients)}")

missing = [p for p in patients if tumour[p] not in log.columns or normal[p] not in log.columns]
if missing:
    raise ValueError(f"tokens in the key but not in the matrix: {missing}")

T = log[[tumour[p] for p in patients]].to_numpy()
N = log[[normal[p] for p in patients]].to_numpy()

tstat, pval = stats.ttest_rel(T, N, axis=1)
fdr = benjamini_hochberg(pval)

results = pd.DataFrame(
    {
        "gene": log.index,
        "mean_normal_fpkm": fpkm[[normal[p] for p in patients]].mean(axis=1).to_numpy(),
        "mean_tumour_fpkm": fpkm[[tumour[p] for p in patients]].mean(axis=1).to_numpy(),
        "log2fc": T.mean(axis=1) - N.mean(axis=1),
        "t": tstat,
        "p": pval,
        "fdr": fdr,
    }
).sort_values("p")

results.to_csv(OUT, index=False)
print("wrote", OUT)

sig = int((results["fdr"] < 0.05).sum())
up = int(((results["fdr"] < 0.05) & (results["log2fc"] > 0)).sum())
print(f"{sig} genes at 5% FDR, {up} up in tumour, {sig - up} down")
print(results.head(10).to_string(index=False))
