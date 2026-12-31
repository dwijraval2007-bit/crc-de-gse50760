"""
03_figures.py - marker check, volcano, heatmap.

Input : data/merged_fpkm.csv, data/samples.csv, results/de_paired.csv
Output: results/marker_check.csv, figures/volcano.png, figures/heatmap_top50.png
"""

import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

MATRIX = Path("data/merged_fpkm.csv")
KEY = Path("data/samples.csv")
DE = Path("results/de_paired.csv")
FIG = Path("figures")

MIN_FPKM = 1.0
MIN_SAMPLES = 18

UP = ["CEACAM5", "COL11A1", "MMP7", "TESC"]
DOWN = ["CA1", "CA4", "GUCA2A"]

MONTHS = {
    "jan": "JAN", "feb": "FEB", "mar": "MARCH", "apr": "APR", "may": "MAY",
    "jun": "JUNE", "jul": "JULY", "aug": "AUG", "sep": "SEPT", "oct": "OCT",
    "nov": "NOV", "dec": "DEC",
}


def fix_gene_name(name):
    """Same repair as 02, so the matrix index matches the results table."""
    m = re.fullmatch(r"(\d{1,2})-([A-Za-z]{3})", str(name).strip())
    if m:
        month = MONTHS.get(m.group(2).lower())
        if month:
            return month + str(int(m.group(1)))
    return name


def tissue_code(value):
    s = str(value).strip().lower()
    if s in {"1", "primary", "primary tumour", "primary tumor", "tumour", "tumor"}:
        return 1
    if s in {"2", "normal", "normal colon"}:
        return 2
    if s in {"3", "metastasis", "liver metastasis", "met"}:
        return 3
    return None


res = pd.read_csv(DE)

# ---- marker check -------------------------------------------------------
expected = {g: "up" for g in UP} | {g: "down" for g in DOWN}
rows = []
for gene, want in expected.items():
    hit = res[res["gene"] == gene]
    if hit.empty:
        rows.append({"gene": gene, "expected": want, "found": False,
                     "log2fc": np.nan, "fdr": np.nan, "correct": False})
        continue
    r = hit.iloc[0]
    correct = (r["log2fc"] > 0) == (want == "up") and r["fdr"] < 0.05
    rows.append({"gene": gene, "expected": want, "found": True,
                 "log2fc": r["log2fc"], "fdr": r["fdr"], "correct": bool(correct)})

markers = pd.DataFrame(rows)
markers.to_csv("results/marker_check.csv", index=False)
print(markers.to_string(index=False))
print(f"\n{int(markers['correct'].sum())} of {len(markers)} markers where the literature puts them")

# ---- rebuild the same matrix 02 used ------------------------------------
key = pd.read_csv(KEY)
fpkm = pd.read_csv(MATRIX, index_col=0)
fpkm.index = [fix_gene_name(g) for g in fpkm.index]
fpkm = fpkm[~fpkm.index.duplicated(keep="first")]
fpkm = fpkm[(fpkm >= MIN_FPKM).sum(axis=1) >= MIN_SAMPLES]
log = np.log2(fpkm + 1)

key["patient"] = key["patient"].astype(str)
key["code"] = key["tissue"].map(tissue_code)
if key["code"].isna().any():
    raise ValueError("unrecognised tissue labels: "
                     + ", ".join(sorted(key.loc[key["code"].isna(), "tissue"].unique())))
tumour = key[key["code"] == 1].set_index("patient")["token"]
normal = key[key["code"] == 2].set_index("patient")["token"]
patients = sorted(set(tumour.index) & set(normal.index))

FIG.mkdir(exist_ok=True)

try:
    # ---- volcano --------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 5.5), dpi=200)
    sig = res["fdr"] < 0.05
    ax.scatter(res.loc[~sig, "log2fc"], -np.log10(res.loc[~sig, "fdr"]),
               s=4, c="#c9c9c9", linewidths=0, label="not significant")
    ax.scatter(res.loc[sig & (res["log2fc"] > 0), "log2fc"],
               -np.log10(res.loc[sig & (res["log2fc"] > 0), "fdr"]),
               s=4, c="#c0392b", linewidths=0, label="up in tumour")
    ax.scatter(res.loc[sig & (res["log2fc"] < 0), "log2fc"],
               -np.log10(res.loc[sig & (res["log2fc"] < 0), "fdr"]),
               s=4, c="#2471a3", linewidths=0, label="down in tumour")
    for gene in UP + DOWN:
        hit = res[res["gene"] == gene]
        if not hit.empty:
            r = hit.iloc[0]
            ax.annotate(gene, (r["log2fc"], -np.log10(r["fdr"])),
                        fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.axhline(-np.log10(0.05), ls="--", lw=0.7, c="k")
    ax.set_xlabel("log2 fold change (tumour / normal)")
    ax.set_ylabel("-log10 FDR")
    ax.set_title("Colorectal tumour vs matched normal colon\nGSE50760, 18 patients")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(FIG / "volcano.png")
    plt.close(fig)
    print("wrote", FIG / "volcano.png")

    # ---- heatmap of the top 50 -----------------------------------------
    top = [g for g in res.nsmallest(50, "fdr")["gene"] if g in log.index]
    cols = [tumour[p] for p in patients] + [normal[p] for p in patients]
    data = log.loc[top, cols]
    print("\nheatmap input:", data.shape, "NaNs:", int(data.isna().to_numpy().sum()))
    print(data.iloc[:3, :4].to_string())

    raw = data.to_numpy(dtype=float)
    mu = np.nanmean(raw, axis=1, keepdims=True)
    sd = np.nanstd(raw, axis=1, keepdims=True)
    sd[~np.isfinite(sd) | (sd == 0)] = np.nan
    z = (raw - mu) / sd
    print("z range:", float(np.nanmin(z)), "to", float(np.nanmax(z)))

    fig, ax = plt.subplots(figsize=(8, 9), dpi=200)
    sns.heatmap(z, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                xticklabels=False, yticklabels=top,
                cbar_kws={"label": "row z-score"}, ax=ax)
    ax.axvline(len(patients), color="k", lw=1.5)
    ax.set_title("Top 50 genes by FDR\ntumour (left) vs normal colon (right)")
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(FIG / "heatmap_top50.png")
    plt.close(fig)
    print("wrote", FIG / "heatmap_top50.png")

except Exception as exc:
    print("figures failed:", exc)
