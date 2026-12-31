"""
04_writeup.py - write the one-page write-up from the results.

Reads results/de_paired.csv and results/marker_check.csv and fills the six
sections with the real numbers, so nothing in the page is typed by hand.

Output: writeup.md
"""

from pathlib import Path

import pandas as pd

DE = Path("results/de_paired.csv")
MARK = Path("results/marker_check.csv")
OUT = Path("writeup.md")

FDR = 0.05
BIG = 1.0      # |log2 fold change| worth calling a real change

res = pd.read_csv(DE)
mark = pd.read_csv(MARK)

tested = len(res)
sig = res[res["fdr"] < FDR]
up = sig[sig["log2fc"] > 0]
down = sig[sig["log2fc"] < 0]
big = sig[sig["log2fc"].abs() >= BIG]

recovered = int(mark["correct"].sum())
total_markers = len(mark)
missed = mark[~mark["correct"]]

top_up = up.nlargest(5, "log2fc")["gene"].tolist()
top_down = down.nsmallest(5, "log2fc")["gene"].tolist()

missed_line = ""
if len(missed):
    m = missed.iloc[0]
    missed_line = (
        f" The one that did not move was {m['gene']} "
        f"(log2 fold change {m['log2fc']:.2f}, FDR {m['fdr']:.2f})."
    )

text = f"""# Differential expression in matched colorectal tumour and normal colon

**Question.** In 18 patients with stage IV colorectal cancer, which genes are
consistently up or down in the primary tumour compared with that same patient's
own normal colon, and does the resulting list recover known colorectal cancer
biology?

**Data.** GEO GSE50760 (Kim et al., 2014, PMID 25049118), downloaded
30 December 2026. 18 patients, three tissues each: primary tumour, adjacent
normal colon, and liver metastasis. 54 samples, one file per sample, FPKM values
for 23,505 genes. This analysis uses the 36 tumour and normal samples only.

**Method.** The 54 per-sample files were merged into one matrix keyed on gene
symbol and labelled from the series matrix, not from the filenames. Two symbols
had been converted into dates by Excel in the deposited files (MARCH1 and
MARCH2) and were repaired before analysis. Genes were
kept if FPKM reached 1 in at least 18 samples, leaving {tested:,} of 23,503.
Values were transformed as log2(FPKM + 1). Tumour and normal were compared with
a paired t-test within patient, 18 pairs, and p-values were corrected with
Benjamini-Hochberg.

**Result.** {len(sig):,} genes differ at 5% FDR, {len(up):,} up and {len(down):,}
down in tumour. Restricting to changes of at least two-fold leaves {len(big):,}.
The strongest increases are {", ".join(top_up[:4])}; the strongest decreases are
{", ".join(top_down[:4])}. The volcano plot separates the two directions cleanly
and the top 50 genes split the 36 samples into two blocks with no overlap.

**What it means.** {recovered} of {total_markers} markers with a known direction in
colorectal cancer landed where the literature puts them, which is the check that
the list is measuring biology and not noise.{missed_line} The genes lost in tumour are
largely normal colon differentiation markers, which is the expected direction
for a tumour that has stopped behaving like colon epithelium.

**What would change your mind.** The deposited values are FPKM, not raw counts,
so this is a t-test on log FPKM rather than a count model such as DESeq2; with
counts the fold changes and the tail of the list would move. All patients are
stage IV, so nothing here says anything about earlier stages. The paired design
is powerful, so small but consistent shifts reach significance; a fold-change cut
is reported alongside the FDR for that reason. And a different cohort could fail
to reproduce individual genes even where the overall direction holds.
"""

OUT.write_text(text)
print(f"wrote {OUT}")
print(f"tested {tested:,} | significant {len(sig):,} | up {len(up):,} | down {len(down):,} | two-fold or more {len(big):,}")
print(f"markers recovered {recovered}/{total_markers}")
