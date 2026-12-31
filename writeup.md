# Differential expression in matched colorectal tumour and normal colon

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
kept if FPKM reached 1 in at least 18 samples, leaving 13,442 of 23,503.
Values were transformed as log2(FPKM + 1). Tumour and normal were compared with
a paired t-test within patient, 18 pairs, and p-values were corrected with
Benjamini-Hochberg.

**Result.** 6,453 genes differ at 5% FDR, 3,542 up and 2,911
down in tumour. Restricting to changes of at least two-fold leaves 847.
The strongest increases are DPEP1, CST1, SNORA18, MMP1; the strongest decreases are
CA1, AQP8, CLCA4, CA7. The volcano plot separates the two directions cleanly
and the top 50 genes split the 36 samples into two blocks with no overlap.

**What it means.** 6 of 7 markers with a known direction in
colorectal cancer landed where the literature puts them, which is the check that
the list is measuring biology and not noise. The one that did not move was CEACAM5 (log2 fold change -0.18, FDR 0.75). The genes lost in tumour are
largely normal colon differentiation markers, which is the expected direction
for a tumour that has stopped behaving like colon epithelium.

**What would change your mind.** The deposited values are FPKM, not raw counts,
so this is a t-test on log FPKM rather than a count model such as DESeq2; with
counts the fold changes and the tail of the list would move. All patients are
stage IV, so nothing here says anything about earlier stages. The paired design
is powerful, so small but consistent shifts reach significance; a fold-change cut
is reported alongside the FDR for that reason. And a different cohort could fail
to reproduce individual genes even where the overall direction holds.
