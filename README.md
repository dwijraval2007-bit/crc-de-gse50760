# 6,453 genes differ between colorectal tumour and matched normal colon, in 18 patients

Differential expression of GEO [GSE50760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760) in Python. 18 patients, each primary tumour compared against that same patient's adjacent normal colon as a paired sample. 6,453 genes at 5% FDR, 847 of them changing at least two-fold, and 6 of 7 known colorectal cancer markers land where the literature puts them.

**Read the one-page write-up: [writeup.md](writeup.md)**

![Volcano plot](figures/volcano.png)

## How to run

```
python -m pip install pandas numpy scipy matplotlib seaborn
python 01_load.py     # merge the 54 per-sample files into one matrix
python 02_stats.py    # filter, log2, paired t-test, Benjamini-Hochberg
python 03_figures.py  # marker check, volcano, heatmap
python 04_writeup.py  # write the one-pager from the results
```

## Files

| file | what it does |
|---|---|
| `01_load.py` | merges the 54 per-sample FPKM files into one gene x sample matrix |
| `02_stats.py` | expression filter, log2, paired t-test within patient, BH correction |
| `03_figures.py` | known-marker check, volcano plot, top-50 heatmap |
| `04_writeup.py` | generates `writeup.md` from the results, so no number is typed by hand |
| `data/samples.csv` | which sample is which patient and tissue, from the GEO series matrix |
| `results/de_paired.csv` | every gene tested, with log2 fold change, t, p and FDR |
| `figures/` | volcano and heatmap |
| `writeup.md` | the one-page write-up |

## Limits

The deposited values are FPKM, not raw counts, so this is a t-test on log FPKM rather than a count model like DESeq2. All patients are stage IV. The paired design is powerful, so small but consistent shifts reach significance, which is why the two-fold count is reported next to the FDR.
