# miRNA differential expression in *Aedes aegypti* infected with CHIKV

This repository holds the differential-expression (DE) step of a small-RNA-seq
study: how chikungunya virus (CHIKV) infection changes miRNA levels in
*Ae. aegypti* mosquitoes at 3 and 5 days post infection (dpi). Each miRNA is
tested with two methods, **edgeR** and **DESeq2**. The whole analysis is run
twice, to check whether the results depend on three CHIKV mosquitoes whose
infection was not confirmed.

## Contents

| File | What it is |
|---|---|
| `02_DE_edgeR_DESeq2.R` | The analysis script. It runs both analyses, writes every table and figure, and compares the two runs. |
| `metadata.csv` | One row per sample: `code`, `virus`, `dpi`, `ffa` (infection confirmed by focus-forming assay), `replicate`. |
| `miRNAs_expressed_all_samples_1796236028.csv` | miRNA read counts per sample from miRDeep2's `quantifier.pl` (see "Where the counts come from"). |
| `results/` | Created by the script (see "Outputs"). |

## How to run

1. Install the packages once, in R:
   ```r
   install.packages(c("BiocManager", "ggplot2", "ggrepel", "patchwork"))
   BiocManager::install(c("edgeR", "DESeq2"))
   ```
2. Open `ITG_miRNAseq_aegypti_2026.Rproj` in RStudio, so that the working
   directory is this folder.
3. Run `source("02_DE_edgeR_DESeq2.R")`. It takes under a minute and needs
   very little memory.

The settings are at the top of the script: the count file, `metadata.csv`, the
FDR cutoff (0.05) and the two runs.

## Samples

| Group | 3 dpi | 5 dpi |
|---|---|---|
| Control | C01–C05 | C06–C10 |
| CHIKV, infection confirmed by FFA | K01, K04, K05 | K06, K07, K09, K10, K11 |
| CHIKV, not confirmed by FFA | K02, K03 | K08 |
| ZIKV | Z01 | Z06 |

ZIKV has one mosquito per time point, so no statistical test is possible; it is
left out of both runs.

## Where the counts come from

1. Reads were collapsed and mapped to the AaegL5 genome. `miRDeep2.pl` then
   predicted novel miRNAs, using *Ae. aegypti* (aae) and *Anopheles gambiae*
   (aga) mature miRNAs from miRBase v23.1.
2. The 251 novel predictions were filtered, reviewed by hand and named. Six
   novel miRNAs were kept: `aae-miR-novel-1` to `aae-miR-novel-6`.
3. The six novel hairpins and their matures were appended to the aae miRBase
   precursor and mature files: 163 precursors and 253 matures. These are
   `aae-pre-mirbase-v23_plus_novel.fa` (md5 `baecb3fe7d15591aca529c16a14b53ee`)
   and `aae-mature-mirbase-v23_plus_novel.fa`
   (md5 `68dceaf04b37b7d40063cd30a435f31d`).
4. `quantifier.pl -p aae-pre-mirbase-v23_plus_novel.fa -m aae-mature-mirbase-v23_plus_novel.fa -P -r reads_collapsed.fa`
   counted the reads on every mature miRNA. All 253 matures mapped to their
   precursors.

> **Warning, the precursor file must be full length.** miRBase's `hairpin.fa`
> wraps sequences over several lines. Extracting entries with `grep -A 1` keeps
> only the first line, which cuts every precursor to 70 nt. A count table made
> from such a file silently loses about a third of the matures (here, 86 of
> 253, among them aae-miR-184-3p and aae-miR-281-3p). Linearise the FASTA
> before `grep`, and check with `seqkit stats` that the longest precursor is
> well over 70 nt (here: 51–190 nt).

## What the script does

1. **Reads the count table.** It uses only the raw count columns (`C01` …
   `Z06`), not quantifier's `(norm)` columns. A mature miRNA that sits on several
   precursor copies (for example aae-miR-9a-5p on aae-mir-9a-1 and aae-mir-9a-2)
   appears on several rows that count the same reads, so one row per mature is
   kept. Two names had copies with different counts (aae-miR-276-2-5p,
   aae-miR-2944b-3p); the larger is kept and the script prints a message.
2. **Reads `metadata.csv`** and checks that every sample in the count table has
   a metadata row.
3. **Chooses the samples for each run:**
   - `main`: controls plus CHIKV mosquitoes with `ffa == TRUE` (K02, K03 and
     K08 left out). Per group: control 3 dpi 5, CHIKV 3 dpi 3, control 5 dpi 5,
     CHIKV 5 dpi 5.
   - `sensitivity`: controls plus every CHIKV mosquito. Per group: 5, 5, 5, 6.
4. **Filters low-count miRNAs** with edgeR's `filterByExpr`. The same miRNAs go
   to both methods: 100 of 253 in `main`, 90 in `sensitivity`.
5. **edgeR:** TMM normalisation, `estimateDisp`, then a quasi-likelihood F-test
   (`glmQLFit`, `glmQLFTest`) on a design with one coefficient per group.
6. **DESeq2:** median-of-ratios normalisation and a Wald test, on the same
   group design (`~ group`), with `alpha = 0.05`.
7. **Two contrasts in each run:** CHIKV vs control at 3 dpi, and CHIKV vs
   control at 5 dpi.
8. **Combines the methods.** A miRNA is called **"both"** when edgeR FDR < 0.05,
   DESeq2 adjusted p < 0.05, and the two agree on the direction of change.
9. **Compares the runs.** A miRNA is **robust** when it is "both" in the
   `main` run and in the `sensitivity` run.

## Outputs

```
results/
├── main/                       # FFA-confirmed CHIKV only
│   ├── tables/
│   │   ├── samples_used.csv                  # metadata + used / why left out
│   │   ├── DE_CHIKV_vs_control_3dpi.csv      # every tested miRNA, both methods
│   │   ├── DE_CHIKV_vs_control_5dpi.csv
│   │   ├── significant_both_methods.csv      # "both" calls, both contrasts
│   │   └── normalised_log2CPM_edgeR.csv      # TMM log2 CPM of tested miRNAs
│   └── figures/
│       ├── 01_library_sizes.png              # reads assigned to miRNAs per sample
│       ├── 02_PCA_DESeq2.png                 # PCA of variance-stabilised counts
│       ├── 03_MDS_edgeR.png                  # edgeR MDS plot
│       ├── 04_volcano.png                    # volcano plot per contrast
│       ├── 05_edgeR_vs_DESeq2_fold_changes.png
│       ├── 06_heatmap_significant.png        # z-scored log2 CPM of "both" miRNAs
│       └── 07_calls_per_method.png           # edgeR only / DESeq2 only / both
├── sensitivity/                # all CHIKV; same files as main/
├── comparison/
│   ├── main_vs_sensitivity_all_miRNAs.csv
│   ├── robust_miRNAs_both_runs.csv           # "both" in main and in sensitivity
│   └── 08_main_vs_sensitivity.png
└── sessionInfo.txt                           # R and package versions
```

Columns of `DE_*.csv`:

| Column | Meaning |
|---|---|
| `logCPM`, `logFC_edgeR`, `PValue_edgeR`, `FDR_edgeR` | edgeR |
| `baseMean`, `log2FC_DESeq2`, `pvalue_DESeq2`, `padj_DESeq2` | DESeq2 |
| `sig_edgeR`, `sig_DESeq2`, `same_direction`, `call` | the combined call |
| `direction` | up or down in CHIKV |

Fold changes are log2(CHIKV / control).

## Results (count table `miRNAs_expressed_all_samples_1796236028.csv`)

### Calls per run (FDR < 0.05)

| Run | Contrast | both | edgeR only | DESeq2 only | Spearman ρ (edgeR vs DESeq2 log2FC) |
|---|---|---|---|---|---|
| main | 3 dpi | 20 | 9 | 1 | 0.98 |
| main | 5 dpi | 3 | 0 | 1 | 0.97 |
| sensitivity | 3 dpi | 18 | 7 | 4 | 1.00 |
| sensitivity | 5 dpi | 1 | 0 | 0 | 0.98 |

### Robust miRNAs ("both" in both runs)

log2FC and FDR are edgeR's, main run.

| Contrast | miRNA | log2FC | FDR |
|---|---|---|---|
| 5 dpi | aae-miR-10-3p | −5.09 | 0.0066 |
| 3 dpi | aae-miR-1174-3p | 3.35 | 0.00014 |
| 3 dpi | aae-miR-10-5p | 3.41 | 0.0028 |
| 3 dpi | aae-miR-184-3p | 2.15 | 0.0028 |
| 3 dpi | aae-miR-11911-3p | 2.11 | 0.015 |
| 3 dpi | aae-miR-988-5p | 1.58 | 0.015 |
| 3 dpi | aae-miR-11-5p | 1.47 | 0.020 |
| 3 dpi | aae-miR-306-5p | 1.38 | 0.0059 |
| 3 dpi | aae-bantam-3p | −1.23 | 0.041 |
| 3 dpi | aae-miR-283-5p | −1.24 | 0.043 |
| 3 dpi | aae-miR-276-3p | −2.19 | 0.0028 |
| 3 dpi | aae-miR-275-3p | −2.42 | 0.0028 |
| 3 dpi | aae-miR-13-3p | −6.08 | 0.0028 |
| 3 dpi | aae-miR-2796-3p | −8.77 | 0.014 |
| 3 dpi | aae-miR-317-5p | −9.71 | 0.014 |

At 5 dpi the main run also calls aae-miR-10-5p (down) and aae-miR-1175-3p
(up), but the sensitivity run does not.

None of the six novel miRNAs is differentially expressed in either contrast or
run. The lowest FDR among them was 0.12, for aae-miR-novel-4-5p and
aae-miR-novel-6-3p at 3 dpi.

### Caveat: the 3 dpi controls

Treat the 3 dpi contrast as exploratory.

- **Library depth.** Controls C01–C05 have far more reads assigned to miRNAs
  than the other samples (0.6–1.9 million vs 0.06–0.7 million; figure
  `01_library_sizes.png`).
- **PCA.** C01–C05 sit together on one side of PC1 (31 % of variance in the
  main run, `02_PCA_DESeq2.png`).

So the 3 dpi comparison (C01–C05 vs K01, K04, K05) partly compares deep with
shallow libraries. The strongest 3 dpi "decreases" (aae-miR-317-5p,
aae-miR-2796-3p, aae-miR-12-3p, log2FC −8 to −10) are miRNAs counted in
C01–C05 but at or near zero in the CHIKV 3 dpi libraries. That pattern is
expected from a depth difference, not only from infection.

The 5 dpi contrast compares libraries of similar depth, so its result
(aae-miR-10-3p down in CHIKV) is the more reliable one. Whether C01–C05 were
extracted or sequenced as a separate batch should be checked in the lab
records.

## Software

R with edgeR, DESeq2, ggplot2, ggrepel and patchwork. The exact versions are
written to `results/sessionInfo.txt` each time the script runs.
