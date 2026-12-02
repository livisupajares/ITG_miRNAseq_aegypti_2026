# miRNA differential expression in *Aedes aegypti* infected with CHIKV

This repository holds the differential-expression (DE) step of a small-RNA-seq
study: how chikungunya virus (CHIKV) infection changes miRNA levels in
*Ae. aegypti* mosquitoes at 3 and 5 days post infection (dpi), and whether that
change differs between the two time points. Each miRNA is tested with two
methods, **edgeR** and **DESeq2**. The whole analysis is run twice, to check
whether the results depend on three CHIKV mosquitoes whose infection was not
confirmed.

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

### Time point = extraction day

RNA was extracted on the day of each time point: exactly 3 days and exactly 5
days post injection. Each time point is therefore also its own extraction batch,
and the two cannot be separated: any difference between all 3 dpi and all 5 dpi
samples is part biology (time since infection) and part processing (extraction
day). The data show such a difference: the 3 dpi libraries have 2-3 times more
usable reads than the 5 dpi libraries (see "Library depth by time point").

The analysis is designed around this. Every test compares samples **extracted
on the same day**, or compares two such within-day differences, so the
extraction-day effect cancels out:

| Contrast | What it asks | Extraction day effect |
|---|---|---|
| `CHIKV_vs_control_3dpi` | Does infection change the miRNA at 3 dpi? | cancels (all 3 dpi) |
| `CHIKV_vs_control_5dpi` | Does infection change the miRNA at 5 dpi? | cancels (all 5 dpi) |
| `infection_effect_5dpi_vs_3dpi` | Is the infection effect different at 5 dpi than at 3 dpi? (CHIKV5 − control5) − (CHIKV3 − control3) | cancels (each half is within one day) |

The script does **not** compare 5 dpi with 3 dpi directly (for example CHIKV
5 dpi vs CHIKV 3 dpi): that comparison would mix the time effect with the
extraction-day effect, and no analysis can separate them with this design.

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
   group design (`~ 0 + group`), with `alpha = 0.05`.
7. **Three contrasts in each run** (see "Time point = extraction day"): CHIKV
   vs control at 3 dpi, CHIKV vs control at 5 dpi, and the difference between
   the two infection effects. Both methods use the same design (one
   coefficient per group, `~ 0 + group`) and the same contrast vectors.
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
│   │   ├── DE_infection_effect_5dpi_vs_3dpi.csv  # does the effect differ by time point?
│   │   ├── significant_both_methods.csv      # "both" calls, all three contrasts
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

Fold changes are log2(CHIKV / control). In
`DE_infection_effect_5dpi_vs_3dpi.csv` the "fold change" is the 5 dpi log2FC
minus the 3 dpi log2FC: negative means the miRNA is lower in infected mosquitoes,
relative to controls, at 5 dpi than at 3 dpi.

## Results (count table `miRNAs_expressed_all_samples_1796236028.csv`)

### Calls per run (FDR < 0.05)

| Run | Contrast | both | edgeR only | DESeq2 only | Spearman ρ (edgeR vs DESeq2 log2FC) |
|---|---|---|---|---|---|
| main | 3 dpi | 20 | 9 | 1 | 0.98 |
| main | 5 dpi | 3 | 0 | 1 | 0.97 |
| sensitivity | 3 dpi | 18 | 7 | 4 | 1.00 |
| sensitivity | 5 dpi | 1 | 0 | 0 | 0.98 |
| main | 5 dpi vs 3 dpi effect | 7 | 0 | 8 | 0.97 |
| sensitivity | 5 dpi vs 3 dpi effect | 7 | 1 | 0 | 0.98 |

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

Infection effects that differ between time points (robust in both runs;
log2FC is the difference, 5 dpi effect minus 3 dpi effect, edgeR, main run):

| miRNA | Difference | FDR | Effect at 3 dpi | Effect at 5 dpi |
|---|---|---|---|---|
| aae-miR-10-5p | −6.41 | 1.2 × 10⁻⁶ | up (+3.41) | down (−3.00) |
| aae-miR-10-3p | −7.31 | 0.0042 | not significant (+2.22) | down (−5.09) |
| aae-miR-1174-3p | −2.37 | 0.028 | up (+3.35) | not significant (+0.98) |
| aae-miR-184-3p | −2.25 | 0.028 | up (+2.15) | not significant (−0.11) |
| aae-miR-2796-3p | +10.40 | 0.022 | down (−8.77) | not significant (+1.63) |

The clearest result is aae-miR-10: both arms switch from up (or unchanged) at
3 dpi to down at 5 dpi in infected mosquitoes. aae-miR-1174-3p and
aae-miR-184-3p rise early and return to control levels by 5 dpi.
aae-miR-2796-3p rests on very low counts in the CHIKV 3 dpi libraries (see
the caveat below).

At 5 dpi the main run also calls aae-miR-10-5p (down) and aae-miR-1175-3p
(up), but the sensitivity run does not.

None of the six novel miRNAs is differentially expressed in either contrast or
run. The lowest FDR among them was 0.12, for aae-miR-novel-4-5p and
aae-miR-novel-6-3p at 3 dpi.

### Library depth by time point

All samples were sequenced to a similar total depth (4.7–24 million reads), but
the share of usable reads differs by extraction day (`mapper.pl` and
`quantifier.pl` logs):

| Group | Reads mapped to the genome | Reads assigned to miRNAs |
|---|---|---|
| Control 3 dpi | 16–32 % | 3.3–7.8 % |
| CHIKV 3 dpi | 17–19 % | 2.8–5.7 % |
| Control 5 dpi | 5.5–10 % | 0.7–2.1 % |
| CHIKV 5 dpi | 4.6–11.5 % | 1.2–3.3 % |

The split follows the extraction day, not the virus. It does not bias the three
contrasts, which compare samples within an extraction day (or differences
within days), and TMM / median-of-ratios normalisation corrects for library
size. Whether it comes from RNA quality, input amount or library preparation
could be checked with the RNA integrity (RIN / Bioanalyzer) records and the
read-length distributions in the FastQC reports.

### Caveat: miRNAs with near-zero counts

Within 3 dpi, three controls (C01, C04, C05) have the deepest miRNA libraries
(1.0–1.9 million reads, against 0.47–0.72 million for the CHIKV 3 dpi samples).
The largest 3 dpi fold changes (aae-miR-317-5p, aae-miR-2796-3p, aae-miR-12-3p,
log2FC −8 to −10) come from miRNAs with tens to thousands of reads in the
controls and 0 reads in all three CHIKV 3 dpi samples. Such all-or-nothing
patterns give very large, unstable fold changes; treat these miRNAs as
candidates to confirm (for example by RT-qPCR) rather than as measured effect
sizes. The same applies to aae-miR-2796-3p in the time-point comparison.

## Software

R with edgeR, DESeq2, ggplot2, ggrepel and patchwork. The exact versions are
written to `results/sessionInfo.txt` each time the script runs.
