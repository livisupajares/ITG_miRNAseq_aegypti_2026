# =============================================================================
# 02_DE_edgeR_DESeq2.R
#
# Differential expression of miRNAs in Aedes aegypti: CHIKV-infected vs control
# mosquitoes at 3 and 5 days post infection (dpi), tested with edgeR and DESeq2.
#
# Three questions (contrasts), all asked within extraction days, because RNA
# was extracted exactly at 3 dpi and at 5 dpi (time point = extraction batch):
#   1. CHIKV vs control at 3 dpi
#   2. CHIKV vs control at 5 dpi
#   3. Is the infection effect different at 5 dpi than at 3 dpi?
#      (CHIKV5 - control5) - (CHIKV3 - control3)
#
# The script runs the whole analysis TWICE:
#   1. main         : CHIKV mosquitoes confirmed infected by focus-forming assay
#                     (ffa == TRUE in metadata.csv). K02, K03 and K08 are left out.
#   2. sensitivity  : every CHIKV-exposed mosquito, confirmed or not.
# If a miRNA is significant in both runs, the result does not depend on the
# three unconfirmed mosquitoes.
#
# Inputs (in the project folder, next to this script):
#   - miRNAs_expressed_all_samples_<id>.csv : count table from quantifier.pl,
#     made with the full-length (non-truncated) miRBase precursor file
#   - metadata.csv : one row per sample (code, virus, dpi, ffa, replicate)
#
# Outputs (written to results/):
#   results/main/          tables/ and figures/ for run 1
#   results/sensitivity/   tables/ and figures/ for run 2
#   results/comparison/    how the two runs agree
#   results/sessionInfo.txt
#
# Run it from the project folder (open ITG_miRNAseq_aegypti_2026.Rproj in
# RStudio, or setwd() to this folder) with:  source("02_DE_edgeR_DESeq2.R")
# =============================================================================

# ---- 0. Packages --------------------------------------------------------------
# Install once (uncomment, run, comment again):
# install.packages(c("BiocManager", "ggplot2", "ggrepel", "patchwork"))
# BiocManager::install(c("edgeR", "DESeq2"))
suppressPackageStartupMessages({
  library(edgeR)      # TMM normalisation + quasi-likelihood F-test
  library(DESeq2)     # median-of-ratios normalisation + Wald test
  library(ggplot2)    # all figures
  library(ggrepel)    # sample / miRNA labels that do not overlap
  library(patchwork)  # side-by-side panels
})

# ---- 1. Settings ----------------------------------------------------------------
counts_file   <- "miRNAs_expressed_all_samples_1796236028.csv"  # quantifier.pl output
metadata_file <- "metadata.csv"
out_dir       <- "results"
fdr_cutoff    <- 0.05     # adjusted p-value (Benjamini-Hochberg) for "significant"

# The two runs: name of the output folder -> keep CHIKV samples with ffa == FALSE?
runs <- c(main = FALSE, sensitivity = TRUE)

# Colours: hue = virus, shade = time point (dark = later). Okabe-Ito palette,
# readable with red-green colour blindness.
group_levels <- c("control_3dpi", "control_5dpi", "CHIKV_3dpi", "CHIKV_5dpi")
group_cols   <- c(control_3dpi = "#56B4E9", control_5dpi = "#0072B2",
                  CHIKV_3dpi   = "#E69F00", CHIKV_5dpi   = "#D55E00")
group_labels <- c(control_3dpi = "Control, 3 dpi", control_5dpi = "Control, 5 dpi",
                  CHIKV_3dpi   = "CHIKV, 3 dpi",   CHIKV_5dpi   = "CHIKV, 5 dpi")
panel_names  <- c(CHIKV_vs_control_3dpi = "CHIKV vs control, 3 dpi",
                  CHIKV_vs_control_5dpi = "CHIKV vs control, 5 dpi",
                  infection_effect_5dpi_vs_3dpi = "Infection effect, 5 dpi vs 3 dpi")
call_levels  <- c("both", "edgeR only", "DESeq2 only", "neither")
call_cols    <- c(both = "black", `edgeR only` = "#CC79A7",
                  `DESeq2 only` = "#009E73", neither = "grey80")

# One ggplot theme for every figure (base text 9 pt, smallest 7 pt in print)
theme_set(theme_classic(base_size = 9) +
          theme(plot.title = element_text(size = 9, hjust = 0),
                legend.title = element_text(size = 8),
                legend.text = element_text(size = 8),
                axis.text = element_text(size = 7, colour = "black"),
                strip.background = element_blank(),
                strip.text = element_text(size = 9, hjust = 0)))
save_fig <- function(p, file, width, height) {
  ggsave(file, p, width = width, height = height, units = "in", dpi = 300, bg = "white")
}

# ---- 2. Read the quantifier table -----------------------------------------------
q <- read.delim(counts_file, check.names = FALSE, comment.char = "")
# Raw counts are the columns named only by sample code (C01, K01, ...).
# The "(norm)" columns are quantifier's reads-per-million and are NOT used.
sample_cols <- grep("^[CKZ][0-9]{2}$", colnames(q), value = TRUE)
raw <- as.matrix(q[, sample_cols])

# A mature miRNA appears once per precursor copy (e.g. aae-miR-9a-5p on
# aae-mir-9a-1 and aae-mir-9a-2). The copies count the same reads, so keep one
# row per mature name. Where copies differ, keep the largest and say so.
by_mature <- split(seq_len(nrow(raw)), q[["#miRNA"]])
differs <- names(by_mature)[vapply(by_mature,
  function(i) nrow(unique(raw[i, , drop = FALSE])) > 1, logical(1))]
if (length(differs)) message("Copies with different counts (largest kept): ",
                             paste(differs, collapse = ", "))
counts_all <- t(vapply(by_mature, function(i) apply(raw[i, , drop = FALSE], 2, max),
                       numeric(length(sample_cols))))
colnames(counts_all) <- sample_cols
storage.mode(counts_all) <- "integer"
cat(nrow(counts_all), "mature miRNAs x", ncol(counts_all), "samples\n")

# ---- 3. Read the sample information ---------------------------------------------
meta_all <- read.csv(metadata_file, stringsAsFactors = FALSE)
meta_all$ffa   <- as.logical(meta_all$ffa)          # "true"/"false" -> TRUE/FALSE
meta_all$virus <- c(control = "control", chikungunya = "CHIKV", zika = "ZIKV")[meta_all$virus]
meta_all$group <- paste(meta_all$virus, paste0(meta_all$dpi, "dpi"), sep = "_")
rownames(meta_all) <- meta_all$code
# Every sample in the count table must have a metadata row, and vice versa
stopifnot(setequal(rownames(meta_all), colnames(counts_all)))
meta_all <- meta_all[colnames(counts_all), ]
# Reads assigned to miRNAs per sample (used for the library-size figure)
meta_all$mirna_reads <- colSums(counts_all)

# ---- 4. One complete analysis (called once per run) -------------------------------
run_de <- function(run_name, keep_unconfirmed) {
  cat("\n================ run:", run_name, "================\n")
  tab_dir <- file.path(out_dir, run_name, "tables")
  fig_dir <- file.path(out_dir, run_name, "figures")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  # 4.1 Choose the samples ------------------------------------------------------
  # ZIKV has one mosquito per time point (no replicates), so it cannot be tested.
  meta <- meta_all
  meta$used <- meta$virus != "ZIKV"
  if (!keep_unconfirmed) meta$used <- meta$used & !(meta$virus == "CHIKV" & !meta$ffa)
  meta$why_left_out <- ifelse(meta$used, "",
                       ifelse(meta$virus == "ZIKV", "ZIKV, no replicates",
                              "CHIKV not confirmed by FFA"))
  write.csv(meta, file.path(tab_dir, "samples_used.csv"), row.names = FALSE)

  m <- meta[meta$used, ]
  m$group <- factor(m$group, levels = group_levels)
  counts <- counts_all[, rownames(m)]
  print(table(m$group))

  # 4.2 Remove miRNAs with too few reads (same set for both methods) -------------
  # filterByExpr keeps a miRNA with a CPM above ~10 reads in the smallest
  # library in at least as many samples as the smallest group.
  y <- DGEList(counts = counts, group = m$group)
  keep <- filterByExpr(y, group = m$group)
  cat(sum(keep), "of", nrow(counts), "miRNAs kept after filterByExpr\n")
  y <- y[keep, , keep.lib.sizes = FALSE]

  # 4.3 edgeR: TMM normalisation, quasi-likelihood F-test -----------------------
  y <- if (exists("normLibSizes")) normLibSizes(y) else calcNormFactors(y)
  design <- model.matrix(~ 0 + group, data = m)   # one coefficient per group
  colnames(design) <- levels(m$group)
  y   <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  # Each time point is also its own extraction day (mosquitoes were extracted
  # exactly 3 or 5 days post injection), so time point and extraction batch are
  # the same thing. The contrasts are built so that the batch cancels out:
  #   - CHIKV_vs_control_3dpi / _5dpi : infected vs control WITHIN one time point
  #     (same extraction day), i.e. the infection effect at that time point.
  #   - infection_effect_5dpi_vs_3dpi : does the infection effect differ between
  #     the two time points? (CHIKV5 - control5) - (CHIKV3 - control3). Each half
  #     is within one extraction day, so the batch difference still cancels.
  # A direct 5 dpi vs 3 dpi comparison (e.g. CHIKV_5dpi - CHIKV_3dpi) is NOT
  # made: it would mix the time effect with the extraction-day effect.
  contrasts <- makeContrasts(
    CHIKV_vs_control_3dpi = CHIKV_3dpi - control_3dpi,
    CHIKV_vs_control_5dpi = CHIKV_5dpi - control_5dpi,
    infection_effect_5dpi_vs_3dpi = (CHIKV_5dpi - control_5dpi) - (CHIKV_3dpi - control_3dpi),
    levels = design)
  edger_res <- lapply(colnames(contrasts), function(cn) {
    tt <- topTags(glmQLFTest(fit, contrast = contrasts[, cn]), n = Inf, sort.by = "none")$table
    data.frame(miRNA = rownames(tt), logCPM = tt$logCPM, logFC_edgeR = tt$logFC,
               PValue_edgeR = tt$PValue, FDR_edgeR = tt$FDR)
  })
  names(edger_res) <- colnames(contrasts)
  logcpm <- cpm(y, log = TRUE, prior.count = 2)   # TMM-normalised log2 CPM, for the heatmap
  write.csv(data.frame(miRNA = rownames(logcpm), round(logcpm, 3), check.names = FALSE),
            file.path(tab_dir, "normalised_log2CPM_edgeR.csv"), row.names = FALSE)

  # 4.4 DESeq2: median-of-ratios normalisation, Wald test ------------------------
  # Same design as edgeR (one coefficient per group), so the same contrast
  # vectors can be used in both methods.
  dds <- DESeqDataSetFromMatrix(countData = counts[keep, ], colData = m, design = ~ 0 + group)
  dds <- suppressMessages(DESeq(dds))
  deseq_res <- lapply(colnames(contrasts), function(cn) {
    cvec <- contrasts[, cn]
    names(cvec) <- paste0("group", names(cvec))        # DESeq2 coefficient names
    cvec <- cvec[resultsNames(dds)]                     # same order as the coefficients
    r <- results(dds, contrast = unname(cvec), alpha = fdr_cutoff)
    data.frame(miRNA = rownames(r), baseMean = r$baseMean, log2FC_DESeq2 = r$log2FoldChange,
               pvalue_DESeq2 = r$pvalue, padj_DESeq2 = r$padj)
  })
  names(deseq_res) <- colnames(contrasts)
  # Variance-stabilised values for the PCA. vst() needs >= 1000 rows, so the
  # full varianceStabilizingTransformation() is used on this small miRNA set.
  vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

  # 4.5 Combine the two methods -------------------------------------------------
  # "both" = significant in edgeR AND DESeq2 with the same direction of change.
  de <- lapply(names(edger_res), function(cn) {
    x <- merge(edger_res[[cn]], deseq_res[[cn]], by = "miRNA")
    x$sig_edgeR  <- x$FDR_edgeR < fdr_cutoff
    x$sig_DESeq2 <- !is.na(x$padj_DESeq2) & x$padj_DESeq2 < fdr_cutoff
    x$same_direction <- sign(x$logFC_edgeR) == sign(x$log2FC_DESeq2)
    x$call <- ifelse(x$sig_edgeR & x$sig_DESeq2 & x$same_direction, "both",
              ifelse(x$sig_edgeR, "edgeR only",
              ifelse(x$sig_DESeq2, "DESeq2 only", "neither")))
    x$direction <- if (startsWith(cn, "infection_effect")) {
      ifelse(x$logFC_edgeR > 0, "CHIKV effect more positive at 5 dpi",
                                "CHIKV effect more positive at 3 dpi")
    } else ifelse(x$logFC_edgeR > 0, "up in CHIKV", "down in CHIKV")
    x$contrast <- cn
    x <- x[order(x$FDR_edgeR), ]
    write.csv(x, file.path(tab_dir, paste0("DE_", cn, ".csv")), row.names = FALSE)
    cat("\n==", cn, "==\n"); print(table(factor(x$call, levels = call_levels)))
    cat("Spearman correlation of log2 fold changes (edgeR vs DESeq2):",
        round(cor(x$logFC_edgeR, x$log2FC_DESeq2, method = "spearman"), 3), "\n")
    x
  })
  de <- do.call(rbind, de)
  de$call <- factor(de$call, levels = call_levels)
  de$panel <- factor(panel_names[de$contrast], levels = panel_names)
  write.csv(de[de$call == "both", ], file.path(tab_dir, "significant_both_methods.csv"),
            row.names = FALSE)

  # ---- 5. Figures for this run ---------------------------------------------------
  n_lab <- paste0("Mosquitoes per group: ",
                  paste(group_labels, "=", table(m$group)[group_levels], collapse = "; "))

  # 5.1 Library sizes: reads assigned to miRNAs per sample (all 23 samples).
  # Samples left out of this run are drawn as open bars.
  ls <- meta
  ls$code <- factor(ls$code, levels = ls$code[order(ls$group, ls$code)])
  ls$fill_group <- ifelse(ls$virus == "ZIKV", NA, ls$group)
  p_lib <- ggplot(ls, aes(code, mirna_reads / 1e3)) +
    geom_col(data = ls[ls$used, ], aes(fill = group), width = 0.75) +
    geom_col(data = ls[!ls$used, ], aes(colour = fill_group), fill = "white",
             width = 0.75, linewidth = 0.4, show.legend = FALSE) +
    scale_fill_manual(values = group_cols, labels = group_labels, breaks = group_levels,
                      name = NULL, drop = FALSE) +
    scale_colour_manual(values = group_cols, na.value = "grey40") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Reads assigned to miRNAs (thousands)",
         title = "Reads assigned to miRNAs per sample (library size)",
         caption = "Open bars: left out of this run (ZIKV, or CHIKV not confirmed by FFA).") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "top", plot.caption = element_text(size = 7, hjust = 0))
  save_fig(p_lib, file.path(fig_dir, "01_library_sizes.png"), 7.2, 3.4)

  # 5.2 PCA of variance-stabilised counts (DESeq2)
  pc <- prcomp(t(assay(vsd)))
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
  pcd <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], sample = colnames(vsd), group = m$group)
  p_pca <- ggplot(pcd, aes(PC1, PC2, colour = group)) +
    geom_point(size = 2.2) +
    geom_text_repel(aes(label = sample), size = 2.5, show.legend = FALSE, seed = 1,
                    min.segment.length = 0.2) +
    scale_colour_manual(values = group_cols, labels = group_labels, name = NULL) +
    labs(x = paste0("PC1 (", ve[1], "% of variance)"), y = paste0("PC2 (", ve[2], "% of variance)"),
         title = "Samples by miRNA profile (PCA, variance-stabilised counts)") +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  save_fig(p_pca, file.path(fig_dir, "02_PCA_DESeq2.png"), 5, 3.6)

  # 5.3 MDS (edgeR): distances from the top log-fold-changes between samples
  md <- plotMDS(y, plot = FALSE)
  mdd <- data.frame(dim1 = md$x, dim2 = md$y, sample = colnames(y), group = m$group)
  p_mds <- ggplot(mdd, aes(dim1, dim2, colour = group)) +
    geom_point(size = 2.2) +
    geom_text_repel(aes(label = sample), size = 2.5, show.legend = FALSE, seed = 1,
                    min.segment.length = 0.2) +
    scale_colour_manual(values = group_cols, labels = group_labels, name = NULL) +
    labs(x = paste0("Leading log2 fold change, dim 1 (", round(100 * md$var.explained[1]), "%)"),
         y = paste0("Leading log2 fold change, dim 2 (", round(100 * md$var.explained[2]), "%)"),
         title = "Samples by miRNA profile (edgeR MDS)")
  save_fig(p_mds, file.path(fig_dir, "03_MDS_edgeR.png"), 5, 3.6)

  # 5.4 Volcano plots (edgeR fold change and FDR, coloured by the combined call)
  top_lab <- do.call(rbind, lapply(split(de, de$contrast), function(x) {
    s <- x[x$call == "both", ]; head(s[order(s$FDR_edgeR), ], 8) }))
  p_vol <- ggplot(de, aes(logFC_edgeR, -log10(FDR_edgeR))) +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", colour = "grey50",
               linewidth = 0.3) +
    geom_point(aes(colour = call), size = 1.4) +
    geom_text_repel(data = top_lab, aes(label = sub("^aae-", "", miRNA)), size = 2.4,
                    max.overlaps = Inf, seed = 1, min.segment.length = 0) +
    facet_wrap(~ panel, nrow = 1) +
    scale_colour_manual(values = call_cols, name = "Significant in", drop = FALSE) +
    labs(x = "log2 fold change (edgeR); last panel: 5 dpi effect minus 3 dpi effect",
         y = "-log10 FDR (edgeR)",
         title = paste0("miRNAs changed by CHIKV infection (dashed line: FDR = ", fdr_cutoff, ")"),
         caption = n_lab) +
    theme(legend.position = "top", plot.caption = element_text(size = 7, hjust = 0))
  save_fig(p_vol, file.path(fig_dir, "04_volcano.png"), 7.2, 4.6)

  # 5.5 Do edgeR and DESeq2 agree on the fold changes?
  rho <- vapply(split(de, de$panel), function(x)
    cor(x$logFC_edgeR, x$log2FC_DESeq2, method = "spearman"), numeric(1))
  rho_lab <- data.frame(panel = names(rho), lab = sprintf("Spearman rho = %.2f", rho))
  p_agree <- ggplot(de, aes(logFC_edgeR, log2FC_DESeq2)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(aes(colour = call), size = 1.4) +
    geom_text(data = rho_lab, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.3,
              size = 2.6) +
    facet_wrap(~ panel, nrow = 1) +
    scale_colour_manual(values = call_cols, name = "Significant in", drop = FALSE) +
    labs(x = "log2 fold change (edgeR)", y = "log2 fold change (DESeq2)",
         title = "edgeR and DESeq2 give nearly the same fold changes (dashed: identity)") +
    theme(legend.position = "top")
  save_fig(p_agree, file.path(fig_dir, "05_edgeR_vs_DESeq2_fold_changes.png"), 7.2, 3.8)

  # 5.6 Heatmap of the miRNAs significant in both methods in any contrast.
  # Values are TMM log2 CPM, centred and scaled per miRNA (z-score).
  sig <- unique(as.character(de$miRNA[de$call == "both"]))
  if (length(sig) >= 2) {
    z <- t(scale(t(logcpm[sig, , drop = FALSE])))
    ord_mir <- rownames(z)[hclust(dist(z))$order]
    ord_smp <- rownames(m)[order(m$group, rownames(m))]
    hd <- data.frame(miRNA = rep(rownames(z), ncol(z)), sample = rep(colnames(z), each = nrow(z)),
                     z = as.vector(z))
    hd$miRNA  <- factor(sub("^aae-", "", hd$miRNA), levels = sub("^aae-", "", ord_mir))
    hd$sample <- factor(hd$sample, levels = ord_smp)
    strip <- data.frame(sample = factor(ord_smp, levels = ord_smp), group = m[ord_smp, "group"])
    p_strip <- ggplot(strip, aes(sample, 1, fill = group)) + geom_tile() +
      scale_fill_manual(values = group_cols, labels = group_labels, name = NULL) +
      theme_void() + theme(legend.position = "top", legend.text = element_text(size = 8))
    p_heat <- ggplot(hd, aes(sample, miRNA, fill = z)) + geom_tile() +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                           name = "z-score\n(log2 CPM)") +
      labs(x = NULL, y = NULL) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
            axis.line = element_blank(), axis.ticks = element_blank())
    p_hm <- p_strip / p_heat + plot_layout(heights = c(0.06, 1)) +
      plot_annotation(title = "miRNAs significant in edgeR and DESeq2 (any time point)",
                      theme = theme(plot.title = element_text(size = 9)))
    save_fig(p_hm, file.path(fig_dir, "06_heatmap_significant.png"), 7.2,
             1.6 + 0.16 * length(sig))
  }

  # 5.7 How many miRNAs each method calls
  cs <- as.data.frame(table(panel = de$panel, call = de$call))
  cs <- cs[cs$call != "neither", ]
  p_calls <- ggplot(cs, aes(call, Freq, fill = call)) +
    geom_col(width = 0.7, show.legend = FALSE) +
    geom_text(aes(label = Freq), vjust = -0.4, size = 2.6) +
    facet_wrap(~ panel, nrow = 1) +
    scale_fill_manual(values = call_cols) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "miRNAs (FDR < 0.05)", title = "Overlap of edgeR and DESeq2 calls",
         caption = paste0(sum(keep), " miRNAs tested after filtering.")) +
    theme(plot.caption = element_text(size = 7, hjust = 0))
  save_fig(p_calls, file.path(fig_dir, "07_calls_per_method.png"), 7.2, 3)

  invisible(de)
}

# ---- 6. Run both analyses -----------------------------------------------------------
de_runs <- lapply(names(runs), function(r) run_de(r, keep_unconfirmed = runs[[r]]))
names(de_runs) <- names(runs)

# ---- 7. Compare the two runs ----------------------------------------------------------
cmp_dir <- file.path(out_dir, "comparison")
dir.create(cmp_dir, recursive = TRUE, showWarnings = FALSE)
keycols <- c("miRNA", "contrast", "panel", "logFC_edgeR", "FDR_edgeR", "log2FC_DESeq2",
             "padj_DESeq2", "call")
cmp <- merge(de_runs$main[, keycols], de_runs$sensitivity[, keycols],
             by = c("miRNA", "contrast", "panel"), suffixes = c("_main", "_sensitivity"), all = TRUE)
cmp$agreement <- with(cmp, ifelse(
  call_main %in% "both" & call_sensitivity %in% "both", "both runs",
  ifelse(call_main %in% "both", "main run only",
  ifelse(call_sensitivity %in% "both", "sensitivity run only", "neither"))))
cmp <- cmp[order(cmp$contrast, cmp$agreement, cmp$FDR_edgeR_main), ]
write.csv(cmp, file.path(cmp_dir, "main_vs_sensitivity_all_miRNAs.csv"), row.names = FALSE)
write.csv(cmp[cmp$agreement == "both runs", ], file.path(cmp_dir, "robust_miRNAs_both_runs.csv"),
          row.names = FALSE)
cat("\n================ main vs sensitivity ================\n")
print(table(cmp$panel, factor(cmp$agreement, levels = c("both runs", "main run only",
                                                        "sensitivity run only", "neither"))))

agree_cols <- c(`both runs` = "black", `main run only` = "#0072B2",
                `sensitivity run only` = "#E69F00", neither = "grey80")
cp <- cmp[complete.cases(cmp[, c("logFC_edgeR_main", "logFC_edgeR_sensitivity")]), ]
cp$agreement <- factor(cp$agreement, levels = names(agree_cols))
p_cmp <- ggplot(cp, aes(logFC_edgeR_main, logFC_edgeR_sensitivity)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_point(aes(colour = agreement), size = 1.4) +
  geom_text_repel(data = cp[cp$agreement == "both runs", ],
                  aes(label = sub("^aae-", "", miRNA)), size = 2.3, max.overlaps = Inf, seed = 1,
                  min.segment.length = 0, box.padding = 0.5, force = 3) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = agree_cols, name = "Significant (both methods) in", drop = FALSE) +
  labs(x = "log2 fold change, main run (FFA-confirmed CHIKV only)",
       y = "log2 fold change, sensitivity run (all CHIKV)",
       title = "Leaving out the 3 unconfirmed CHIKV mosquitoes changes few calls (dashed: identity)") +
  theme(legend.position = "top")
ggsave(file.path(cmp_dir, "08_main_vs_sensitivity.png"), p_cmp, width = 7.2, height = 4,
       units = "in", dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDone. Results are in", normalizePath(out_dir), "\n")
