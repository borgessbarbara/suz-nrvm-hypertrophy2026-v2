#!/usr/bin/env Rscript
# =============================================================================
# R20 - Figure S3A-B circRNA: exploratory volcano plots on a nominal p threshold.
#
# Plots R04b's combined per-time-point circRNA DE tables (every locus, the
# CIRCexplorer2 result where it has a p value, otherwise CIRIquant). R20 runs no
# DESeq2 of its own: the original re-ran it on raw_count_matrix_all_*, whose
# rows come from two callers (docs/OPEN_ISSUES.md 7.5).
#
# Inputs (fixed paths; a missing one stops the run):
#   <in-dir>/R04b_circRNA_de_temporal/06_circRNA_sequences_de6_DE_complete_table.txt
#   <in-dir>/R04b_circRNA_de_temporal/07_circRNA_sequences_de24_DE_complete_table.txt
#
# Outputs (in --out-dir, default <in-dir>/R20_circRNA_volcanoes):
#   SUPP_FigCirc{A,B}_volcano_{6h,24h}_ALL_with_NS_nominal.pdf/png
#   AUDIT_volcano_{6h,24h}_ALL_with_NS_FDR.pdf/png
#   circRNA_full_DESeq2_results_{6h,24h}_all_rows.csv/txt, summary, README
#
# Usage:   Rscript scripts/R/20_circRNA_volcanoes.R [--in-dir DIR] [--out-dir DIR] [--dpi N]
#          Rscript scripts/R/20_circRNA_volcanoes.R --help
#
# Adapted from archive/final_package_v3_original/01_FINAL_FIGURE_AND_ANALYSIS_SCRIPTS/25_recreate_circRNA_volcanoes_with_all_NS.R
# Changes from the original are listed in docs/CHANGES_FROM_ORIGINALS.md
# =============================================================================

suppressPackageStartupMessages(library(optparse))

.here <- dirname(normalizePath(sub("^--file=", "",
          commandArgs(trailingOnly = FALSE)[grepl("^--file=",
          commandArgs(trailingOnly = FALSE))][1]), winslash = "/"))
source(file.path(.here, "lib", "io.R"))
source(file.path(.here, "lib", "plotting.R"))

.opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--in-dir", type = "character", default = "results",
                help = "pipeline results folder holding the R04b output [default %default]"),
    make_option("--out-dir", type = "character", default = NULL,
                help = "output directory [default <in-dir>/R20_circRNA_volcanoes]"),
    make_option("--dpi", type = "integer", default = 600,
                help = "raster figure resolution [default %default]")),
  description = "\nR20: Figure S3A-B circRNA: exploratory nominal-p volcanoes\nPorted from 25_recreate_circRNA_volcanoes_with_all_NS.R."))

base_dir <- normalizePath(.opt$`in-dir`, winslash = "/", mustWork = FALSE)
out_dir  <- ensure_out_dir(.opt$`out-dir` %||% file.path(base_dir, "R20_circRNA_volcanoes"))
png_dpi  <- .opt$dpi
dpi_png  <- .opt$dpi
message("[R20] in-dir : ", base_dir)
message("[R20] out-dir: ", out_dir)


suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
})


dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

r04b_dir <- file.path(base_dir, "R04b_circRNA_de_temporal")
de_files <- c(
  "6 h"  = file.path(r04b_dir, "06_circRNA_sequences_de6_DE_complete_table.txt"),
  "24 h" = file.path(r04b_dir, "07_circRNA_sequences_de24_DE_complete_table.txt")
)
for (f in de_files) if (!file.exists(f)) stop("[R20] missing input (R04b DE table): ", f, call. = FALSE)

lfc_cut <- 0.5        # FDR audit plots only; the nominal status is R04b's
alpha_nominal <- 0.05 # reference line only; the nominal status is R04b's
alpha_fdr <- 0.05
n_labels_per_direction <- 10
png_dpi <- 600

# One R04b table per time point: every locus, with its DESeq2 result and the
# nominal status R04b assigned (its --alpha / --lfc-cut). padj comes from the
# caller the result came from, i.e. two separate Benjamini-Hochberg families
# merged; the FDR plots are an audit only and say so.
read_de <- function(path, timepoint) {
  x <- read_tsv(path, show_col_types = FALSE, na = c("", "NA"))
  need <- c("circRNA_ID", "host_gene", "de_source", "baseMean", "log2FoldChange",
            "lfcSE", "stat", "pvalue", "padj", "status")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("[R20] ", path, " lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  if (anyDuplicated(x$circRNA_ID)) stop("[R20] duplicated circRNA_ID in ", path, call. = FALSE)
  if (!all(x$status %in% c("Up", "Down", "Unchanged")))
    stop("[R20] unexpected status value(s) in ", path, call. = FALSE)
  x %>%
    transmute(circRNA_ID, host_gene = na_if(host_gene, "none"), de_source, timepoint = .env$timepoint,
              baseMean, log2FoldChange, lfcSE, stat, pvalue, padj,
              status_nominal = if_else(status == "Unchanged", "NotSig", status))
}

add_status <- function(df) {
  df %>%
    mutate(
      status_fdr = case_when(
        !is.na(padj) & padj < alpha_fdr & log2FoldChange >=  lfc_cut ~ "Up",
        !is.na(padj) & padj < alpha_fdr & log2FoldChange <= -lfc_cut ~ "Down",
        TRUE ~ "NotSig"
      ),
      label = if_else(!is.na(host_gene), paste0(host_gene, " (", circRNA_ID, ")"), circRNA_ID)
    )
}

choose_labels <- function(df, status_col, metric_col, n_each = 10) {
  metric_sym <- rlang::sym(metric_col)
  status_sym <- rlang::sym(status_col)

  bind_rows(
    df %>%
      filter(!!status_sym == "Up", !is.na(!!metric_sym)) %>%
      arrange(!!metric_sym, desc(abs(log2FoldChange))) %>%
      slice_head(n = n_each),
    df %>%
      filter(!!status_sym == "Down", !is.na(!!metric_sym)) %>%
      arrange(!!metric_sym, desc(abs(log2FoldChange))) %>%
      slice_head(n = n_each)
  ) %>%
    distinct(circRNA_ID, .keep_all = TRUE)
}

make_volcano <- function(df, timepoint, metric = c("pvalue", "padj"), x_limit) {
  metric <- match.arg(metric)
  status_col <- if (metric == "pvalue") "status_nominal" else "status_fdr"
  alpha <- if (metric == "pvalue") alpha_nominal else alpha_fdr
  metric_title <- if (metric == "pvalue") "nominal P-value" else "adjusted P-value"
  status_sym <- rlang::sym(status_col)

  plot_df <- df %>%
    mutate(
      metric_value = .data[[metric]],
      metric_for_plot = case_when(
        is.na(metric_value) ~ NA_real_,
        metric_value <= 0 ~ .Machine$double.xmin,
        TRUE ~ metric_value
      ),
      neglog10 = -log10(metric_for_plot)
    ) %>%
    filter(!is.na(log2FoldChange), !is.na(neglog10))

  label_df <- choose_labels(plot_df, status_col, "metric_value", n_labels_per_direction)

  n_tested <- nrow(plot_df)
  n_up <- sum(plot_df[[status_col]] == "Up", na.rm = TRUE)
  n_down <- sum(plot_df[[status_col]] == "Down", na.rm = TRUE)

  ggplot(plot_df, aes(log2FoldChange, neglog10, color = !!status_sym)) +
    geom_point(size = 1.7, alpha = 0.72) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.4, color = "grey45") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed", linewidth = 0.4, color = "grey45") +
    geom_text_repel(
      data = label_df,
      aes(label = label),
      size = 3.0,
      max.overlaps = Inf,
      seed = 2026,
      box.padding = 0.35,
      point.padding = 0.20,
      min.segment.length = 0.05,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c("Down" = "#2F6BDE", "NotSig" = "grey72", "Up" = "#C83737"),
      breaks = c("Down", "NotSig", "Up"),
      drop = FALSE
    ) +
    coord_cartesian(xlim = c(-x_limit, x_limit)) +
    labs(
      title = paste0("circRNAs at ", timepoint, ": NE vs Ctrl"),
      subtitle = paste0(
        if (metric == "padj") "AUDIT: padj from two per-caller BH corrections; " else "",
        "All circRNAs tested (R04b); ", metric_title,
        " < ", alpha, " and |log2FC| >= ", lfc_cut,
        "  |  plotted = ", n_tested,
        ", Up = ", n_up, ", Down = ", n_down
      ),
      x = expression(log[2]~"Fold Change (NE vs Ctrl)"),
      y = if (metric == "pvalue") expression(-log[10](P~value)) else expression(-log[10](adjusted~P~value)),
      color = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
      plot.subtitle = element_text(hjust = 0.5, size = 9.5),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )
}

save_plot <- function(p, stub, width = 10, height = 8) {
  ggsave(file.path(out_dir, paste0(stub, ".pdf")), p, width = width, height = height, bg = "white")
  ggsave(file.path(out_dir, paste0(stub, ".png")), p, width = width, height = height, dpi = png_dpi, bg = "white")
}

res6  <- read_de(de_files[["6 h"]],  "6 h")  %>% add_status()
res24 <- read_de(de_files[["24 h"]], "24 h") %>% add_status()

write_csv(res6, file.path(out_dir, "circRNA_full_DESeq2_results_6h_all_rows.csv"), na = "")
write_csv(res24, file.path(out_dir, "circRNA_full_DESeq2_results_24h_all_rows.csv"), na = "")
write_tsv(res6, file.path(out_dir, "circRNA_full_DESeq2_results_6h_all_rows.txt"), na = "")
write_tsv(res24, file.path(out_dir, "circRNA_full_DESeq2_results_24h_all_rows.txt"), na = "")

all_lfc <- c(res6$log2FoldChange, res24$log2FoldChange)
all_lfc <- all_lfc[is.finite(all_lfc)]
x_limit <- max(5, ceiling(max(abs(all_lfc), na.rm = TRUE)))

p6_nominal <- make_volcano(res6, "6 h", metric = "pvalue", x_limit = x_limit)
p24_nominal <- make_volcano(res24, "24 h", metric = "pvalue", x_limit = x_limit)
p6_fdr <- make_volcano(res6, "6 h", metric = "padj", x_limit = x_limit)
p24_fdr <- make_volcano(res24, "24 h", metric = "padj", x_limit = x_limit)

save_plot(p6_nominal, "SUPP_FigCircA_volcano_6h_ALL_with_NS_nominal")
save_plot(p24_nominal, "SUPP_FigCircB_volcano_24h_ALL_with_NS_nominal")
save_plot(p6_fdr, "AUDIT_volcano_6h_ALL_with_NS_FDR")
save_plot(p24_fdr, "AUDIT_volcano_24h_ALL_with_NS_FDR")

summary_table <- bind_rows(res6, res24) %>%
  group_by(timepoint) %>%
  summarise(
    rows_in_full_result = n(),
    rows_with_pvalue = sum(!is.na(pvalue)),
    rows_with_padj = sum(!is.na(padj)),
    nominal_up = sum(status_nominal == "Up", na.rm = TRUE),
    nominal_down = sum(status_nominal == "Down", na.rm = TRUE),
    fdr_up = sum(status_fdr == "Up", na.rm = TRUE),
    fdr_down = sum(status_fdr == "Down", na.rm = TRUE),
    .groups = "drop"
  )
write_csv(summary_table, file.path(out_dir, "SUMMARY_circRNA_full_volcano_counts.csv"))

sink(file.path(out_dir, "README_circRNA_full_volcanoes.txt"))
cat("Full circRNA volcano reconstruction\n")
cat("===================================\n\n")
cat("Plotted from R04b's combined DE tables (06_/07_circRNA_sequences_de*_DE_complete_table.txt),\n")
cat("which hold every tested locus: the CIRCexplorer2 DESeq2 result where it has a p value,\n")
cat("otherwise the CIRIquant result. No DESeq2 is run here.\n")
cat("Primary exploratory circRNA plots use R04b's nominal status (default P < 0.05 and |log2FC| >= 0.5).\n")
cat("Separate FDR audit plots use padj < 0.05 and |log2FC| >= 0.5. padj comes from two separate\n")
cat("per-caller Benjamini-Hochberg corrections merged into one table, so it is not a single FDR.\n\n")
print(summary_table)
cat("\nPrimary figure files:\n")
cat(" - SUPP_FigCircA_volcano_6h_ALL_with_NS_nominal.pdf/png\n")
cat(" - SUPP_FigCircB_volcano_24h_ALL_with_NS_nominal.pdf/png\n")
cat("\nFull DESeq2 tables:\n")
cat(" - circRNA_full_DESeq2_results_6h_all_rows.csv/txt\n")
cat(" - circRNA_full_DESeq2_results_24h_all_rows.csv/txt\n")
sink()

message("Done. Outputs written to: ", normalizePath(out_dir))
