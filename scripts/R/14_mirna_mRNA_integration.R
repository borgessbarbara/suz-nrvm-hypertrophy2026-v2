#!/usr/bin/env Rscript
# =============================================================================
# R14 - Figure 5B-C: miRNA-mRNA pathway maps. Also writes the miRNA FASTAs used by IntaRNA.
#
# Inputs (fixed paths; a missing one stops the run):
#   <in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed/NE_vs_Ctrl_{6h,24h}_mRNA_DE.txt
#   <in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed2/{early,sustained,late}_mRNA.csv
#   <in-dir>/R02_deseq2_mRNA_lncRNA/GSEA_results/KEGG_6h_vs_24h_{Only6h,Only24h,Shared}_long_format_SYMBOLS.txt
#   <in-dir>/R03_mirna_deseq2/miRNA_DE_per_timepoint/DE_miRNA_{Up,Down}_NE{6,24}.txt
#   <in-dir>/R03_mirna_deseq2/miRNA_lists_for_IntaRNA/miRNAs_{UP,DOWN}_{6,24}hr.txt
#   <external-dir>/mature.fa, <external-dir>/miRWalk_miRNA_Targets_{3UTR,CDS,5UTR}_{UP,DOWN}{6,24}.csv
#     (the three UP6 tables were never supplied: the 6 h miRNA-Up combination
#      is skipped and logged; docs/OPEN_ISSUES.md 6.2)
#
# Outputs (in --out-dir, default <in-dir>/R14_mirna_mRNA_integration):
#   Paper_miRNA_mRNA_AllCombos_Dotplots/   edges, miRNA ranks, dot plots
#   miRNA_FASTA_by_condition/miRNAs_{UP,DOWN}_{6,24}hr.fa   IntaRNA queries (bash 12, 16)
#
# Usage:   Rscript scripts/R/14_mirna_mRNA_integration.R [--in-dir DIR] [--external-dir DIR] [--out-dir DIR] [--dpi N]
#          Rscript scripts/R/14_mirna_mRNA_integration.R --help
#
# Adapted from archive/final_package_v3_original/01_FINAL_FIGURE_AND_ANALYSIS_SCRIPTS/script_miRNA_mRNA_6_24.R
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
                help = "pipeline results folder holding the R02 and R03 outputs [default %default]"),
    make_option("--external-dir", type = "character", default = NULL,
                help = "supplied inputs: mature.fa and the miRWalk tables [default $SUZ_EXTERNAL_DIR, else data/external]"),
    make_option("--out-dir", type = "character", default = NULL,
                help = "output directory [default <in-dir>/R14_mirna_mRNA_integration]"),
    make_option("--dpi", type = "integer", default = 600,
                help = "raster figure resolution [default %default]")),
  description = "\nR14: Figure 5B-C: miRNA-mRNA curated pathway maps; also emits the miRNA FASTAs for IntaRNA\nPorted from script_miRNA_mRNA_6_24.R."))

base_dir <- normalizePath(.opt$`in-dir`, winslash = "/", mustWork = FALSE)
ext_dir  <- normalizePath(.opt$`external-dir` %||% suz_external_dir(), winslash = "/", mustWork = FALSE)
out_dir  <- ensure_out_dir(.opt$`out-dir` %||% file.path(base_dir, "R14_mirna_mRNA_integration"))
.suz_out_root <- out_dir
png_dpi  <- .opt$dpi
dpi_png  <- .opt$dpi
message("[R14] in-dir      : ", base_dir)
message("[R14] external-dir: ", ext_dir)
message("[R14] out-dir     : ", out_dir)

# Fixed input paths (no basename search). A missing input stops the run, except
# the known gap: the three 6 h miRNA-Up miRWalk tables were never supplied
# (docs/OPEN_ISSUES.md 6.2), so that one combination is skipped and logged.
r02_de    <- file.path(base_dir, "R02_deseq2_mRNA_lncRNA", "DESeq2_Multifactorial_Results_fixed")
r02_phase <- file.path(base_dir, "R02_deseq2_mRNA_lncRNA", "DESeq2_Multifactorial_Results_fixed2")
r02_kegg  <- file.path(base_dir, "R02_deseq2_mRNA_lncRNA", "GSEA_results")
r03_de    <- file.path(base_dir, "R03_mirna_deseq2", "miRNA_DE_per_timepoint")
r03_lists <- file.path(base_dir, "R03_mirna_deseq2", "miRNA_lists_for_IntaRNA")

need <- function(path, what) {
  if (!file.exists(path)) stop("[R14] missing input (", what, "): ", path, call. = FALSE)
  path
}
known_gap <- function(timepoint, mir_dir) timepoint == "6h" && mir_dir == "Up"

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(ggplot2)
})

out_dir <- ensure_out_dir(file.path(.suz_out_root, "Paper_miRNA_mRNA_AllCombos_Dotplots"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

alpha_mirna <- 0.05
alpha_mrna  <- 0.05
dpi_png <- 600
top_mirnas_for_plot <- 25
top_pathways_for_plot <- 18

# Optional: restrict pathways to those exported from Fig5/6
pathways_selected_for_TF <- NULL  # e.g. "Paper_Fig4_Fig5_FINAL_ONE_SCRIPT/pathways_selected_for_TF.csv"

# Phase sets for mRNAs: R02's _fixed2 copy (B. Borges, 22 Dec 2026; OPEN_ISSUES 8.0)
early_mrna_path <- need(file.path(r02_phase, "early_mRNA.csv"),     "R02 phase list")
sust_mrna_path  <- need(file.path(r02_phase, "sustained_mRNA.csv"), "R02 phase list")
late_mrna_path  <- need(file.path(r02_phase, "late_mRNA.csv"),      "R02 phase list")

# KEGG split
kegg_only6_path  <- need(file.path(r02_kegg, "KEGG_6h_vs_24h_Only6h_long_format_SYMBOLS.txt"),  "R02 KEGG")
kegg_only24_path <- need(file.path(r02_kegg, "KEGG_6h_vs_24h_Only24h_long_format_SYMBOLS.txt"), "R02 KEGG")
kegg_shared_path <- need(file.path(r02_kegg, "KEGG_6h_vs_24h_Shared_long_format_SYMBOLS.txt"),  "R02 KEGG")

# mRNA DE files
mrna_de_paths <- list(
  "6h"  = need(file.path(r02_de, "NE_vs_Ctrl_6h_mRNA_DE.txt"),  "R02 mRNA DE"),
  "24h" = need(file.path(r02_de, "NE_vs_Ctrl_24h_mRNA_DE.txt"), "R02 mRNA DE")
)

# miRNA DE files
mirna_de_paths <- list(
  "24h" = list(
    "Up"   = need(file.path(r03_de, "DE_miRNA_Up_NE24.txt"),   "R03 miRNA DE"),
    "Down" = need(file.path(r03_de, "DE_miRNA_Down_NE24.txt"), "R03 miRNA DE")
  ),
  "6h" = list(
    "Up"   = need(file.path(r03_de, "DE_miRNA_Up_NE6.txt"),    "R03 miRNA DE"),
    "Down" = need(file.path(r03_de, "DE_miRNA_Down_NE6.txt"),  "R03 miRNA DE")
  )
)

# miRWalk target files per combo and region (3UTR, CDS, 5UTR), in --external-dir
mirwalk_tag <- c("Up" = "UP", "Down" = "DOWN")
mirwalk_targets <- list()
for (.tp in c("24h", "6h")) {
  for (.dir in c("Up", "Down")) {
    paths <- setNames(file.path(ext_dir, sprintf("miRWalk_miRNA_Targets_%s_%s%s.csv",
                                                 c("3UTR", "CDS", "5UTR"), mirwalk_tag[[.dir]],
                                                 sub("h$", "", .tp))),
                      c("3UTR", "CDS", "5UTR"))
    if (!known_gap(.tp, .dir)) for (.r in names(paths)) need(paths[[.r]], "miRWalk table")
    mirwalk_targets[[.tp]][[.dir]] <- as.list(paths)
  }
}

detect_col <- function(nms, patterns) {
  hit <- which(str_detect(nms, regex(paste(patterns, collapse="|"), ignore_case = TRUE)))
  if (length(hit) == 0) return(NA_character_)
  nms[hit[1]]
}

read_mirna_de <- function(path, alpha = 0.05) {
  df <- suppressWarnings(read_tsv(path, show_col_types = FALSE, col_names = TRUE))
  nms <- names(df)
  mir_col <- if ("miRNA_id" %in% nms) "miRNA_id" else detect_col(nms, c("^mirna", "mirnaid", "miRNA"))
  lfc_col <- if ("log2FoldChange" %in% nms) "log2FoldChange" else detect_col(nms, c("log2fold", "log2FC"))
  padj_col <- if ("padj" %in% nms) "padj" else detect_col(nms, c("padj", "fdr", "adj"))
  status_col <- if ("status" %in% nms) "status" else detect_col(nms, c("status", "direction"))
  
  out <- df %>%
    transmute(
      miRNA = as.character(.data[[mir_col]]),
      log2FC = suppressWarnings(as.numeric(.data[[lfc_col]])),
      padj = suppressWarnings(as.numeric(.data[[padj_col]])),
      status = if (!is.na(status_col)) as.character(.data[[status_col]]) else NA_character_
    ) %>%
    filter(!is.na(miRNA), miRNA != "") %>%
    mutate(
      miRNA_key = str_to_upper(str_trim(miRNA)),
      de_sig = !is.na(padj) & padj < alpha
    ) %>%
    group_by(miRNA_key) %>%
    arrange(padj, desc(abs(log2FC))) %>%
    slice(1) %>%
    ungroup()
  
  out
}

read_mirwalk_region <- function(path, region_label) {
  df <- read_csv(path, show_col_types = FALSE)
  nms <- names(df)
  mir_col <- detect_col(nms, c("^mirna", "mirnaid", "miRNA"))
  gene_col <- detect_col(nms, c("genesymbol", "gene_symbol", "target", "symbol", "gene"))
  if (is.na(mir_col) || is.na(gene_col)) {
    stop("No detecté columnas miRNA/genes en miRWalk: ", path, "\nCols: ", paste(nms, collapse = ", "))
  }
  df %>%
    transmute(
      miRNA = as.character(.data[[mir_col]]),
      gene_symbol = as.character(.data[[gene_col]]),
      region = region_label
    ) %>%
    filter(!is.na(miRNA), miRNA != "", !is.na(gene_symbol), gene_symbol != "") %>%
    mutate(
      miRNA_key = str_to_upper(str_trim(miRNA)),
      gene_key  = str_to_upper(str_trim(gene_symbol))
    ) %>%
    distinct(miRNA_key, gene_key, region, .keep_all = TRUE)
}

read_mrna_de <- function(path, alpha = 0.05) {
  # R02 writes these tables with a header; read the columns by name.
  df <- read_tsv(path, show_col_types = FALSE)
  cols <- c("log2FoldChange", "padj", "gene_name", "direction")
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop("[R14] ", path, " lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  out <- df %>%
    transmute(
      log2FC = suppressWarnings(as.numeric(log2FoldChange)),
      padj = suppressWarnings(as.numeric(padj)),
      gene_name = as.character(gene_name),
      direction = as.character(direction)
    ) %>%
    mutate(
      gene_key = str_to_upper(str_trim(gene_name)),
      de_sig = !is.na(padj) & padj < alpha
    ) %>%
    filter(!is.na(gene_key), gene_key != "") %>%
    group_by(gene_key) %>%
    arrange(padj, desc(abs(log2FC))) %>%
    slice(1) %>%
    ungroup()
  out
}

read_phase_map_optional <- function(early_path, sust_path, late_path) {
  safe_read <- function(p, label) {
    if (!file.exists(p)) return(tibble(gene_key = character(), phase = character()))
    x <- suppressWarnings(read_csv(p, show_col_types = FALSE))
    if (nrow(x) == 0) return(tibble(gene_key = character(), phase = character()))
    nms <- names(x)
    gcol <- if ("gene_name" %in% nms) "gene_name" else detect_col(nms, c("gene", "symbol", "name"))
    if (is.na(gcol)) return(tibble(gene_key = character(), phase = character()))
    x %>%
      transmute(gene_key = str_to_upper(str_trim(as.character(.data[[gcol]]))), phase = label) %>%
      filter(!is.na(gene_key), gene_key != "")
  }
  early <- safe_read(early_path, "Early")
  sust  <- safe_read(sust_path,  "Sustained")
  late  <- safe_read(late_path,  "Late")
  bind_rows(sust, early, late) %>% distinct(gene_key, .keep_all = TRUE)
}

read_kegg_map <- function() {
  only6 <- read_tsv(kegg_only6_path, show_col_types = FALSE) %>%
    transmute(KEGG_group = "Only6h", ID, Description,
              padj = as.numeric(`p.adjust`),
              gene_key = str_to_upper(str_trim(as.character(gene_symbol))))
  only24 <- read_tsv(kegg_only24_path, show_col_types = FALSE) %>%
    transmute(KEGG_group = "Only24h", ID, Description,
              padj = as.numeric(`p.adjust`),
              gene_key = str_to_upper(str_trim(as.character(gene_symbol))))
  shared <- read_tsv(kegg_shared_path, show_col_types = FALSE) %>%
    transmute(KEGG_group = "Shared", ID, Description,
              padj = pmin(as.numeric(`p.adjust_6h`), as.numeric(`p.adjust_24h`), na.rm = TRUE),
              gene_key = str_to_upper(str_trim(as.character(gene_symbol))))
  bind_rows(only6, shared, only24) %>%
    filter(!is.na(gene_key), gene_key != "") %>%
    distinct(KEGG_group, ID, Description, gene_key, padj)
}

kegg_map <- read_kegg_map()
if (!is.null(pathways_selected_for_TF) && file.exists(pathways_selected_for_TF)) {
  sel <- read_csv(pathways_selected_for_TF, show_col_types = FALSE) %>%
    select(KEGG_group, ID, Description, sign_class) %>% distinct()
  kegg_map <- kegg_map %>% inner_join(sel, by = c("KEGG_group","ID","Description"))
} else {
  top_paths <- kegg_map %>%
    group_by(KEGG_group, Description) %>%
    summarize(padj_min = min(padj, na.rm = TRUE), .groups = "drop") %>%
    arrange(padj_min) %>%
    group_by(KEGG_group) %>%
    slice_head(n = top_pathways_for_plot) %>%
    ungroup() %>%
    pull(Description) %>% unique()
  kegg_map <- kegg_map %>% filter(Description %in% top_paths) %>% mutate(sign_class = "Auto")
}

phase_map <- read_phase_map_optional(early_mrna_path, sust_mrna_path, late_mrna_path)

get_expected_mrna_dir <- function(mir_dir) if (mir_dir == "Up") "Down" else "Up"

mrna_dir_flag <- function(direction_str) {
  if (is.na(direction_str)) return(NA_character_)
  if (str_detect(direction_str, regex("DOWN", TRUE))) return("Down")
  if (str_detect(direction_str, regex("UP", TRUE))) return("Up")
  NA_character_
}

run_combo <- function(timepoint, mir_dir) {
  mr_dir <- get_expected_mrna_dir(mir_dir)
  
  mir_de_path <- mirna_de_paths[[timepoint]][[mir_dir]]
  mr_de_path  <- mrna_de_paths[[timepoint]]
  
  targ_paths <- mirwalk_targets[[timepoint]][[mir_dir]]
  needed <- c(mir_de_path, mr_de_path, targ_paths[["3UTR"]], targ_paths[["CDS"]], targ_paths[["5UTR"]])
  missing <- needed[!file.exists(needed)]
  tag <- paste0(timepoint, "_miRNA", mir_dir, "_mRNA", mr_dir)
  
  if (length(missing) > 0) {
    if (!known_gap(timepoint, mir_dir))
      stop("[R14] missing input(s) for ", tag, ": ", paste(missing, collapse = ", "), call. = FALSE)
    message("[R14] SKIP ", tag, ": miRWalk tables not supplied (OPEN_ISSUES 6.2): ",
            paste(basename(missing), collapse = ", "))
    return(NULL)
  }
  
  mir_de <- read_mirna_de(mir_de_path, alpha = alpha_mirna) %>%
    filter(de_sig) %>%
    mutate(time = timepoint, miRNA_dir = mir_dir)
  
  mr_de <- read_mrna_de(mr_de_path, alpha = alpha_mrna) %>%
    mutate(mRNA_dir = vapply(direction, mrna_dir_flag, character(1)))
  
  # fallback si direction está ausente: usar signo de log2FC
  mr_de <- mr_de %>%
    mutate(mRNA_dir = ifelse(is.na(mRNA_dir) & !is.na(log2FC) & log2FC < 0, "Down", mRNA_dir),
           mRNA_dir = ifelse(is.na(mRNA_dir) & !is.na(log2FC) & log2FC > 0, "Up",   mRNA_dir))
  
  mr_de <- mr_de %>%
    filter(de_sig, mRNA_dir == mr_dir)
  
  t3 <- read_mirwalk_region(targ_paths[["3UTR"]], "3UTR")
  tc <- read_mirwalk_region(targ_paths[["CDS"]],  "CDS")
  t5 <- read_mirwalk_region(targ_paths[["5UTR"]], "5UTR")
  
  targets_collapsed <- bind_rows(t3, tc, t5) %>%
    group_by(miRNA_key, gene_key) %>%
    summarize(region_support = paste(sort(unique(region)), collapse = ";"), .groups = "drop")
  
  edges <- mir_de %>%
    select(miRNA, miRNA_key, miRNA_log2FC = log2FC, miRNA_padj = padj, time, miRNA_dir) %>%
    inner_join(targets_collapsed, by = "miRNA_key") %>%
    inner_join(mr_de %>% select(gene_key, mRNA_log2FC = log2FC, mRNA_padj = padj, mRNA_dir), by = "gene_key") %>%
    left_join(phase_map, by = "gene_key") %>%
    mutate(phase = replace_na(phase, "Unclassified"),
           combo = tag)
  
  edges_kegg <- edges %>%
    inner_join(kegg_map, by = "gene_key", relationship = "many-to-many") %>%
    mutate(KEGG_group = factor(KEGG_group, levels = c("Only6h","Shared","Only24h")))
  
  write_csv(edges_kegg, file.path(out_dir, paste0("SUPP_edges_", tag, "_KEGG_phase.csv")))
  
  counts <- edges_kegg %>%
    group_by(KEGG_group, Description, sign_class, miRNA) %>%
    summarize(n_targets = n_distinct(gene_key), .groups = "drop")
  
  top_mir <- counts %>%
    group_by(miRNA) %>% summarize(total = sum(n_targets), .groups = "drop") %>%
    arrange(desc(total)) %>% slice_head(n = top_mirnas_for_plot) %>% pull(miRNA)
  
  plot_df <- counts %>%
    filter(miRNA %in% top_mir) %>%
    left_join(kegg_map %>% group_by(KEGG_group, Description) %>%
                summarize(padj_min = min(padj, na.rm = TRUE), .groups = "drop"),
              by = c("KEGG_group","Description")) %>%
    mutate(
      miRNA = fct_reorder(miRNA, n_targets, .fun = sum, .desc = TRUE),
      Description = fct_reorder(Description, padj_min, .desc = FALSE)
    )
  
  p <- ggplot(plot_df, aes(x = Description, y = miRNA)) +
    geom_point(aes(size = n_targets), alpha = 0.85) +
    facet_grid(sign_class ~ KEGG_group, scales = "free_x", space = "free_x") +
    labs(
      x = "KEGG pathway (targets DE en este contexto)",
      y = paste0("miRNAs ", mir_dir, " (", timepoint, ")"),
      size = "# targets",
      title = paste0(tag, ": miRNA", mir_dir, " → mRNA", mr_dir, " mapped to KEGG")
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank())
  
  pdf_path <- file.path(out_dir, paste0("Fig_miRNA_", tag, "_dotplot.pdf"))
  png_path <- file.path(out_dir, paste0("Fig_miRNA_", tag, "_dotplot.png"))
  
  ggsave(pdf_path, p, width = 13.5, height = 9)
  ggsave(png_path, p, width = 13.5, height = 9, dpi = dpi_png)
  
  rank <- counts %>%
    group_by(miRNA) %>%
    summarize(total_targets = sum(n_targets), n_pathways_hit = sum(n_targets > 0), .groups = "drop") %>%
    arrange(desc(total_targets))
  
  write_csv(rank, file.path(out_dir, paste0("SUPP_miRNA_rank_", tag, ".csv")))
  
  message("OK ", tag, " -> ", basename(pdf_path), " + ", basename(png_path))
  invisible(list(edges = edges_kegg, plot = p))
}

# Run all four combos (will skip those missing files)
results <- list(
  run_combo("24h", "Up"),
  run_combo("24h", "Down"),
  run_combo("6h",  "Up"),
  run_combo("6h",  "Down")
)

# Optional: combined master table across combos that actually ran
all_edges <- bind_rows(lapply(results, function(x) if (!is.null(x)) x$edges else NULL))
if (nrow(all_edges) > 0) {
  write_csv(all_edges, file.path(out_dir, "SUPP_edges_ALL_COMBOS_KEGG_phase.csv"))
  message("Wrote combined edges: SUPP_edges_ALL_COMBOS_KEGG_phase.csv")
} else {
  message("No combos produced edges (likely missing target/DE files).")
}

####FASTA 4 miRNAs
suppressPackageStartupMessages(library(Biostrings))

# Sequences from the supplied miRBase mature.fa. The miRge3 rat library
# (stage 00) is annotated with miRBase v22; see docs/OPEN_ISSUES.md.
mirbase_fasta <- need(file.path(ext_dir, "mature.fa"), "miRBase mature.fa")
out_dir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_FASTA_by_condition"))

input_files <- vapply(c(
  "miRNAs_UP_24hr.txt",
  "miRNAs_DOWN_24hr.txt",
  "miRNAs_UP_6hr.txt",
  "miRNAs_DOWN_6hr.txt"
), function(f) need(file.path(r03_lists, f), "R03 miRNA list"), character(1))

# Read miRBase mature.fa
fa <- readRNAStringSet(mirbase_fasta)

# miRBase headers: first word is the miRNA ID
fa_ids <- word(names(fa), 1)

fa_tbl <- tibble(
  miRNA = fa_ids,
  sequence = as.character(fa)
) %>%
  filter(str_detect(miRNA, "^rno-"))

message("[R14] rat mature miRNAs in mature.fa: ", nrow(fa_tbl))

# One list -> one FASTA. Every listed ID must have a sequence: a listed miRNA
# without one (including a non-rat or malformed ID) stops the run.
process_mirna_file <- function(input_txt, fa_tbl, out_dir) {

  mirna_tbl <- tibble(miRNA = read_lines(input_txt)) %>%
    mutate(
      miRNA = str_trim(miRNA),
      miRNA = str_replace(miRNA, "^>", "")
    ) %>%
    filter(!is.na(miRNA), miRNA != "") %>%
    distinct()

  matched_tbl <- mirna_tbl %>%
    left_join(fa_tbl, by = "miRNA")

  found_tbl   <- matched_tbl %>% filter(!is.na(sequence))
  missing_tbl <- matched_tbl %>% filter(is.na(sequence))

  base_name <- tools::file_path_sans_ext(basename(input_txt))
  write_csv(missing_tbl, file.path(out_dir, paste0(base_name, "_not_found.csv")))
  write_csv(found_tbl,   file.path(out_dir, paste0(base_name, "_matched.csv")))

  message("[R14] ", basename(input_txt), ": ", nrow(mirna_tbl), " listed, ",
          nrow(found_tbl), " matched, ", nrow(missing_tbl), " missing")
  if (nrow(missing_tbl) > 0)
    stop("[R14] no mature.fa sequence for: ", paste(missing_tbl$miRNA, collapse = ", "),
         " (", basename(input_txt), ")", call. = FALSE)

  if (nrow(found_tbl) > 0) {
    out_fa <- RNAStringSet(found_tbl$sequence)
    names(out_fa) <- found_tbl$miRNA
    writeXStringSet(out_fa, file.path(out_dir, paste0(base_name, ".fa")))
  } else {
    message("[R14] ", basename(input_txt), " is empty: no FASTA written")
  }
  tibble(list = basename(input_txt), listed = nrow(mirna_tbl),
         matched = nrow(found_tbl), missing = nrow(missing_tbl))
}

fasta_summary <- bind_rows(lapply(input_files, process_mirna_file, fa_tbl = fa_tbl, out_dir = out_dir))
write_tsv(fasta_summary, file.path(out_dir, "miRNA_FASTA_match_summary.tsv"))

# The FEELnc / Supp Fig 3A block that followed here duplicated R08 (same
# FEELnc table, same hard-coded candidate IDs) and was removed; see
# docs/CHANGES_FROM_ORIGINALS.md.
message("[R14] done")
