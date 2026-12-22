#!/usr/bin/env Rscript
# =============================================================================
# R19 - Builds the lncRNA target FASTAs for the IntaRNA run in bash stage 12.
#
# Inputs (fixed paths; a missing one stops the run):
#   <in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed/NE_vs_Ctrl_{6h,24h}_lncRNA_DE.txt
#   <in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed2/{early,sustained,late}{,_novel}_lncRNA.csv
#   <in-dir>/R02_deseq2_mRNA_lncRNA/tx2gene_fixed.tsv
#   <in-dir>/10_salmon_quant/<sample_id>/quant.sf   (kept libraries, from the sample sheet)
#   <in-dir>/08_gffread_fasta/merged_transcripts.fasta
#
# Outputs (in --out-dir, default <in-dir>/R19_intarna_lncRNA_candidates):
#   Candidates_lncRNA_{6h,24h}_{UP,DOWN}.fa   IntaRNA targets (bash 12), one
#                                             dominant isoform per gene and time point
#   lncRNA_DE_with_phase_and_transcriptID.csv  read by R21
#   PRIORITY_top25_lncRNAs_per_group_for_IntaRNA.csv, summaries, per-phase FASTAs
#
# Usage:   Rscript scripts/R/19_extract_lncRNA_for_intarna.R [--in-dir DIR] [--out-dir DIR] [--longrna-samples TSV]
#          Rscript scripts/R/19_extract_lncRNA_for_intarna.R --help
#
# Adapted from archive/raw_scripts_original/R_scripts/09_extract_lncRNA_candidates_for_IntaRNA.R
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
                help = "pipeline results folder holding the stage 08, 10 and R02 outputs [default %default]"),
    make_option("--out-dir", type = "character", default = NULL,
                help = "output directory [default <in-dir>/R19_intarna_lncRNA_candidates]"),
    make_option("--longrna-samples", type = "character", default = NULL,
                help = paste("long-RNA sample sheet; include_final_analysis picks the kept",
                             "libraries [default metadata/longRNA_samples.tsv]")),
    make_option("--dpi", type = "integer", default = 600,
                help = "raster figure resolution [default %default]")),
  description = "\nR19: Prepare the lncRNA target FASTAs for IntaRNA stage 12\nPorted from 09_extract_lncRNA_candidates_for_IntaRNA.R."))

base_dir <- normalizePath(.opt$`in-dir`, winslash = "/", mustWork = FALSE)
out_dir  <- ensure_out_dir(.opt$`out-dir` %||% file.path(base_dir, "R19_intarna_lncRNA_candidates"))
png_dpi  <- .opt$dpi
dpi_png  <- .opt$dpi
message("[R19] in-dir : ", base_dir)
message("[R19] out-dir: ", out_dir)


suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

# Extract DE lncRNA candidate transcripts for IntaRNA
# 1) DE lncRNAs at 6 h and 24 h (R02, padj and |log2FC| >= 0.5 already applied).
# 2) Phase (Early / Sustained / Late) and source (annotated / novel) from R02's
#    _fixed2 phase lists (B. Borges, 22 Dec 2026; OPEN_ISSUES 8.0).
# 3) One transcript per gene and time point: the dominant isoform, i.e. the
#    transcript with the highest mean Salmon TPM over that time point's six kept
#    libraries (ties: the longer one). B. Borges, 22 Dec 2026. The original used
#    whichever transcript R02's de-duplication of the annotation kept.
# 4) Candidate tables and FASTAs by time point / direction (/ phase).
#
# Every input is at a fixed path; a missing one stops the run. A DE lncRNA with
# no transcript, or whose transcript has no sequence, also stops the run.

padj_cutoff      <- 0.05
min_abs_log2fc   <- 0   # R02's DE tables already apply |log2FC| >= 0.5
export_by_phase  <- TRUE

# Optional: if TRUE, will also write a single combined FASTA per timepoint
# pooling UP and DOWN together.
export_combined_per_time <- TRUE

need <- function(path, what) {
  if (!file.exists(path)) stop("[R19] missing input (", what, "): ", path, call. = FALSE)
  normalizePath(path, winslash = "/")
}

r02_dir    <- file.path(base_dir, "R02_deseq2_mRNA_lncRNA")
de_dir     <- file.path(r02_dir, "DESeq2_Multifactorial_Results_fixed")
phase_dir  <- file.path(r02_dir, "DESeq2_Multifactorial_Results_fixed2")
fasta_file <- need(file.path(base_dir, "08_gffread_fasta", "merged_transcripts.fasta"), "stage 08 transcripts")
tx2gene_file <- need(file.path(r02_dir, "tx2gene_fixed.tsv"), "R02 tx2gene")
salmon_dir <- file.path(base_dir, "10_salmon_quant")
sheet_path <- need(.opt$`longrna-samples` %||% file.path(suz_repo_root(), "metadata", "longRNA_samples.tsv"),
                   "long-RNA sample sheet")

read_fasta_simple <- function(fasta_path) {
  x <- readLines(fasta_path)
  hdr_idx <- grep("^>", x)
  if (length(hdr_idx) == 0) stop("No FASTA headers found in: ", fasta_path)
  end_idx <- c(hdr_idx[-1] - 1, length(x))
  seqs <- vector("list", length(hdr_idx))
  headers <- x[hdr_idx]
  for (i in seq_along(hdr_idx)) {
    seqs[[i]] <- paste0(x[(hdr_idx[i] + 1):end_idx[i]], collapse = "")
  }
  ids <- sub("^>(\\S+).*$", "\\1", headers)
  tibble(header = headers, fasta_id = ids, sequence = unlist(seqs))
}

write_fasta_simple <- function(df, out_file, id_col = "transcript_id", header_suffix_cols = NULL) {
  if (nrow(df) == 0) {
    warning("No sequences to write for: ", out_file)
    return(invisible(NULL))
  }
  lines <- character(nrow(df) * 2)
  for (i in seq_len(nrow(df))) {
    extra <- ""
    if (!is.null(header_suffix_cols)) {
      vals <- paste(paste0(header_suffix_cols, "=", as.character(df[i, header_suffix_cols, drop = TRUE])), collapse = " | ")
      extra <- paste0(" | ", vals)
    }
    lines[(2*i)-1] <- paste0(">", df[[id_col]][i], extra)
    lines[(2*i)]   <- df$sequence[i]
  }
  writeLines(lines, out_file)
}

required_class_files <- c(
  "early_lncRNA.csv",
  "sustained_lncRNA.csv",
  "late_lncRNA.csv",
  "early_novel_lncRNA.csv",
  "sustained_novel_lncRNA.csv",
  "late_novel_lncRNA.csv"
)

class_paths <- setNames(lapply(required_class_files, function(f) need(file.path(phase_dir, f), "R02 phase list")),
                        required_class_files)
de6_path    <- need(file.path(de_dir, "NE_vs_Ctrl_6h_lncRNA_DE.txt"),  "R02 lncRNA DE")
de24_path   <- need(file.path(de_dir, "NE_vs_Ctrl_24h_lncRNA_DE.txt"), "R02 lncRNA DE")

# --- kept libraries per time point, from the sample sheet ---------------------
sheet <- utils::read.delim(sheet_path, colClasses = "character", check.names = FALSE)
miss <- setdiff(c("sample_id", "time", "treatment", "include_final_analysis"), names(sheet))
if (length(miss)) stop("[R19] sample sheet lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
kept <- sheet[sheet$include_final_analysis == "yes", , drop = FALSE]
for (tp in c("6h", "24h")) {
  k <- kept[kept$time == tp, ]
  if (nrow(k) != 6 || any(table(k$treatment) != 3))
    stop("[R19] expected 3 Control + 3 NE kept ", tp, " libraries; found: ",
         paste(k$sample_id, collapse = ", "), call. = FALSE)
}
quant_files <- setNames(file.path(salmon_dir, kept$sample_id, "quant.sf"), kept$sample_id)
for (f in quant_files) need(f, "Salmon quant.sf")
message("[R19] kept libraries: ", paste(kept$sample_id, collapse = ", "))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- phase and source per gene ------------------------------------------------
# Novel lncRNAs are listed in both *_lncRNA.csv and *_novel_lncRNA.csv (their
# biotype is "lncRNA"), so source comes from the files' own source column,
# not from which file a gene was read from.
phase_from_file <- c(
  early_lncRNA.csv = "Early",
  sustained_lncRNA.csv = "Sustained",
  late_lncRNA.csv = "Late",
  early_novel_lncRNA.csv = "Early",
  sustained_novel_lncRNA.csv = "Sustained",
  late_novel_lncRNA.csv = "Late"
)

lnc_map <- bind_rows(lapply(names(class_paths), function(fn) {
  x <- read_csv(class_paths[[fn]], show_col_types = FALSE, col_types = cols(.default = "c"))
  miss <- setdiff(c("gene_id", "gene_name", "gene_biotype", "source"), names(x))
  if (length(miss)) stop("[R19] ", class_paths[[fn]], " lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  x %>%
    mutate(phase = phase_from_file[[fn]]) %>%
    select(gene_id, gene_name, gene_biotype, source, phase)
})) %>%
  distinct()

dup <- lnc_map %>% distinct(gene_id, phase) %>% count(gene_id) %>% filter(n > 1)
if (nrow(dup)) stop("[R19] gene(s) in more than one phase list: ", paste(head(dup$gene_id, 10), collapse = ", "), call. = FALSE)
lnc_map <- lnc_map %>% distinct(gene_id, .keep_all = TRUE)

# --- dominant isoform per gene and time point ---------------------------------
tx2gene <- read_tsv(tx2gene_file, show_col_types = FALSE, col_types = cols(.default = "c"))
if (!all(c("transcript_id", "gene_id") %in% names(tx2gene)))
  stop("[R19] ", tx2gene_file, " needs transcript_id and gene_id", call. = FALSE)

tpm <- bind_rows(lapply(names(quant_files), function(sid) {
  q <- read_tsv(quant_files[[sid]], show_col_types = FALSE)
  if (!all(c("Name", "Length", "TPM") %in% names(q)))
    stop("[R19] ", quant_files[[sid]], " is not a Salmon quant.sf", call. = FALSE)
  tibble(sample_id = sid, transcript_id = q$Name, length = q$Length, TPM = q$TPM)
})) %>%
  left_join(kept %>% select(sample_id, time), by = "sample_id")

tx_tpm <- tpm %>%
  group_by(time, transcript_id) %>%
  summarise(mean_TPM = mean(TPM), length = first(length), .groups = "drop") %>%
  inner_join(tx2gene, by = "transcript_id")

dominant <- tx_tpm %>%
  group_by(time, gene_id) %>%
  mutate(n_isoforms = n(), gene_TPM = sum(mean_TPM)) %>%
  arrange(desc(mean_TPM), desc(length), transcript_id, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(timepoint = time, gene_id, transcript_id, n_isoforms,
            isoform_mean_TPM = mean_TPM,
            isoform_TPM_share = ifelse(gene_TPM > 0, mean_TPM / gene_TPM, NA_real_))

# Read DE tables and annotate
de6 <- read_tsv(de6_path, show_col_types = FALSE) %>% mutate(timepoint = "6h")
de24 <- read_tsv(de24_path, show_col_types = FALSE) %>% mutate(timepoint = "24h")

required_de_cols <- c("gene_id", "log2FoldChange", "padj", "direction")
for (nm in required_de_cols) {
  if (!(nm %in% colnames(de6)) || !(nm %in% colnames(de24))) {
    stop("Missing required DE column: ", nm)
  }
}

lnc_de <- bind_rows(de6, de24) %>%
  filter(!is.na(padj), padj <= padj_cutoff, abs(log2FoldChange) >= min_abs_log2fc) %>%
  left_join(lnc_map, by = "gene_id", suffix = c("_de", "_map")) %>%
  left_join(dominant, by = c("gene_id", "timepoint")) %>%
  mutate(
    source = coalesce(source_map, source_de),
    gene_name = coalesce(gene_name_map, gene_name_de),
    gene_biotype = coalesce(gene_biotype_map, gene_biotype_de),
    direction = case_when(
      str_to_upper(direction) %in% c("UP", "DOWN") ~ str_to_upper(direction),
      log2FoldChange > 0 ~ "UP",
      log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "NS"
    )
  ) %>%
  select(
    gene_id, transcript_id, gene_name, gene_biotype,
    source, phase, timepoint, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, direction,
    n_isoforms, isoform_mean_TPM, isoform_TPM_share
  ) %>%
  filter(direction %in% c("UP", "DOWN")) %>%
  arrange(timepoint, direction, phase, desc(abs(log2FoldChange)))

write_csv(lnc_de, file.path(out_dir, "lncRNA_DE_with_phase_and_transcriptID.csv"))

no_phase <- sum(is.na(lnc_de$phase))
if (no_phase > 0)
  message("[R19] ", no_phase, " DE lncRNA rows are in no _fixed2 phase list (phase NA)")
no_tx <- lnc_de %>% filter(is.na(transcript_id))
if (nrow(no_tx) > 0)
  stop("[R19] DE lncRNA(s) with no transcript in tx2gene_fixed.tsv / quant.sf: ",
       paste(head(unique(no_tx$gene_id), 20), collapse = ", "), call. = FALSE)

# Read transcript FASTA and match transcript IDs (exact first-token match only)
fasta_tbl <- read_fasta_simple(fasta_file)

matched <- lnc_de %>%
  left_join(fasta_tbl, by = c("transcript_id" = "fasta_id"))

no_seq <- matched %>% filter(is.na(sequence))
if (nrow(no_seq) > 0)
  stop("[R19] transcript(s) with no sequence in ", basename(fasta_file), ": ",
       paste(head(unique(no_seq$transcript_id), 20), collapse = ", "), call. = FALSE)

matched_fasta <- matched
write_csv(matched_fasta %>% select(-sequence), file.path(out_dir, "lncRNA_DE_with_phase_and_transcriptID_matched_to_fasta.csv"))

for (tp in c("6h", "24h")) for (dirn in c("UP", "DOWN")) {
  x <- matched_fasta %>% filter(timepoint == tp, direction == dirn)
  message(sprintf("[R19] %s %s: %d DE lncRNAs, %d with >1 isoform, median dominant-isoform TPM share %.2f",
                  tp, dirn, nrow(x), sum(x$n_isoforms > 1),
                  if (nrow(x)) stats::median(x$isoform_TPM_share, na.rm = TRUE) else NA_real_))
}

# Export summary tables
summary_counts <- lnc_de %>%
  count(timepoint, direction, phase, source, name = "n_lncRNAs") %>%
  arrange(timepoint, direction, phase, source)
write_csv(summary_counts, file.path(out_dir, "SUMMARY_lncRNA_candidates_by_time_direction_phase_source.csv"))

summary_tx_counts <- matched_fasta %>%
  count(timepoint, direction, phase, source, name = "n_transcripts_with_fasta") %>%
  arrange(timepoint, direction, phase, source)
write_csv(summary_tx_counts, file.path(out_dir, "SUMMARY_lncRNA_transcripts_with_fasta_by_time_direction_phase_source.csv"))

# Export candidate tables and FASTA files
for (tp in c("6h", "24h")) {
  tp_tbl <- matched_fasta %>% filter(timepoint == tp)

  if (nrow(tp_tbl) == 0) next

  if (export_combined_per_time) {
    write_csv(tp_tbl %>% select(-sequence, -header),
              file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_ALL_with_tx_phase.csv")))
    write_fasta_simple(
      tp_tbl %>% distinct(transcript_id, .keep_all = TRUE),
      out_file = file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_ALL.fa")),
      id_col = "transcript_id",
      header_suffix_cols = c("gene_id", "phase", "source", "direction", "timepoint")
    )
  }

  for (dirn in c("UP", "DOWN")) {
    sub_tbl <- tp_tbl %>% filter(direction == dirn)
    if (nrow(sub_tbl) == 0) next

    write_csv(sub_tbl %>% select(-sequence, -header),
              file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_", dirn, "_with_tx_phase.csv")))
    write_fasta_simple(
      sub_tbl %>% distinct(transcript_id, .keep_all = TRUE),
      out_file = file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_", dirn, ".fa")),
      id_col = "transcript_id",
      header_suffix_cols = c("gene_id", "phase", "source", "direction", "timepoint")
    )

    if (export_by_phase) {
      for (ph in c("Early", "Sustained", "Late")) {
        ph_tbl <- sub_tbl %>% filter(phase == ph)
        if (nrow(ph_tbl) == 0) next

        write_csv(ph_tbl %>% select(-sequence, -header),
                  file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_", dirn, "_", ph, "_with_tx_phase.csv")))
        write_fasta_simple(
          ph_tbl %>% distinct(transcript_id, .keep_all = TRUE),
          out_file = file.path(out_dir, paste0("Candidates_lncRNA_", tp, "_", dirn, "_", ph, ".fa")),
          id_col = "transcript_id",
          header_suffix_cols = c("gene_id", "phase", "source", "direction", "timepoint")
        )
      }
    }
  }
}

# Export a compact candidate ranking for manual prioritization
priority_tbl <- lnc_de %>%
  mutate(abs_log2FC = abs(log2FoldChange)) %>%
  group_by(timepoint, direction, phase, source) %>%
  slice_max(order_by = abs_log2FC, n = 25, with_ties = FALSE) %>%
  ungroup() %>%
  select(timepoint, direction, phase, source, gene_id, transcript_id, log2FoldChange, padj, gene_name)
write_csv(priority_tbl, file.path(out_dir, "PRIORITY_top25_lncRNAs_per_group_for_IntaRNA.csv"))

message("Done. Outputs written to: ", normalizePath(out_dir))
message("Key files:")
message(" - lncRNA_DE_with_phase_and_transcriptID.csv")
message(" - SUMMARY_lncRNA_candidates_by_time_direction_phase_source.csv")
message(" - Candidates_lncRNA_<time>_<direction>.fa")
message(" - Candidates_lncRNA_<time>_<direction>_<phase>.fa")
