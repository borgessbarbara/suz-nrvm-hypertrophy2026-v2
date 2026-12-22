#!/usr/bin/env Rscript
# =============================================================================
# R04 - circRNA annotation and CIRCexplorer/CIRIquant locus merge.
#
# Parses both callers for the kept long-RNA libraries, reconciles their
# coordinate conventions, merges loci, and writes UNFILTERED back-splice-
# junction count matrices - one per caller and time point, never mixed - plus a
# locus annotation table and the sample table R04b builds its design from. No
# BSJ threshold is applied here; R04b filters.
#
# The callers are kept apart because they count back-splice reads differently
# (aligner, read handling; CIRIquant counts can be fractional), so one count
# matrix must not take some samples' counts from one caller and the rest from
# the other. As in the historical analysis (01_circexp3.Rmd, 02_ciriquant.Rmd),
# R04b runs DESeq2 per caller and combines the results afterwards.
#
# Samples: the include_final_analysis == "yes" rows of the long-RNA sample
# sheet (S. Urquiza, 2 Nov 2026). SQ3_ln, SQ4_ln, SQ5_ln and SQ6_ln are never
# read, so no locus, count or column comes from them.
#
# Inputs (fixed paths; every kept sample must have both files):
#   <in-dir>/13_circexplorer/<s>_circexplorer_results/<s>_CIRCRNA_circularRNA_known.txt
#   <in-dir>/14_ciriquant/<s>/<s>.gtf
#
# Outputs (in --out-dir, default <in-dir>/R04_circRNA_annotation_merge):
#   all_circrnas.csv                        locus annotation, both callers
#   bsj_count_matrix_unfiltered_circexplorer_{6,24}.txt  circRNA_ID x sample label
#   bsj_count_matrix_unfiltered_ciriquant_{6,24}.txt     circRNA_ID x sample label
#   circRNA_sample_table.csv                label, sample_id and design columns
#   circRNA_exons_circexplorer.tsv          exon structure per locus (BED12,
#                                           1-based); R04b's sequence fallback
#
# Usage:   Rscript scripts/R/04_circRNA_annotation_merge.R [--in-dir DIR] [--out-dir DIR]
#          Rscript scripts/R/04_circRNA_annotation_merge.R --help
#
# RECONSTRUCTED: no original script for this step was supplied. Rebuilt from
# archive/final_package_v3_original/02_CIRCRNA_UPSTREAM_RAW_PROVENANCE/03_tool_comparation.Rmd
# See docs/CHANGES_FROM_ORIGINALS.md and docs/OPEN_ISSUES.md before relying on it.
# =============================================================================

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(tidyr); library(stringr)
  library(tibble); library(readr); library(purrr)
})

.here <- dirname(normalizePath(sub("^--file=", "",
          commandArgs(trailingOnly = FALSE)[grepl("^--file=",
          commandArgs(trailingOnly = FALSE))][1]), winslash = "/"))
source(file.path(.here, "lib", "io.R"))

opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--in-dir", type = "character", default = "results",
                help = "pipeline results folder holding stages 13 and 14 [default %default]"),
    make_option("--circexplorer-dir", type = "character", default = NULL,
                help = "stage 13 output [default <in-dir>/13_circexplorer]"),
    make_option("--ciriquant-dir", type = "character", default = NULL,
                help = "stage 14 output [default <in-dir>/14_ciriquant]"),
    make_option("--samples", type = "character", default = NULL,
                help = paste("long-RNA sample sheet [default $SAMPLE_SHEET, else",
                             "metadata/longRNA_samples.tsv]")),
    make_option("--out-dir", type = "character", default = NULL,
                help = "[default <in-dir>/R04_circRNA_annotation_merge]")),
  description = paste(
    "\nR04: parse the CIRCexplorer and CIRIquant calls of the kept libraries,",
    "\nreconcile coordinates, merge loci, and emit unfiltered BSJ count matrices,",
    "\na locus annotation table and the circRNA sample table.",
    "\n\nNo BSJ threshold is applied here - see R04b.",
    "\n\n*** RECONSTRUCTED - see the header and docs/OPEN_ISSUES.md. ***")))

in_dir   <- normalizePath(opt$`in-dir`, winslash = "/", mustWork = FALSE)
c3_dir   <- opt$`circexplorer-dir` %||% file.path(in_dir, "13_circexplorer")
cq_dir   <- opt$`ciriquant-dir`    %||% file.path(in_dir, "14_ciriquant")
out_dir  <- ensure_out_dir(opt$`out-dir` %||% file.path(in_dir, "R04_circRNA_annotation_merge"))
sheet_path <- opt$samples %||%
  (if (nzchar(Sys.getenv("SAMPLE_SHEET"))) Sys.getenv("SAMPLE_SHEET")) %||%
  file.path(suz_repo_root(), "metadata", "longRNA_samples.tsv")

message("=====================================================================")
message("[R04] RECONSTRUCTED STAGE - confirm against the original analysis")
message("[R04] Deterministic merge only; the BSJ filter is applied in R04b.")
message("[R04] in-dir : ", in_dir)
message("[R04] out-dir: ", out_dir)
message("=====================================================================")

# --- 0) kept samples, from the sample sheet -----------------------------------
if (!file.exists(sheet_path)) stop("sample sheet not found: ", sheet_path, call. = FALSE)
sheet <- utils::read.delim(sheet_path, stringsAsFactors = FALSE, check.names = FALSE)
need <- c("sample_id", "condition", "time", "treatment", "replicate", "include_final_analysis")
miss <- setdiff(need, names(sheet))
if (length(miss)) stop("sample sheet lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)

samples <- sheet[tolower(sheet$include_final_analysis) == "yes", need, drop = FALSE]
if (!nrow(samples)) stop("no sample has include_final_analysis = yes in ", sheet_path, call. = FALSE)
if (!all(samples$treatment %in% c("Control", "NE")) || !all(samples$time %in% c("6h", "24h")))
  stop("treatment must be Control/NE and time 6h/24h in ", sheet_path, call. = FALSE)

# Column label per sample: c|n + hour + _ + replicate (c6_1 ... n24_4), the
# historical matrix naming. The sample table below carries the mapping, so R04b
# never has to decode a label.
samples$label <- paste0(ifelse(samples$treatment == "NE", "n", "c"),
                        sub("h$", "", samples$time), "_", samples$replicate)
if (anyDuplicated(samples$label))
  stop("two kept samples share treatment, time and replicate: ",
       paste(samples$label[duplicated(samples$label)], collapse = ", "), call. = FALSE)
message("[R04] kept samples (", nrow(samples), "): ", paste(samples$sample_id, collapse = ", "))

# --- 1) fixed input paths, all checked before parsing -------------------------
c3_file <- function(s) file.path(c3_dir, paste0(s, "_circexplorer_results"),
                                 paste0(s, "_CIRCRNA_circularRNA_known.txt"))
cq_file <- function(s) file.path(cq_dir, s, paste0(s, ".gtf"))
files <- c(vapply(samples$sample_id, c3_file, ""), vapply(samples$sample_id, cq_file, ""))
absent <- files[!file.exists(files)]
if (length(absent))
  stop("missing input(s):\n  ", paste(absent, collapse = "\n  "),
       "\nRun bash stages 13 and 14 for every kept sample.", call. = FALSE)

# --- 2) per-sample calls from each branch -------------------------------------
make_id <- function(chr, start, end) paste0(chr, ":", start, "|", end)

read_circexplorer <- function(sample_id) {
  f <- c3_file(sample_id)
  # CIRCexplorer2 annotate output: no header, BED12 + readNumber, circType,
  # geneName, isoformName, index, flankIntron (18 columns).
  cn <- c("chrom","start","end","name","score","strand","thickStart","thickEnd",
          "itemRgb","exonCount","exonSizes","exonOffsets","readNumber","circType",
          "geneName","isoformName","index","flankIntron")
  df <- utils::read.delim(f, header = FALSE, stringsAsFactors = FALSE, quote = "")
  if (ncol(df) < 15) stop(basename(f), ": expected >= 15 columns, found ", ncol(df), call. = FALSE)
  names(df)[seq_len(min(ncol(df), length(cn)))] <- cn[seq_len(min(ncol(df), length(cn)))]
  df %>%
    transmute(sample_id = sample_id,
              chr = as.character(chrom),
              strand = as.character(strand),
              bed_start = as.numeric(start),
              exonSizes = as.character(exonSizes),
              exonOffsets = as.character(exonOffsets),
              # BED start is 0-based; +1 gives the 1-based start CIRIquant
              # reports (03_tool_comparation.Rmd:16).
              Start = as.numeric(start) + 1,
              End = as.numeric(end),
              readNumber = suppressWarnings(as.numeric(readNumber)),
              geneName = as.character(geneName),
              pip = "c3")
}

read_ciriquant <- function(sample_id) {
  f <- cq_file(sample_id)
  gt <- utils::read.delim(f, header = FALSE, comment.char = "#",
                          stringsAsFactors = FALSE, quote = "")
  if (ncol(gt) < 9) stop(basename(f), ": not a 9-column GTF", call. = FALSE)
  attr9 <- gt[[9]]
  # GTF is 1-based already, so no +1 (03_tool_comparation.Rmd:23). The bsj
  # attribute is anchored so rnaser_bsj and similar keys cannot match.
  tibble(
    sample_id  = sample_id,
    chr        = as.character(gt[[1]]),
    Start      = as.numeric(gt[[4]]),
    End        = as.numeric(gt[[5]]),
    readNumber = suppressWarnings(as.numeric(
      str_match(attr9, '(?:^|;)\\s*bsj\\s+"?([0-9.]+)"?')[, 2])),
    geneName   = str_match(attr9, '(?:^|;)\\s*gene_name\\s+"([^"]+)"')[, 2],
    pip        = "cq")
}

c3_long <- map_dfr(samples$sample_id, read_circexplorer)
cq_long <- map_dfr(samples$sample_id, read_ciriquant)
message("[R04] CIRCexplorer rows: ", nrow(c3_long), " | CIRIquant rows: ", nrow(cq_long))
write_input_manifest(c(list(sample_sheet = sheet_path),
                       setNames(as.list(files), paste0("call_", basename(files)))), out_dir)

# --- 3) tool merge on chr/Start/End ------------------------------------------
c3_loci <- c3_long %>% distinct(chr, Start, End)
cq_loci <- cq_long %>% distinct(chr, Start, End)

both   <- inner_join(c3_loci, cq_loci, by = c("chr", "Start", "End")) %>%
            mutate(software = "circexp3_and_ciriquant")
only_3 <- anti_join(c3_loci, cq_loci, by = c("chr", "Start", "End")) %>%
            mutate(software = "circexp3")
only_q <- anti_join(cq_loci, c3_loci, by = c("chr", "Start", "End")) %>%
            mutate(software = "ciriquant")

host <- bind_rows(c3_long, cq_long) %>%
  mutate(circRNA_ID = make_id(chr, Start, End)) %>%
  filter(!is.na(geneName), geneName != "") %>%
  distinct(circRNA_ID, geneName) %>%
  group_by(circRNA_ID) %>%
  summarise(host_gene = paste(sort(unique(geneName)), collapse = ","), .groups = "drop")

all_circ <- bind_rows(both, only_3, only_q) %>%
  mutate(circRNA_ID = make_id(chr, Start, End)) %>%
  left_join(host, by = "circRNA_ID") %>%
  select(circRNA_ID, chr, Start, End, host_gene, software) %>%
  arrange(circRNA_ID)

# The recorded counts come from the historical run, whose sample set is not
# documented; with the 12 kept libraries they are not expected to match.
message("[R04] loci: intersection ", nrow(both), " | CIRCexplorer-only ",
        nrow(only_3), " | CIRIquant-only ", nrow(only_q),
        "  (historical run: 46302 / 3419 / 23739)")
write_out(all_circ, out_dir, "all_circrnas.csv")

# --- 4) UNFILTERED per-locus, per-sample BSJ counts, one matrix per caller ----
# Counts from the two callers are never combined. Within one caller, a locus
# listed on more than one row for a sample (CIRCexplorer2 can report the same
# back-splice junction against more than one annotated isoform) carries the
# same reads, so the maximum is kept rather than the sum. No threshold here.
caller_counts <- function(long) {
  long %>%
    filter(!is.na(readNumber)) %>%
    mutate(circRNA_ID = make_id(chr, Start, End)) %>%
    group_by(circRNA_ID, sample_id) %>%
    summarise(readNumber = max(readNumber), .groups = "drop")
}
callers <- list(circexplorer = caller_counts(c3_long), ciriquant = caller_counts(cq_long))

for (caller in names(callers)) {
  for (tp in c("6h", "24h")) {
    sl <- samples %>% filter(time == tp) %>%
      arrange(treatment != "Control", replicate)
    mat <- callers[[caller]] %>%
      filter(sample_id %in% sl$sample_id) %>%
      left_join(sl %>% select(sample_id, label), by = "sample_id") %>%
      select(circRNA_ID, label, readNumber) %>%
      pivot_wider(names_from = label, values_from = readNumber, values_fill = 0) %>%
      arrange(circRNA_ID)
    # every kept sample of the time point gets a column, even with no calls
    for (l in setdiff(sl$label, names(mat))) mat[[l]] <- 0
    mat <- mat[, c("circRNA_ID", sl$label)]
    fn <- paste0("bsj_count_matrix_unfiltered_", caller, "_", sub("h$", "", tp), ".txt")
    readr::write_tsv(mat, file.path(out_dir, fn))
    message("[out] ", fn, "  (", nrow(mat), " loci x ", ncol(mat) - 1, " samples)")
  }
}

# --- 5) CIRCexplorer2 exon structure per locus ---------------------------------
# BED12 blocks, converted to 1-based inclusive exon coordinates. Where a locus
# appears with more than one structure (several annotated isoforms, or across
# samples), the row with the most back-splice reads is kept.
bed_exons <- function(bed_start, sizes, offsets) {
  sz <- as.numeric(strsplit(sub(",$", "", sizes), ",")[[1]])
  of <- as.numeric(strsplit(sub(",$", "", offsets), ",")[[1]])
  c(exon_starts = paste(bed_start + of + 1, collapse = ","),
    exon_ends   = paste(bed_start + of + sz, collapse = ","))
}
exons_c3 <- c3_long %>%
  filter(!is.na(readNumber)) %>%
  mutate(circRNA_ID = make_id(chr, Start, End)) %>%
  arrange(circRNA_ID, desc(readNumber), sample_id) %>%
  distinct(circRNA_ID, .keep_all = TRUE)
ex <- t(mapply(bed_exons, exons_c3$bed_start, exons_c3$exonSizes, exons_c3$exonOffsets))
exons_c3 <- exons_c3 %>%
  transmute(circRNA_ID, chr, strand,
            exon_starts = if (nrow(exons_c3)) ex[, "exon_starts"] else character(),
            exon_ends   = if (nrow(exons_c3)) ex[, "exon_ends"]   else character(),
            source_sample = sample_id, source_bsj_reads = readNumber)
write_out_tsv(exons_c3, out_dir, "circRNA_exons_circexplorer.tsv")

sample_table <- samples %>%
  arrange(factor(time, levels = c("6h", "24h")), treatment != "Control", replicate) %>%
  select(label, sample_id, condition, treatment, time, replicate)
write_out(sample_table, out_dir, "circRNA_sample_table.csv")

writeLines(c(
  "R04 circRNA annotation and locus merge - RECONSTRUCTED STAGE",
  "",
  paste0("Samples (include_final_analysis = yes): ", paste(samples$sample_id, collapse = ", ")),
  "No BSJ threshold is applied here; R04b filters.",
  "One count matrix per caller and time point; the callers' counts are never",
  "mixed. R04b runs DESeq2 per caller and combines the results.",
  "",
  paste0("Loci - intersection   : ", nrow(both),   "  (historical run 46302)"),
  paste0("Loci - CIRCexplorer   : ", nrow(only_3), "  (historical run 3419)"),
  paste0("Loci - CIRIquant      : ", nrow(only_q), "  (historical run 23739)"),
  paste0("Loci - total          : ", nrow(all_circ)),
  "",
  "CIRCexplorer2 reports a 0-based BED start, so +1 is added; CIRIquant's GTF",
  "start is 1-based already (03_tool_comparation.Rmd:16 vs :23).",
  "",
  "Next: scripts/R/04b_circRNA_de_temporal.R"),
  file.path(out_dir, "README_RECONSTRUCTION.txt"))

message("[R04] complete -> ", out_dir)
message("[R04] Next: Rscript scripts/R/04b_circRNA_de_temporal.R")
