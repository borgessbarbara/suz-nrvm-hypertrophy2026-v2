#!/usr/bin/env Rscript
# =============================================================================
# R04b - circRNA differential expression and export.
#
# Per time point (6 h, 24 h), for the 12 kept libraries (R04's sample table):
#   1. one DESeq2 run per caller (CIRCexplorer2, CIRIquant) on that caller's
#      own counts, after the BSJ filter; design ~ condition (NE vs Control)
#   2. one combined table: the CIRCexplorer2 result where it exists with a
#      p value, otherwise the CIRIquant result (03_tool_comparation.Rmd:91-98)
#   3. the IntaRNA target FASTAs of the Up and Down circRNAs, built from exon
#      structure: CIRI-AS where it reconstructed the circle, otherwise the
#      CIRCexplorer2 annotation; a circRNA with neither is left out and listed
#
# Outputs (in --out-dir, default <in-dir>/R04b_circRNA_de_temporal):
#   raw_count_matrix_all_{6,24}.txt          filtered raw counts, each locus
#                                            from the caller its result came from
#   0{6,7}_circRNA_sequences_de{6,24}_DE_complete_table.txt
#   circRNA_DE_{circexplorer,ciriquant}_{6,24}h.txt  the per-caller results
#   circRNA_{UP,DOWN}_{6,24}h_all_records.fa  IntaRNA targets (bash 16)
#   circRNA_{UP,DOWN}_{6,24}h_sequence_source.tsv  structure source per locus
#
# Contested parameters are flags:
#   --bsj-min   minimum back-splice reads in at least one sample (default 2)
#   --alpha     nominal p threshold                              (default 0.05)
#   --lfc-cut   |log2 fold change| threshold                     (default 0.5)
#
# No ComBat_seq (S. Urquiza, 2 Nov 2026). Unpaired design ~ condition, as R02
# uses for the same libraries (B. Borges, 22 Dec 2026).
#
# Usage:   Rscript scripts/R/04b_circRNA_de_temporal.R [--in-dir DIR] [--out-dir DIR]
#          Rscript scripts/R/04b_circRNA_de_temporal.R --help
#
# RECONSTRUCTED: no original script for this step was supplied. Rebuilt from
# archive/final_package_v3_original/02_CIRCRNA_UPSTREAM_RAW_PROVENANCE/
# (01_circexp3.Rmd, 02_ciriquant.Rmd, 03_tool_comparation.Rmd).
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
                help = "pipeline results folder holding R04 and stage 15 [default %default]"),
    make_option("--merge-dir", type = "character", default = NULL,
                help = "R04 output [default <in-dir>/R04_circRNA_annotation_merge]"),
    make_option("--ciri-as-dir", type = "character", default = NULL,
                help = "stage 15 output [default <in-dir>/15_ciri_as]"),
    make_option("--genome-fasta", type = "character", default = NULL,
                help = paste("genome FASTA the circRNAs were called on [default",
                             "$GENOME_FASTA, else references/Rattus_norvegicus.GRCr8.dna.primary_assembly.fa]")),
    make_option("--out-dir", type = "character", default = NULL,
                help = "[default <in-dir>/R04b_circRNA_de_temporal]"),
    make_option("--bsj-min", type = "integer", default = 2,
                help = paste("Minimum back-splice reads in at least one sample.",
                             "2 is the manuscript Methods rule; 3 reproduces the",
                             "historical notebook code (readNumber > 2).",
                             "[default %default]")),
    make_option("--lfc-cut", type = "double", default = 0.5, help = "[default %default]"),
    make_option("--alpha", type = "double", default = 0.05,
                help = "nominal p threshold [default %default]")),
  description = paste(
    "\nR04b: per-caller circRNA DESeq2 at 6 h and 24 h, the combined DE tables,",
    "\nand the IntaRNA target FASTAs built from exon structure.",
    "\n\n*** RECONSTRUCTED - see the header and docs/OPEN_ISSUES.md. ***")))

in_dir    <- normalizePath(opt$`in-dir`, winslash = "/", mustWork = FALSE)
merge_dir <- opt$`merge-dir`   %||% file.path(in_dir, "R04_circRNA_annotation_merge")
as_dir    <- opt$`ciri-as-dir` %||% file.path(in_dir, "15_ciri_as")
genome    <- opt$`genome-fasta` %||%
  (if (nzchar(Sys.getenv("GENOME_FASTA"))) Sys.getenv("GENOME_FASTA")) %||%
  file.path(suz_repo_root(), "references", "Rattus_norvegicus.GRCr8.dna.primary_assembly.fa")
out_dir   <- ensure_out_dir(opt$`out-dir` %||% file.path(in_dir, "R04b_circRNA_de_temporal"))
callers   <- c("circexplorer", "ciriquant")

message("=====================================================================")
message("[R04b] RECONSTRUCTED STAGE")
message("[R04b]   BSJ minimum reads : ", opt$`bsj-min`,
        if (opt$`bsj-min` == 2) "  (the manuscript Methods rule, >= 2)"
        else if (opt$`bsj-min` == 3) "  (the historical notebook code, readNumber > 2)" else "")
message("[R04b]   nominal p < ", opt$alpha, ", |log2FC| >= ", opt$`lfc-cut`)
message("[R04b]   DESeq2 per caller, design ~ condition; CIRCexplorer2 result first")
message("[R04b]   in-dir : ", in_dir)
message("[R04b]   out-dir: ", out_dir)
message("=====================================================================")

# --- 0) fixed inputs, all checked before any work ----------------------------
f_ann    <- file.path(merge_dir, "all_circrnas.csv")
f_table  <- file.path(merge_dir, "circRNA_sample_table.csv")
f_exons  <- file.path(merge_dir, "circRNA_exons_circexplorer.tsv")
f_counts <- setNames(
  as.vector(outer(callers, c("6", "24"), function(c, t)
    file.path(merge_dir, paste0("bsj_count_matrix_unfiltered_", c, "_", t, ".txt")))),
  as.vector(outer(callers, c("6", "24"), paste, sep = "_")))
stopifnot_files <- function(f) {
  absent <- f[!file.exists(f)]
  if (length(absent)) stop("missing input(s):\n  ", paste(absent, collapse = "\n  "), call. = FALSE)
}
stopifnot_files(c(f_ann, f_table, f_exons, f_counts))

samples <- read.csv(f_table, stringsAsFactors = FALSE)
need <- c("label", "sample_id", "treatment", "time")
if (!all(need %in% names(samples)))
  stop(basename(f_table), " lacks column(s): ", paste(setdiff(need, names(samples)), collapse = ", "), call. = FALSE)
f_as <- file.path(as_dir, "AS_results", paste0(samples$sample_id, ".ASout.list"))
stopifnot_files(c(f_as, genome))

all_circ <- read_auto(f_ann)
write_input_manifest(c(list(locus_annotation = f_ann, sample_table = f_table,
                            circexplorer_exons = f_exons, genome = genome),
                       as.list(f_counts), setNames(as.list(f_as), basename(f_as))), out_dir)
suppressPackageStartupMessages({ library(DESeq2); library(Biostrings) })

# --- 1) per caller: counts, BSJ filter, DESeq2 --------------------------------
read_counts <- function(caller, tp) {
  m <- read.delim(f_counts[[paste(caller, sub("h$", "", tp), sep = "_")]],
                  check.names = FALSE, stringsAsFactors = FALSE)
  st <- samples[samples$time == tp, ]
  if (!setequal(setdiff(names(m), "circRNA_ID"), st$label))
    stop(caller, " ", tp, " matrix columns do not match the sample table: ",
         paste(setdiff(names(m), "circRNA_ID"), collapse = ", "), call. = FALSE)
  cm <- as.matrix(m[, st$label, drop = FALSE]); rownames(cm) <- m$circRNA_ID
  # CIRIquant reports fractional BSJ counts; DESeq2 needs integers. Round,
  # do not truncate.
  frac <- abs(cm - round(cm)) > 1e-8
  if (any(frac)) message("[R04b] ", caller, " ", tp, ": ", sum(frac),
                         " fractional counts rounded to the nearest integer")
  cm <- round(cm); storage.mode(cm) <- "integer"
  n0 <- nrow(cm)
  cm <- cm[apply(cm, 1, function(r) any(r >= opt$`bsj-min`)), , drop = FALSE]
  message("[R04b] ", caller, " ", tp, ": BSJ filter (>= ", opt$`bsj-min`,
          " in at least one sample) kept ", nrow(cm), " of ", n0, " loci")
  list(counts = cm, coldata = st)
}

run_deseq <- function(x, caller, tp) {
  cd <- data.frame(row.names = x$coldata$label,
                   condition = factor(ifelse(x$coldata$treatment == "NE", "NE", "Ctrl"),
                                      levels = c("Ctrl", "NE")))
  if (nrow(x$counts) < 2 || any(table(cd$condition) < 2))
    stop(caller, " ", tp, ": too few loci or samples for DESeq2", call. = FALSE)
  dds <- DESeqDataSetFromMatrix(x$counts, cd, design = ~ condition)
  # Back-splice counts are sparse; when every locus has a zero in some sample
  # the default median-of-ratios size factors cannot be computed, and DESeq2's
  # own sparse-data estimator (poscounts) is used instead. Logged either way.
  sf <- tryCatch({ estimateSizeFactors(dds); "ratio" },
                 error = function(e) "poscounts")
  dds <- estimateSizeFactors(dds, type = sf)
  dds <- DESeq(dds, quiet = TRUE)
  message("[R04b] ", caller, " ", tp, ": DESeq2 on ", nrow(dds), " loci, size factors: ", sf)
  res <- as.data.frame(results(dds, contrast = c("condition", "NE", "Ctrl")))
  res$circRNA_ID <- rownames(res)
  attr(res, "size_factor_type") <- sf
  res
}

status_of <- function(p, lfc) case_when(
  !is.na(p) & p < opt$alpha & lfc >=  opt$`lfc-cut` ~ "Up",
  !is.na(p) & p < opt$alpha & lfc <= -opt$`lfc-cut` ~ "Down",
  TRUE ~ "Unchanged")

per_tp <- list(); sf_log <- character()
for (tp in c("6h", "24h")) {
  res <- list(); cnt <- list()
  for (caller in callers) {
    x <- read_counts(caller, tp)
    r <- run_deseq(x, caller, tp)
    sf_log <- c(sf_log, paste0(caller, " ", tp, ": ", attr(r, "size_factor_type")))
    r$status <- status_of(r$pvalue, r$log2FoldChange)
    readr::write_tsv(r %>% select(circRNA_ID, everything()),
                     file.path(out_dir, sprintf("circRNA_DE_%s_%s.txt", caller, tp)))
    res[[caller]] <- r; cnt[[caller]] <- x$counts
  }
  # Fixed priority, set before looking at results: CIRCexplorer2 where its
  # result has a p value, otherwise CIRIquant. Never the smaller p value.
  use_c3 <- res$circexplorer$circRNA_ID[!is.na(res$circexplorer$pvalue)]
  comb <- bind_rows(
    res$circexplorer %>% filter(circRNA_ID %in% use_c3) %>% mutate(de_source = "circexplorer"),
    res$ciriquant    %>% filter(!circRNA_ID %in% use_c3) %>% mutate(de_source = "ciriquant"))
  per_tp[[tp]] <- list(res = comb, counts = cnt)
  message("[R04b] ", tp, ": combined ", nrow(comb), " loci (CIRCexplorer2 ",
          sum(comb$de_source == "circexplorer"), ", CIRIquant ",
          sum(comb$de_source == "ciriquant"), "); Up ", sum(comb$status == "Up"),
          ", Down ", sum(comb$status == "Down"))
}

# --- 2) exon structure for every Up/Down locus --------------------------------
# CIRI-AS <sample>.ASout.list: one row per cirexon of each circRNA (circRNA_id
# chr:start|end, strand, #junction_reads, cirexon_start, cirexon_end; 1-based).
# Per circRNA the sample with the most junction reads is used, and only if its
# cirexons start at the circle's start and end at its end.
read_ciri_as <- function(f, sample_id) {
  x <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  if (!nrow(x)) return(NULL)
  need <- c("circRNA_id", "chr", "start", "end", "strand", "#junction_reads",
            "cirexon_start", "cirexon_end")
  if (!all(need %in% names(x)))
    stop(basename(f), ": not a CIRI-AS .list file (columns: ",
         paste(names(x), collapse = ", "), ")", call. = FALSE)
  tibble(circRNA_ID = x$circRNA_id, chr = as.character(x$chr),
         start = as.numeric(x$start), end = as.numeric(x$end),
         strand = x$strand, reads = as.numeric(x$`#junction_reads`),
         ex_start = as.numeric(x$cirexon_start), ex_end = as.numeric(x$cirexon_end),
         sample_id = sample_id)
}
as_long <- map2_dfr(f_as, samples$sample_id, read_ciri_as)
as_struct <- if (nrow(as_long)) {
  as_long %>%
    group_by(circRNA_ID, sample_id) %>%
    arrange(ex_start, .by_group = TRUE) %>%
    summarise(chr = dplyr::first(chr), strand = dplyr::first(strand), reads = dplyr::first(reads),
              complete = dplyr::first(ex_start) == dplyr::first(start) & dplyr::last(ex_end) == dplyr::first(end),
              exon_starts = paste(ex_start, collapse = ","),
              exon_ends = paste(ex_end, collapse = ","), .groups = "drop") %>%
    filter(complete, strand %in% c("+", "-")) %>%
    arrange(circRNA_ID, dplyr::desc(reads), match(sample_id, samples$sample_id)) %>%
    distinct(circRNA_ID, .keep_all = TRUE) %>%
    transmute(circRNA_ID, chr, strand, exon_starts, exon_ends,
              sequence_source = "CIRI-AS", source_sample = sample_id)
} else tibble()
c3_struct <- read.delim(f_exons, stringsAsFactors = FALSE) %>%
  filter(strand %in% c("+", "-")) %>%
  transmute(circRNA_ID, chr = as.character(chr), strand, exon_starts, exon_ends,
            sequence_source = "CIRCexplorer2", source_sample)
structure_tbl <- bind_rows(as_struct, c3_struct %>% filter(!circRNA_ID %in% as_struct$circRNA_ID))
message("[R04b] exon structures: CIRI-AS ", nrow(as_struct),
        ", CIRCexplorer2 fallback ", sum(structure_tbl$sequence_source == "CIRCexplorer2"))

# --- 3) sequences from the genome ---------------------------------------------
de_ids <- unique(unlist(lapply(per_tp, function(z) z$res$circRNA_ID[z$res$status != "Unchanged"])))
need_struct <- structure_tbl %>% filter(circRNA_ID %in% de_ids)
fai <- fasta.index(genome)
fai$seqname <- sub("\\s.*$", "", fai$desc)
seq_of <- setNames(character(nrow(need_struct)), need_struct$circRNA_ID)
for (ch in unique(need_struct$chr)) {
  i <- which(fai$seqname == ch)
  if (length(i) != 1) stop("chromosome ", ch, " not found once in ", genome, call. = FALSE)
  chr_seq <- readDNAStringSet(fai[i, ])[[1]]
  rows <- which(need_struct$chr == ch)
  for (k in rows) {
    st <- as.numeric(strsplit(need_struct$exon_starts[k], ",")[[1]])
    en <- as.numeric(strsplit(need_struct$exon_ends[k], ",")[[1]])
    if (any(en > length(chr_seq)) || any(st < 1) || any(en < st))
      stop(need_struct$circRNA_ID[k], ": exon outside chromosome ", ch, call. = FALSE)
    s <- do.call(xscat, lapply(seq_along(st), function(j) subseq(chr_seq, st[j], en[j])))
    if (need_struct$strand[k] == "-") s <- reverseComplement(s)
    seq_of[[need_struct$circRNA_ID[k]]] <- as.character(s)
  }
}
need_struct$length <- nchar(seq_of[need_struct$circRNA_ID])

# --- 4) combined DE tables, count matrices, FASTAs ----------------------------
for (tp in c("6h", "24h")) {
  z <- per_tp[[tp]]
  de <- z$res %>%
    left_join(all_circ, by = "circRNA_ID") %>%
    left_join(need_struct %>% select(circRNA_ID, strand, length, sequence_source, source_sample),
              by = "circRNA_ID") %>%
    mutate(timepoint = tp,
           regulations = status,
           circRNA_ID2 = paste0(circRNA_ID, " | ", coalesce(host_gene, "none")),
           circRNA_id_AS = if_else(!is.na(length), paste0(circRNA_ID, "_", length), NA_character_)) %>%
    select(circRNA_ID, chr, Start, End, strand, host_gene, software, de_source,
           timepoint, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj,
           status, regulations, circRNA_ID2, length, circRNA_id_AS,
           sequence_source, source_sample) %>%
    arrange(pvalue)
  fn <- sprintf("%s_circRNA_sequences_de%s_DE_complete_table.txt",
                if (tp == "6h") "06" else "07", sub("h$", "", tp))
  readr::write_tsv(de, file.path(out_dir, fn), na = "NA")
  message("[out] ", fn, "  (", nrow(de), " loci; Up ", sum(de$status == "Up"),
          ", Down ", sum(de$status == "Down"), ")")

  # raw counts of each locus from the caller its result came from
  labs <- samples$label[samples$time == tp]
  rc <- bind_rows(lapply(callers, function(cl) {
    ids <- de$circRNA_ID[de$de_source == cl]
    m <- z$counts[[cl]][ids, labs, drop = FALSE]
    as_tibble(m, rownames = "circRNA_ID")
  })) %>% arrange(circRNA_ID)
  fn <- paste0("raw_count_matrix_all_", sub("h$", "", tp), ".txt")
  readr::write_tsv(rc, file.path(out_dir, fn))
  message("[out] ", fn, "  (", nrow(rc), " loci x ", length(labs), " samples)")

  for (dir_lab in c("UP", "DOWN")) {
    sel <- de %>% filter(status == if (dir_lab == "UP") "Up" else "Down")
    has <- sel %>% filter(!is.na(length))
    compact <- paste(has$chr, has$Start, has$End, sep = "_")
    host <- str_replace_all(coalesce(has$host_gene, "none"), "[|\\s]", ",")
    # header read by R21 (parse_circ_intarna_id1):
    #   <tp>|<UP/DOWN>|<chr>_<start>_<end>|<chr>_<start>_<end>_<host>|<length>
    hdr <- paste(tp, dir_lab, compact, paste0(compact, "_", host), has$length, sep = "|")
    fa <- file.path(out_dir, sprintf("circRNA_%s_%s_all_records.fa", dir_lab, tp))
    writeLines(if (nrow(has)) as.vector(rbind(paste0(">", hdr), seq_of[has$circRNA_ID])) else character(), fa)
    src <- sel %>% transmute(circRNA_ID, log2FoldChange, pvalue, de_source,
                             sequence_source = coalesce(sequence_source, "none: left out of the FASTA"),
                             source_sample, length)
    readr::write_tsv(src, file.path(out_dir, sprintf("circRNA_%s_%s_sequence_source.tsv", dir_lab, tp)), na = "")
    message("[out] ", basename(fa), "  (", nrow(has), " of ", nrow(sel),
            " circRNAs; CIRI-AS ", sum(has$sequence_source == "CIRI-AS"),
            ", CIRCexplorer2 ", sum(has$sequence_source == "CIRCexplorer2"), ")")
  }
}

writeLines(c(
  "R04b circRNA DE and export - RECONSTRUCTED STAGE",
  "",
  paste0("Samples                : ", paste(samples$sample_id, collapse = ", ")),
  paste0("BSJ minimum reads      : ", opt$`bsj-min`, " in at least one sample"),
  paste0("Nominal p threshold    : ", opt$alpha),
  paste0("|log2FC| threshold     : ", opt$`lfc-cut`),
  "Design                 : ~ condition (NE vs Control), unpaired; no ComBat_seq",
  paste0("Size factors           : ", paste(sf_log, collapse = "; ")),
  "",
  "DESeq2 runs separately on each caller's counts. The combined tables take the",
  "CIRCexplorer2 result where it has a p value, otherwise the CIRIquant result",
  "(column de_source), as 03_tool_comparation.Rmd:91-98 did.",
  "",
  "FASTA sequences are spliced exon sequences, reverse-complemented on the minus",
  "strand: CIRI-AS cirexons where CIRI-AS reconstructed the whole circle, else",
  "the CIRCexplorer2 annotation. A circRNA with neither is left out of the FASTA",
  "and listed in circRNA_*_sequence_source.tsv. No intronic span is used.",
  "",
  "See docs/OPEN_ISSUES.md §7.5."),
  file.path(out_dir, "README_RECONSTRUCTION.txt"))

message("[R04b] complete -> ", out_dir)
