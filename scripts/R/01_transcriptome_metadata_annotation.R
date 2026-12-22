#!/usr/bin/env Rscript
# =============================================================================
# R01 - Transcript metadata, novel-transcript classification and the
#       transcript-to-gene table.
#
# Builds, for the HISAT2 6+24 h dataset:
#   <prefix>_meta_ann.csv                   reference transcripts (Ensembl metadata) with exon counts
#   <prefix>_novel_transcripts_classified.csv  every novel transcript: class code, branch, FEELnc call, category
#   <prefix>_novel_genes.csv                novel genes and their gene-level biotype
#   <prefix>_tx2gene.csv                    every transcript of the merged GTF -> gene (reference or novel)
#   <prefix>_meta_novel_lncRNA.csv          transcripts of novel lncRNA genes (historical layout + new columns)
#   <prefix>_exon_lengths.csv               per-exon table (reference transcripts)
#   <prefix>_incompatible_lncRNA.csv        reference transcripts FEELnc calls lncRNA but Ensembl does not (report only)
#   <prefix>.compatible.gtf                 the reference transcripts retained
#   <prefix>_feelnc_validated.csv           FEELnc relations for known + novel lncRNAs
#   gtf_outputs/<prefix>_final_annotated.gtf
#
# Classification (B. Borges, 22 Dec 2026; docs/CHANGES_FROM_ORIGINALS.md, R01):
#   A transcript is "novel" when its ID is not a reference transcript ID.
#   GffCompare class codes (merged.tmap) route it:
#     novel gene     u, x, i (split into i_sense / i_antisense by comparing the
#                    transcript's strand with the reference transcript whose
#                    intron holds it), y (holds a reference in its intron)
#     novel isoform  c, j, k, m, n, o -> assigned to the reference gene
#                    (ref_gene_id); gene biotype = reference gene_biotype
#     "="            with a non-reference ID -> assigned to the reference gene
#     excluded       e, s, p, r (and any other code): likely artefacts; they
#                    keep their StringTie gene and are flagged in tx2gene
#   Coding potential is FEELnc's (stage 09): coding = in codpot <P>.mRNA.gtf;
#   non-coding = a FEELnc candidate (passed FEELnc_filter, >= 200 nt) not called
#   mRNA (lncRNA or noORF); not_tested = not a FEELnc candidate.
#   Novel gene biotype: protein_coding if any of its transcripts is coding,
#   lncRNA if all tested transcripts are non-coding (mixed genes flagged);
#   not_tested if none was tested. A non-coding transcript of a novel
#   protein-coding gene is "novel_noncoding". lncRNA subtype from the longest
#   tested transcript: u intergenic, i_sense sense_intronic, i_antisense
#   antisense_intronic, x antisense_exonic, y intron_host.
#
# This is the only stage that queries Ensembl. The archive host is pinned in
# scripts/R/lib/ensembl.R, driven by metadata/reference_release.tsv.
#
# Usage:   Rscript scripts/R/01_transcriptome_metadata_annotation.R [--in-dir DIR] [--out-dir DIR]
#          Rscript scripts/R/01_transcriptome_metadata_annotation.R --dry-run-biomart
#          Rscript scripts/R/01_transcriptome_metadata_annotation.R --help
#
# Inputs are read from fixed paths; nothing is searched for, and a missing file
# stops the stage. Under --in-dir (the pipeline results folder):
#   07_gffcompare/merged.tmap
#   09_feelnc_classify/lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt
#   09_feelnc_classify/CNE_6_24_HISAT2.annotated.gtf        (FEELnc candidates)
#   09_feelnc_classify/codpot/CNE_6_24_HISAT2.mRNA.gtf      (FEELnc coding calls)
#   09d_transcripts/CNE_6_24_HISAT2.annotated.lncRNA_tx.gtf
#   09d_transcripts/filtered_merged_CNE_6_24_HISAT2.annotated.gtf
# and the reference GTF of the active release (metadata/reference_release.tsv)
# under $REF_DIR (default <repo>/references), as stage 00 writes it.
# --tmap, --feelnc-classes, --feelnc-candidates, --feelnc-mrna, --lncrna-gtf,
# --other-rna-gtf and --ref-gtf override them.
#
# Requires bash stages 00, 07 and 09 through 09e.
#
# Adapted from the transcriptome-metadata notebook (B. Borges). The shell steps
# it depends on are in archive/transcriptome_metadata_original/.
# Changes from the original are listed in docs/CHANGES_FROM_ORIGINALS.md
# =============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(rtracklayer)
  library(GenomicRanges)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(readr)
})

here <- dirname(normalizePath(sub("^--file=", "",
         commandArgs(trailingOnly = FALSE)[grepl("^--file=",
         commandArgs(trailingOnly = FALSE))][1]), winslash = "/"))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "ensembl.R"))

# --- CLI ---------------------------------------------------------------------
option_list <- list(
  make_option("--tmap", type = "character", default = NULL,
              help = "gffcompare .tmap file [stage 07]"),
  make_option("--feelnc-classes", type = "character", default = NULL,
              help = "FEELnc classifier output, lncRNA_classes_*_1kb_100kb.txt [stage 09]"),
  make_option("--feelnc-candidates", type = "character", default = NULL,
              help = "FEELnc_filter output, <PREFIX>.annotated.gtf [stage 09]"),
  make_option("--feelnc-mrna", type = "character", default = NULL,
              help = "FEELnc_codpot coding calls, codpot/<PREFIX>.mRNA.gtf [stage 09]"),
  make_option("--lncrna-gtf", type = "character", default = NULL,
              help = "<id>.annotated.lncRNA_tx.gtf [stage 09d]"),
  make_option("--other-rna-gtf", type = "character", default = NULL,
              help = "filtered_merged_<id>.annotated.gtf [stage 09e]"),
  make_option("--ref-gtf", type = "character", default = NULL,
              help = paste("reference Ensembl GTF used by GffCompare [default",
                           "$REF_DIR/<gtf of the active release in metadata/reference_release.tsv>]")),
  make_option("--in-dir", type = "character", default = "results",
              help = "pipeline results folder holding the stage 07/09/09d outputs [default %default]"),
  make_option("--out-dir", type = "character", default = NULL,
              help = "output directory [default <in-dir>/R01_transcriptome_metadata]"),
  make_option("--prefix", type = "character", default = "hisat2_6_24",
              help = "output filename prefix [default %default]"),
  make_option("--biomart-host", type = "character", default = NULL,
              help = paste0("Ensembl archive host [default ",
                            SUZ_ENSEMBL_HOST_DEFAULT, "]")),
  make_option("--dry-run-biomart", action = "store_true", default = FALSE,
              help = "Only verify the pinned Ensembl host resolves, then exit.")
)
opt <- parse_args(OptionParser(
  option_list = option_list,
  description = paste(
    "\nR01: reference transcript metadata (_meta_ann.csv), classification of",
    "\nnovel transcripts by GffCompare class code and FEELnc coding call, the",
    "\nnovel-gene and transcript-to-gene tables, _meta_novel_lncRNA.csv, exon",
    "\nlengths, the FEELnc-validated relations and the final annotated GTF.",
    "\n\nRequires bash stages 00, 07, 09, 09b, 09c, 09d and 09e.")))

# --- smoke test ---------------------------------------------------------------
if (isTRUE(opt$`dry-run-biomart`)) {
  message("[R01] --dry-run-biomart: verifying the pinned Ensembl archive only.")
  info <- check_ensembl_connection(host = opt$`biomart-host`)
  message("[R01] OK. host=", info$host, "  dataset=", info$dataset,
          "  version=", info$version)
  quit(status = 0)
}

out_dir <- ensure_out_dir(opt$`out-dir` %||%
                          file.path(opt$`in-dir`, "R01_transcriptome_metadata"))
gtf_out_dir <- ensure_out_dir(file.path(out_dir, "gtf_outputs"))
prefix <- opt$prefix

# Fixed paths under --in-dir, no search: an old copy elsewhere can never be
# picked up. Stops if the file is missing.
in_file <- function(stage_dir, f) {
  p <- file.path(opt$`in-dir`, stage_dir, f)
  if (!file.exists(p)) stop("input not found: ", p, call. = FALSE)
  normalizePath(p, winslash = "/")
}
must_exist <- function(p) {
  if (!file.exists(p)) stop("input not found: ", p, call. = FALSE)
  normalizePath(p, winslash = "/")
}

# Reference GTF: the basename comes from the active row of
# metadata/reference_release.tsv (as in scripts/bash/_references.sh), the
# folder from $REF_DIR (default <repo>/references).
default_ref_gtf <- function() {
  repo <- suz_repo_root()
  rel_path <- file.path(repo, "metadata", "reference_release.tsv")
  rel_tab <- utils::read.delim(rel_path, stringsAsFactors = FALSE)
  rel <- suz_ensembl_release(repo)
  gtf_name <- rel_tab$gtf[as.character(rel_tab$release) == rel]
  if (length(gtf_name) != 1 || !nzchar(gtf_name))
    stop("no gtf for release ", rel, " in metadata/reference_release.tsv", call. = FALSE)
  ref_dir <- Sys.getenv("REF_DIR", unset = file.path(repo, "references"))
  file.path(ref_dir, gtf_name)
}

inputs <- list(
  tmap          = if (!is.null(opt$tmap)) must_exist(opt$tmap) else
                    in_file("07_gffcompare", "merged.tmap"),
  feelnc        = if (!is.null(opt$`feelnc-classes`)) must_exist(opt$`feelnc-classes`) else
                    in_file("09_feelnc_classify", "lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt"),
  feelnc_cand   = if (!is.null(opt$`feelnc-candidates`)) must_exist(opt$`feelnc-candidates`) else
                    in_file("09_feelnc_classify", "CNE_6_24_HISAT2.annotated.gtf"),
  feelnc_mrna   = if (!is.null(opt$`feelnc-mrna`)) must_exist(opt$`feelnc-mrna`) else
                    in_file(file.path("09_feelnc_classify", "codpot"), "CNE_6_24_HISAT2.mRNA.gtf"),
  lncrna_gtf    = if (!is.null(opt$`lncrna-gtf`)) must_exist(opt$`lncrna-gtf`) else
                    in_file("09d_transcripts", "CNE_6_24_HISAT2.annotated.lncRNA_tx.gtf"),
  other_rna_gtf = if (!is.null(opt$`other-rna-gtf`)) must_exist(opt$`other-rna-gtf`) else
                    in_file("09d_transcripts", "filtered_merged_CNE_6_24_HISAT2.annotated.gtf"),
  ref_gtf       = must_exist(opt$`ref-gtf` %||% default_ref_gtf())
)
write_input_manifest(inputs, out_dir)

summaries <- list()
sw <- function(name, df) {
  summaries[[name]] <<- df
  write_out(df, out_dir, paste0("SUMMARY_", name, ".csv"))
}

# transcript_id values of a GTF, read as text (FEELnc outputs can be large and
# only the IDs are needed).
gtf_tx_ids <- function(path) {
  x <- readLines(path, warn = FALSE)
  unique(sub('^.*transcript_id "([^"]+)".*$', "\\1",
             x[grepl('transcript_id "', x, fixed = TRUE)]))
}

# --- Step 1: load -------------------------------------------------------------
message("[R01] Step 1/9  loading inputs")
tmap_data         <- read.table(inputs$tmap,   sep = "\t", header = TRUE,
                                stringsAsFactors = FALSE, quote = "",
                                comment.char = "")
feelnc_data       <- read.table(inputs$feelnc, sep = "\t", header = TRUE)
lncrna_gtf_raw    <- rtracklayer::import(inputs$lncrna_gtf)
other_rna_gtf_raw <- rtracklayer::import(inputs$other_rna_gtf)
feelnc_cand_ids   <- gtf_tx_ids(inputs$feelnc_cand)
feelnc_mrna_ids   <- gtf_tx_ids(inputs$feelnc_mrna)

ref_gr <- rtracklayer::import(inputs$ref_gtf)
ref_tx <- as.data.frame(ref_gr[ref_gr$type == "transcript"]) %>%
  transmute(ref_transcript_id = transcript_id,
            ref_tx_gene_id    = gene_id,
            ref_tx_strand     = as.character(strand))
ref_genes <- as.data.frame(ref_gr[ref_gr$type == "gene"])
ref_genes <- ref_genes %>%
  transmute(ref_gene_id      = gene_id,
            ref_gene_name    = if ("gene_name" %in% names(ref_genes)) gene_name else NA_character_,
            ref_gene_biotype = if ("gene_biotype" %in% names(ref_genes)) gene_biotype else NA_character_) %>%
  distinct(ref_gene_id, .keep_all = TRUE)
rm(ref_gr)
if (!nrow(ref_tx) || !nrow(ref_genes))
  stop("reference GTF has no transcript or gene records: ", inputs$ref_gtf, call. = FALSE)
if (all(is.na(ref_genes$ref_gene_biotype)))
  stop("reference GTF has no gene_biotype attribute: ", inputs$ref_gtf, call. = FALSE)
ref_tx_ids <- unique(ref_tx$ref_transcript_id)

sw("01_load", data.frame(
  File = c("TMAP", "FEELnc classes", "FEELnc candidates", "FEELnc codpot mRNA",
           "lncRNA GTF", "Other RNA GTF", "Reference GTF transcripts"),
  Entries = c(nrow(tmap_data), nrow(feelnc_data), length(feelnc_cand_ids),
              length(feelnc_mrna_ids), length(lncrna_gtf_raw),
              length(other_rna_gtf_raw), nrow(ref_tx)),
  Unique_Transcripts = c(length(unique(tmap_data$qry_id)),
                         length(unique(feelnc_data$lncRNA_transcript)),
                         length(feelnc_cand_ids), length(feelnc_mrna_ids),
                         length(unique(lncrna_gtf_raw$transcript_id)),
                         length(unique(other_rna_gtf_raw$transcript_id)),
                         length(ref_tx_ids))))

# --- Step 2: strand filter + stranded exports ---------------------------------
message("[R01] Step 2/9  strand filtering")
lncrna_gtf    <- lncrna_gtf_raw[strand(lncrna_gtf_raw) != "*"]
other_rna_gtf <- other_rna_gtf_raw[strand(other_rna_gtf_raw) != "*"]

export(lncrna_gtf,
       file.path(out_dir, sub("\\.gtf$", ".stranded.gtf", basename(inputs$lncrna_gtf))),
       format = "gtf")
export(other_rna_gtf,
       file.path(out_dir, sub("\\.gtf$", ".stranded.gtf", basename(inputs$other_rna_gtf))),
       format = "gtf")

sw("02_strand_filter", data.frame(
  RNA_Type = c("lncRNA", "Other RNA"),
  Raw_Count = c(length(unique(lncrna_gtf_raw$transcript_id)),
                length(unique(other_rna_gtf_raw$transcript_id))),
  Stranded_Count = c(length(unique(lncrna_gtf$transcript_id)),
                     length(unique(other_rna_gtf$transcript_id))),
  Removed = c(length(unique(lncrna_gtf_raw$transcript_id)) - length(unique(lncrna_gtf$transcript_id)),
              length(unique(other_rna_gtf_raw$transcript_id)) - length(unique(other_rna_gtf$transcript_id)))))

lncrna_ids    <- unique(mcols(lncrna_gtf)$transcript_id)
other_rna_ids <- unique(mcols(other_rna_gtf)$transcript_id)

tmap_lncrna    <- tmap_data %>% filter(qry_id %in% lncrna_ids)    %>% mutate(pred_biotype = "lncRNA")
tmap_other_rna <- tmap_data %>% filter(qry_id %in% other_rna_ids) %>% mutate(pred_biotype = NA_character_)
tmap_combined  <- bind_rows(tmap_lncrna, tmap_other_rna)

# --- Step 2a: class-code summary ----------------------------------------------
sw("02a_class_codes", tmap_combined %>%
     mutate(id_type = ifelse(qry_id %in% ref_tx_ids, "reference_id", "novel_id")) %>%
     group_by(id_type, pred_biotype, class_code) %>%
     summarise(count = n(), .groups = "drop") %>%
     mutate(pred_biotype = ifelse(is.na(pred_biotype), "other_RNA", pred_biotype)) %>%
     pivot_wider(names_from = c(id_type, pred_biotype), values_from = count,
                 values_fill = 0))

# --- Step 3: biomaRt ----------------------------------------------------------
message("[R01] Step 3/9  biomaRt annotation of the reference transcripts")
tx_attributes <- c("chromosome_name", "ensembl_gene_id", "ensembl_transcript_id",
                   "external_transcript_name", "external_gene_name",
                   "transcript_start", "transcript_end", "transcript_length",
                   "gene_biotype", "transcript_biotype", "strand")

ensembl_mart <- connect_ensembl(host = opt$`biomart-host`)
# Reference transcripts are those whose ID is in the reference GTF, whatever
# class code GffCompare gave them (the historical rule, class "=", "c", "k",
# also caught reference IDs only, but missed reference IDs with other codes).
annotated_tx_ids <- tmap_combined %>%
  filter(qry_id %in% ref_tx_ids) %>% pull(qry_id)

meta_annotated <- suz_getBM(attributes = tx_attributes,
                            filters = "ensembl_transcript_id",
                            values = annotated_tx_ids, mart = ensembl_mart)

if (nrow(meta_annotated) > 0) {
  meta_annotated$strand <- ifelse(meta_annotated$strand == 1, "+", "-")
} else {
  stop("biomaRt returned no records for ", length(unique(annotated_tx_ids)),
       " transcript IDs. The historical run retrieved ~95,000. Check the host ",
       "and that the transcript IDs are Ensembl IDs for this release.",
       call. = FALSE)
}

sw("03_biomart", data.frame(
  Step = c("Transcripts sent to biomaRt", "Metadata records retrieved",
           "Ensembl host"),
  Count = c(length(unique(annotated_tx_ids)), nrow(meta_annotated),
            NA_integer_),
  Detail = c(NA, NA, suz_ensembl_host(opt$`biomart-host`))))

meta_annotated <- left_join(
  meta_annotated,
  tmap_combined %>% select(qry_id, class_code, len, ref_match_len, pred_biotype),
  by = c("ensembl_transcript_id" = "qry_id"))

# --- Step 4: biotype report + reference GTF -----------------------------------
# Reference transcripts keep their Ensembl biotype. The historical step removed
# those FEELnc called lncRNA against Ensembl (classes other than "=" and "c");
# under the gene-level rule (labels follow the reference gene_biotype) FEELnc's
# call on a reference transcript is reported, not acted on.
message("[R01] Step 4/9  FEELnc vs Ensembl biotype report")
incompatible_lncrna <- meta_annotated %>%
  filter(pred_biotype == "lncRNA" & transcript_biotype != "lncRNA")
write_out(incompatible_lncrna, out_dir, paste0(prefix, "_incompatible_lncRNA.csv"))

meta_annotated_final <- meta_annotated

compatible_ids <- unique(meta_annotated_final$ensembl_transcript_id)
all_known_stranded_gtf <- c(lncrna_gtf, other_rna_gtf)
compatible_gtf_gr <- all_known_stranded_gtf[
  mcols(all_known_stranded_gtf)$transcript_id %in% compatible_ids]
export(compatible_gtf_gr, file.path(out_dir, paste0(prefix, ".compatible.gtf")),
       format = "gtf")

sw("04_biotype_report", data.frame(
  Category = c("Reference transcripts annotated",
               "FEELnc lncRNA call vs non-lncRNA Ensembl biotype (kept, reported)",
               "Transcripts in compatible GTF"),
  Count = c(nrow(meta_annotated), nrow(incompatible_lncrna),
            length(unique(compatible_gtf_gr$transcript_id)))))

# --- Step 5: exons from the GTF -> _meta_ann.csv ------------------------------
message("[R01] Step 5/9  exon lengths and counts (from the GTF, not biomaRt)")
exons_gr <- compatible_gtf_gr[mcols(compatible_gtf_gr)$type == "exon"]
exon_lengths_df <- NULL

if (length(exons_gr) > 0) {
  biotype_lookup <- meta_annotated_final %>%
    select(ensembl_transcript_id, gene_biotype, transcript_biotype) %>% distinct()
  exon_lengths_df <- as.data.frame(exons_gr) %>%
    dplyr::select(transcript_id, exon_id = exon_number, seqnames, start, end,
                  strand, width) %>%
    left_join(biotype_lookup, by = c("transcript_id" = "ensembl_transcript_id"))
  write_out(exon_lengths_df, out_dir, paste0(prefix, "_exon_lengths.csv"))
  exon_counts <- exon_lengths_df %>%
    group_by(transcript_id) %>% summarise(num_exons = n(), .groups = "drop")
} else {
  exon_counts <- data.frame(transcript_id = character(), num_exons = integer())
}

meta_annotated_with_exons <- meta_annotated_final %>%
  left_join(exon_counts, by = c("ensembl_transcript_id" = "transcript_id")) %>%
  mutate(num_exons = replace_na(num_exons, 0))

sw("05_exons", data.frame(
  Description = c("Known transcripts for exon search", "Total exons found in GTF",
                  "Transcripts with exon info"),
  Count = c(nrow(meta_annotated_final),
            if (!is.null(exon_lengths_df)) nrow(exon_lengths_df) else 0L,
            nrow(exon_counts))))
sw("05_biotypes", meta_annotated_with_exons %>%
     group_by(transcript_biotype) %>% summarise(Count = n(), .groups = "drop") %>%
     arrange(desc(Count)))

write_out(meta_annotated_with_exons, out_dir, paste0(prefix, "_meta_ann.csv"))

# --- Step 6: classify the novel transcripts -----------------------------------
message("[R01] Step 6/9  novel transcript classification (class code + FEELnc)")
NOVEL_GENE_CODES    <- c("u", "x", "i", "y")
NOVEL_ISOFORM_CODES <- c("c", "j", "k", "m", "n", "o")
SUBTYPE <- c(u = "intergenic", i_sense = "sense_intronic",
             i_antisense = "antisense_intronic", x = "antisense_exonic",
             y = "intron_host")

all_tx_raw <- as.data.frame(c(lncrna_gtf_raw, other_rna_gtf_raw)) %>%
  filter(type == "transcript") %>%
  transmute(transcript_id, stringtie_gene_id = gene_id,
            tx_strand = as.character(strand)) %>%
  distinct(transcript_id, .keep_all = TRUE)

novel_all <- tmap_data %>%
  filter(!qry_id %in% ref_tx_ids) %>%
  left_join(all_tx_raw, by = c("qry_id" = "transcript_id"))
n_novel_unstranded <- sum(is.na(novel_all$tx_strand) | novel_all$tx_strand == "*")

novel <- novel_all %>%
  filter(!is.na(tx_strand), tx_strand != "*") %>%
  left_join(ref_tx, by = c("ref_id" = "ref_transcript_id")) %>%
  mutate(
    class_detail = case_when(
      class_code == "i" & is.na(ref_tx_strand) ~ "i_unknown_ref_strand",
      class_code == "i" & tx_strand == ref_tx_strand ~ "i_sense",
      class_code == "i" ~ "i_antisense",
      TRUE ~ class_code),
    branch = case_when(
      class_detail == "i_unknown_ref_strand"  ~ "excluded",
      class_code %in% NOVEL_GENE_CODES        ~ "novel_gene",
      class_code %in% NOVEL_ISOFORM_CODES     ~ "novel_isoform",
      class_code == "="                       ~ "reference_match",
      TRUE                                    ~ "excluded"),
    feelnc_call = case_when(
      qry_id %in% feelnc_mrna_ids ~ "coding",
      qry_id %in% feelnc_cand_ids ~ "noncoding",
      TRUE                        ~ "not_tested"),
    assigned_gene_id = case_when(
      branch %in% c("novel_isoform", "reference_match") ~ ref_gene_id,
      TRUE                                              ~ stringtie_gene_id),
    lncRNA_subtype = ifelse(branch == "novel_gene",
                            unname(SUBTYPE[class_detail]), NA_character_),
    transcript_category = case_when(
      branch == "novel_gene" & feelnc_call == "coding"    ~ "novel_protein_coding",
      branch == "novel_gene" & feelnc_call == "noncoding" ~ "novel_lncRNA",
      branch == "novel_gene"                              ~ "novel_not_tested",
      branch == "novel_isoform"                           ~ "novel_isoform",
      branch == "reference_match"                         ~ "reference_match",
      TRUE ~ paste0("excluded_", class_detail))) %>%
  left_join(ref_genes, by = c("assigned_gene_id" = "ref_gene_id"))

bad_iso <- novel$branch %in% c("novel_isoform", "reference_match") &
  (is.na(novel$assigned_gene_id) | novel$assigned_gene_id %in% c("", "-"))
if (any(bad_iso))
  stop(sum(bad_iso), " novel isoform(s) have no ref_gene_id in merged.tmap, e.g. ",
       paste(head(novel$qry_id[bad_iso], 3), collapse = ", "), call. = FALSE)

novel_classified <- novel %>%
  transmute(transcript_id = qry_id, stringtie_gene_id, strand = tx_strand,
            class_code, class_detail, branch,
            ref_gene_id, ref_id, ref_tx_strand, len, num_exons,
            feelnc_call, transcript_category, lncRNA_subtype,
            assigned_gene_id,
            assigned_gene_name = ifelse(branch %in% c("novel_isoform", "reference_match"),
                                        ref_gene_name, NA_character_),
            assigned_gene_biotype = ifelse(branch %in% c("novel_isoform", "reference_match"),
                                           ref_gene_biotype, NA_character_))

# --- Step 6a: novel genes (gene-level biotype) --------------------------------
novel_genes <- novel_classified %>%
  filter(branch == "novel_gene") %>%
  group_by(gene_id = assigned_gene_id) %>%
  summarise(
    n_transcripts = n(),
    n_tested      = sum(feelnc_call != "not_tested"),
    n_coding      = sum(feelnc_call == "coding"),
    n_noncoding   = sum(feelnc_call == "noncoding"),
    class_details = paste(sort(unique(class_detail)), collapse = ","),
    longest_tested_transcript = {
      t <- feelnc_call != "not_tested"
      if (any(t)) transcript_id[t][which.max(len[t])] else NA_character_ },
    mixed_subtype = n_distinct(lncRNA_subtype[feelnc_call != "not_tested"]) > 1,
    lncRNA_subtype = {
      t <- feelnc_call != "not_tested"
      if (any(t)) lncRNA_subtype[t][which.max(len[t])] else NA_character_ },
    .groups = "drop") %>%
  mutate(
    gene_biotype = case_when(n_coding > 0 ~ "protein_coding",
                             n_tested > 0 ~ "lncRNA",
                             TRUE         ~ "not_tested"),
    mixed_coding = n_coding > 0 & n_noncoding > 0,
    lncRNA_subtype = ifelse(gene_biotype == "lncRNA", lncRNA_subtype, NA_character_))

novel_classified <- novel_classified %>%
  left_join(novel_genes %>% select(gene_id, novel_gene_biotype = gene_biotype,
                                   mixed_coding),
            by = c("assigned_gene_id" = "gene_id")) %>%
  # a non-coding transcript of a novel protein-coding gene is not a lncRNA;
  # subtypes are kept for lncRNA transcripts only
  mutate(transcript_category = ifelse(transcript_category == "novel_lncRNA" &
                                        novel_gene_biotype == "protein_coding",
                                      "novel_noncoding", transcript_category),
         lncRNA_subtype = ifelse(transcript_category == "novel_lncRNA",
                                 lncRNA_subtype, NA_character_))

write_out(novel_classified, out_dir, paste0(prefix, "_novel_transcripts_classified.csv"))
write_out(novel_genes, out_dir, paste0(prefix, "_novel_genes.csv"))

sw("06_novel_class_codes", novel_classified %>%
     count(branch, class_detail, feelnc_call, name = "transcripts") %>%
     arrange(branch, class_detail, feelnc_call) %>%
     bind_rows(data.frame(branch = "excluded", class_detail = "unstranded",
                          feelnc_call = NA_character_,
                          transcripts = n_novel_unstranded)))
sw("06_novel_genes", novel_genes %>%
     count(gene_biotype, lncRNA_subtype, mixed_coding, name = "genes"))

# --- Step 6b: transcript-to-gene table ----------------------------------------
# Every transcript of the merged GTF. Reference transcripts -> their reference
# gene; novel isoforms -> the reference gene; novel genes -> their StringTie
# gene. Excluded and unstranded novel transcripts keep their StringTie gene and
# are marked gene_source = "excluded".
tx2gene <- all_tx_raw %>%
  left_join(ref_tx %>% select(ref_transcript_id, ref_tx_gene_id),
            by = c("transcript_id" = "ref_transcript_id")) %>%
  left_join(novel_classified %>% select(transcript_id, branch, assigned_gene_id),
            by = "transcript_id") %>%
  mutate(
    gene_source = case_when(
      !is.na(ref_tx_gene_id)                            ~ "reference",
      branch %in% c("novel_isoform", "reference_match") ~ "reference",
      branch == "novel_gene"                            ~ "novel",
      TRUE                                              ~ "excluded"),
    gene_id = case_when(
      !is.na(ref_tx_gene_id) ~ ref_tx_gene_id,
      !is.na(assigned_gene_id) & gene_source != "excluded" ~ assigned_gene_id,
      TRUE ~ stringtie_gene_id),
    transcript_status = case_when(
      !is.na(ref_tx_gene_id) ~ "reference",
      !is.na(branch)         ~ branch,
      TRUE                   ~ "excluded_unstranded")) %>%
  select(transcript_id, gene_id, gene_source, transcript_status, stringtie_gene_id)
write_out(tx2gene, out_dir, paste0(prefix, "_tx2gene.csv"))

# --- Step 6c: _meta_novel_lncRNA.csv (historical layout + new columns) --------
novel_lnc_tx <- novel_classified %>%
  filter(branch == "novel_gene", novel_gene_biotype == "lncRNA",
         feelnc_call == "noncoding")

novel_lncrna_gtf_subset <- c(lncrna_gtf, other_rna_gtf)
novel_lncrna_gtf_subset <- novel_lncrna_gtf_subset[
  mcols(novel_lncrna_gtf_subset)$transcript_id %in% novel_lnc_tx$transcript_id]
novel_lncrna_gtf_df <- as.data.frame(novel_lncrna_gtf_subset) %>%
  dplyr::select(seqnames, type, transcript_id, gene_id, start, end, strand)

meta_novel_lncrna <- tmap_data %>%
  filter(qry_id %in% novel_lnc_tx$transcript_id) %>%
  mutate(pred_biotype = "lncRNA")
meta_novel_lncrna_final <- merge(novel_lncrna_gtf_df, meta_novel_lncrna,
                                 by.x = "transcript_id", by.y = "qry_id",
                                 all.x = TRUE)
is_exon <- meta_novel_lncrna_final$type == "exon"
meta_novel_lncrna_final$len[is_exon] <-
  meta_novel_lncrna_final$end[is_exon] - meta_novel_lncrna_final$start[is_exon] + 1
meta_novel_lncrna_final <- meta_novel_lncrna_final %>%
  left_join(novel_lnc_tx %>% select(transcript_id, class_detail, feelnc_call,
                                    transcript_lncRNA_subtype = lncRNA_subtype),
            by = "transcript_id") %>%
  left_join(novel_genes %>% select(gene_id, gene_lncRNA_subtype = lncRNA_subtype,
                                   mixed_subtype),
            by = "gene_id")

sw("06_novel", data.frame(
  Description = c("Novel transcripts (non-reference IDs, stranded)",
                  "Novel genes", "Novel lncRNA genes",
                  "Novel protein-coding genes", "Novel protein-coding genes with mixed calls",
                  "Novel genes not tested by FEELnc",
                  "Novel lncRNA transcripts (in _meta_novel_lncRNA.csv)",
                  "Novel isoforms assigned to reference genes",
                  "Excluded novel transcripts (incl. unstranded)"),
  Count = c(nrow(novel_classified), nrow(novel_genes),
            sum(novel_genes$gene_biotype == "lncRNA"),
            sum(novel_genes$gene_biotype == "protein_coding"),
            sum(novel_genes$mixed_coding),
            sum(novel_genes$gene_biotype == "not_tested"),
            length(unique(meta_novel_lncrna_final$transcript_id)),
            sum(novel_classified$branch %in% c("novel_isoform", "reference_match")),
            sum(novel_classified$branch == "excluded") + n_novel_unstranded)))
write_out(meta_novel_lncrna_final, out_dir,
          paste0(prefix, "_meta_novel_lncRNA.csv"))

# --- Step 7: FEELnc validation ------------------------------------------------
message("[R01] Step 7/9  FEELnc validation")
known_lncrna_ids <- meta_annotated_with_exons %>%
  filter(transcript_biotype == "lncRNA") %>% pull(ensembl_transcript_id)
novel_lncrna_ids <- unique(meta_novel_lncrna_final$transcript_id)
validated_lncrna_ids <- c(known_lncrna_ids, novel_lncrna_ids)

feelnc_validated <- feelnc_data %>%
  filter(lncRNA_transcript %in% validated_lncrna_ids)
write_out(feelnc_validated, out_dir, paste0(prefix, "_feelnc_validated.csv"))

# Recorded for the record: in the historical input every row already had
# isBest == 1 (42,040 of 42,040), so the isBest filter applied downstream in
# R06/R13 is a no-op on this file. See docs/OPEN_ISSUES.md.
n_best <- if ("isBest" %in% names(feelnc_data)) sum(feelnc_data$isBest == 1) else NA_integer_
sw("07_final", data.frame(
  Dataset = c("Final Known Transcripts", "Novel lncRNAs",
              "Validated Known lncRNAs for FEELnc", "Total Validated lncRNAs",
              "Final FEELnc Relations", "FEELnc rows with isBest == 1"),
  Count = c(nrow(meta_annotated_with_exons), length(novel_lncrna_ids),
            length(known_lncrna_ids), length(validated_lncrna_ids),
            nrow(feelnc_validated), n_best)))

# --- Step 8: final combined GTF -----------------------------------------------
message("[R01] Step 8/9  final annotated GTF")
annotated_ids <- unique(meta_annotated_with_exons$ensembl_transcript_id)
novel_keep <- novel_classified %>%
  filter(branch %in% c("novel_isoform", "reference_match") |
         (branch == "novel_gene" & feelnc_call != "not_tested" &
          novel_gene_biotype %in% c("lncRNA", "protein_coding")))
final_ids <- c(annotated_ids, unique(novel_keep$transcript_id))

all_stranded_gtf <- c(lncrna_gtf, other_rna_gtf)
final_gtf_gr <- all_stranded_gtf[mcols(all_stranded_gtf)$transcript_id %in% final_ids]

ann_meta <- meta_annotated_with_exons %>%
  select(transcript_id = ensembl_transcript_id,
         gene_name = external_gene_name,
         transcript_name = external_transcript_name,
         gene_biotype, transcript_biotype) %>%
  mutate(source_new = "Ensembl", assigned_gene_id = NA_character_,
         gene_name = ifelse(is.na(gene_name), "NA", gene_name),
         transcript_name = ifelse(is.na(transcript_name), "NA", transcript_name))

novel_meta <- novel_keep %>%
  left_join(ref_genes %>% select(ref_gene_id, rel_name = ref_gene_name),
            by = "ref_gene_id") %>%
  mutate(rel_name = ifelse(is.na(rel_name) | rel_name == "", ref_gene_id, rel_name),
         source_new = "StringTie",
         is_iso = branch %in% c("novel_isoform", "reference_match"),
         iso_name = ifelse(is.na(assigned_gene_name) | assigned_gene_name == "",
                           assigned_gene_id, assigned_gene_name),
         gene_name = case_when(
           is_iso              ~ iso_name,
           class_detail == "u" ~ paste0("u_", stringtie_gene_id),
           TRUE ~ paste0(class_detail, "_novel_gene_vs_", rel_name)),
         transcript_name = case_when(
           is_iso              ~ paste0(transcript_id, "_novel_isoform_of_", iso_name),
           class_detail == "u" ~ paste0("u_", transcript_id),
           TRUE ~ paste0(transcript_id, "_vs_", rel_name)),
         gene_biotype = ifelse(is_iso, assigned_gene_biotype,
                               paste0("novel_", novel_gene_biotype)),
         transcript_biotype = case_when(
           is_iso                         ~ "novel_isoform",
           feelnc_call == "coding"        ~ "novel_protein_coding",
           transcript_category == "novel_noncoding" ~ "novel_noncoding",
           TRUE ~ paste0("novel_lncRNA_", lncRNA_subtype))) %>%
  select(transcript_id, source_new, gene_name, transcript_name,
         gene_biotype, transcript_biotype, assigned_gene_id)

all_meta_to_add <- bind_rows(ann_meta, novel_meta)
mcols_df_merged <- left_join(as.data.frame(mcols(final_gtf_gr)) %>%
                               select(transcript_id),
                             all_meta_to_add, by = "transcript_id")

final_gtf_gr$source             <- mcols_df_merged$source_new
final_gtf_gr$gene_name          <- mcols_df_merged$gene_name
final_gtf_gr$transcript_name    <- mcols_df_merged$transcript_name
final_gtf_gr$gene_biotype       <- mcols_df_merged$gene_biotype
final_gtf_gr$transcript_biotype <- mcols_df_merged$transcript_biotype
final_gtf_gr$assigned_gene_id   <- mcols_df_merged$assigned_gene_id
final_gtf_gr$xloc <- NULL; final_gtf_gr$ref_gene_id <- NULL
final_gtf_gr$cmp_ref <- NULL; final_gtf_gr$tss_id <- NULL

final_gtf_path <- file.path(gtf_out_dir, paste0(prefix, "_final_annotated.gtf"))
export(final_gtf_gr, final_gtf_path, format = "gtf")
message("[out] ", basename(final_gtf_path))

sw("08_final_gtf", data.frame(
  Description = c("Annotated transcripts in final GTF",
                  "Novel-gene transcripts (lncRNA + protein-coding) in final GTF",
                  "Novel isoforms in final GTF",
                  "Total transcripts in final GTF"),
  Count = c(length(annotated_ids),
            sum(novel_keep$branch == "novel_gene"),
            sum(novel_keep$branch != "novel_gene"),
            length(final_ids))))

message("[R01] Step 9/9  complete -> ", out_dir)
message("[R01] NOTE: the manuscript figures were produced from the Ensembl-114 ",
        "copies of these tables, shipped under data/frozen/. Compare before ",
        "substituting these outputs. See docs/OPEN_ISSUES.md.")
