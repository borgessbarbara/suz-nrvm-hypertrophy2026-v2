#!/usr/bin/env Rscript
# =============================================================================
# R03 - miRNA differential expression.
#
# DESeq2 at 6 h and 24 h, temporal classification, and the miRWalk export
# tables the integration stages read.
#
# Usage:   Rscript scripts/R/03_mirna_deseq2.R [--in-dir DIR] [--out-dir DIR] [--dpi N] [--smallrna-samples TSV]
#          Rscript scripts/R/03_mirna_deseq2.R --help
#
# Adapted from archive/raw_scripts_original/R_scripts/miRNAs_6_24.R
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
                help = "pipeline results folder holding the stage 11 output [default %default]"),
    make_option("--out-dir", type = "character", default = NULL,
                help = "output directory [default <in-dir>/R03_mirna_deseq2]"),
    make_option("--dpi", type = "integer", default = 600,
                help = "raster figure resolution [default %default]"),
    make_option("--smallrna-samples", type = "character", default = NULL,
                help = paste("small-RNA sample sheet; its include_final_analysis",
                             "column picks the 3-vs-3 libraries",
                             "[default $SMALLRNA_SAMPLE_SHEET, else",
                             "metadata/smallRNA_samples.tsv]")),
    make_option("--mirna-list-source", type = "character", default = "per_timepoint",
                help = paste("DE table the four miRNAs_{UP,DOWN}_{6,24}hr.txt lists",
                             "are built from: per_timepoint (DE_miRNA_Up/Down_NE*,",
                             "the tables R14, R21 and R24 use) or mirwalk_export",
                             "(miRNA_DE_NE_vs_Ctrl_*_for_miRWalk.txt)",
                             "[default %default]"))),
  description = "\nR03: miRNA DESeq2 at 6 h and 24 h, temporal classification and the miRWalk export tables\nPorted from miRNAs_6_24.R."))

base_dir <- normalizePath(.opt$`in-dir`, winslash = "/", mustWork = FALSE)
out_dir  <- ensure_out_dir(.opt$`out-dir` %||% file.path(base_dir, "R03_mirna_deseq2"))
.suz_out_root <- out_dir
png_dpi  <- .opt$dpi
dpi_png  <- .opt$dpi
message("[R03] in-dir : ", base_dir)
message("[R03] out-dir: ", out_dir)

# --- input resolution --------------------------------------------------------
# Fixed path, no search: <in-dir>/11_mirge3_output/miR.Counts_<tp>_3v3.csv.
.mirna_counts <- function(fname) {
  p <- file.path(base_dir, "11_mirge3_output", fname)
  if (!file.exists(p)) stop("input not found: ", p, call. = FALSE)
  normalizePath(p, winslash = "/")
}

# --- the 3-vs-3 matrices, built by sample name ------------------------------
# Bash stage 11 quantifies the six kept libraries of each time point and writes
# miR.Counts_<tp>_3v3.csv (miRge3.0's miR.Counts.csv: a miRNA column, then one
# column per library named after its FASTQ, e.g. H1_mi). The libraries kept
# are the sheet's include_final_analysis == "yes" rows (S. Urquiza, 2 Nov 2026:
# SQ5_mi, SQ6_mi, SQ3_mi and SQ4_mi are excluded); they are selected by name
# here too. Columns are renamed
# <condition>_rep<replicate> (Ctrl6_rep1 ...) and ordered Ctrl then NE, by
# replicate. Every section below takes its matrices from here, so no section
# depends on column positions. The two matrices are also written out, under
# the historical names miR.Counts_C6_NE6_3v3_new.csv / _C24_NE24_.
.sheet_path <- .opt$`smallrna-samples` %||%
  (if (nzchar(Sys.getenv("SMALLRNA_SAMPLE_SHEET"))) Sys.getenv("SMALLRNA_SAMPLE_SHEET")) %||%
  file.path(suz_repo_root(), "metadata", "smallRNA_samples.tsv")
if (!file.exists(.sheet_path)) stop("small-RNA sample sheet not found: ", .sheet_path, call. = FALSE)
.mi_sheet <- utils::read.delim(.sheet_path, stringsAsFactors = FALSE, check.names = FALSE)
for (.c in c("sample_id", "condition", "time", "treatment", "replicate", "include_final_analysis")) {
  if (!.c %in% names(.mi_sheet)) stop("sample sheet lacks column: ", .c, call. = FALSE)
}

load_mirna_3v3 <- function(tp) {
  keep <- .mi_sheet[.mi_sheet$time == tp &
                    tolower(.mi_sheet$include_final_analysis) == "yes", ]
  keep <- keep[order(keep$treatment != "Control", keep$replicate), ]
  if (nrow(keep) != 6 || any(table(keep$treatment) != 3)) {
    stop("expected 3 Control + 3 NE included ", tp, " libraries in ", .sheet_path,
         "; found: ", paste(keep$sample_id, collapse = ", "), call. = FALSE)
  }
  f <- .mirna_counts(sprintf("miR.Counts_%s_3v3.csv", tp))
  raw <- utils::read.csv(f, header = TRUE, row.names = 1, check.names = FALSE)
  miss <- setdiff(keep$sample_id, colnames(raw))
  if (length(miss)) {
    stop(basename(f), " has no column for: ", paste(miss, collapse = ", "),
         "\n  columns present: ", paste(colnames(raw), collapse = ", "), call. = FALSE)
  }
  m <- as.matrix(raw[, keep$sample_id, drop = FALSE])
  # miRge writes counts as floats (e.g. 12.0). Round rather than truncate, and
  # say so if any value was not a whole number.
  frac <- abs(m - round(m)) > 1e-8
  if (any(frac, na.rm = TRUE)) {
    warning(basename(f), ": ", sum(frac, na.rm = TRUE),
            " non-integer counts rounded to the nearest integer", call. = FALSE)
  }
  m <- round(m)
  storage.mode(m) <- "integer"
  colnames(m) <- paste0(keep$condition, "_rep", keep$replicate)
  attr(m, "sample_id") <- stats::setNames(keep$sample_id, colnames(m))
  m
}

mirna_3v3 <- list("6h" = load_mirna_3v3("6h"), "24h" = load_mirna_3v3("24h"))
.counts_dir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_3v3_counts"))
for (.tp in names(mirna_3v3)) {
  .nm <- if (.tp == "6h") "miR.Counts_C6_NE6_3v3_new.csv" else "miR.Counts_C24_NE24_3v3_new.csv"
  utils::write.csv(mirna_3v3[[.tp]], file.path(.counts_dir, .nm))
  message("[R03] ", .tp, " 3v3: ",
          paste(sprintf("%s=%s", names(attr(mirna_3v3[[.tp]], "sample_id")),
                        attr(mirna_3v3[[.tp]], "sample_id")), collapse = ", "))
}
utils::write.csv(data.frame(alias = unlist(lapply(mirna_3v3, colnames), use.names = FALSE),
                            sample_id = unlist(lapply(mirna_3v3, function(m) attr(m, "sample_id")),
                                               use.names = FALSE)),
                 file.path(.counts_dir, "miRNA_3v3_sample_map.csv"), row.names = FALSE)

# --- sample table, built once from the sample sheet ---------------------------
# One row per column of cbind(mirna_3v3[["6h"]], mirna_3v3[["24h"]]): Ctrl6,
# NE6, Ctrl24, NE24, replicates ascending (the original's order). Every model
# below takes its colData from here; nothing is laid out by position.
#   pair    the matched Control/NE pair of a replicate at one time point
#           (consecutive sample IDs, one NRVM isolation; docs/OPEN_ISSUES.md
#           §8.1), coded pair1..pair3 within each time point. Whether a 6 h
#           and a 24 h pair share an isolation is not recorded, so the
#           12-sample models nest pair within time.
#   series  H or SQ, the sample-ID prefix (H1-H4 vs SQ*).
build_mirna_coldata <- function(mats) {
  ids <- do.call(c, unname(lapply(mats, function(m) attr(m, "sample_id"))))
  sh  <- .mi_sheet[match(ids, .mi_sheet$sample_id), , drop = FALSE]
  cd <- data.frame(
    sample    = names(ids),
    sample_id = unname(ids),
    treatment = factor(sh$treatment, levels = c("Control", "NE")),
    time      = factor(sh$time, levels = c("6h", "24h")),
    replicate = as.integer(sh$replicate),
    stringsAsFactors = FALSE
  )
  cd$pair <- factor(paste0("pair", ave(cd$replicate, cd$time,
                                       FUN = function(r) match(r, sort(unique(r))))))
  cd$series <- factor(sub("[0-9].*$", "", cd$sample_id))
  cd$group  <- paste(cd$treatment, cd$time, sep = "_")
  rownames(cd) <- cd$sample
  if (anyNA(cd$treatment) || anyNA(cd$time))
    stop("treatment must be Control/NE and time 6h/24h in ", .sheet_path, call. = FALSE)
  if (any(table(cd$time, cd$pair) != 2))
    stop("each time point needs one Control and one NE per pair", call. = FALSE)
  cd
}
mirna_coldata <- build_mirna_coldata(mirna_3v3)
utils::write.csv(mirna_coldata, file.path(.counts_dir, "miRNA_sample_table.csv"),
                 row.names = FALSE)

# ==============================
# Análisis de miRNAs NE 6h / 24h
# ==============================

library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

# Opcional: trabajar en la carpeta donde están los archivos
# setwd("C:/Users/.../TU/CARPETA")

output_dir <- file.path(out_dir, "miRNA_DE_Results")
if (!dir.exists(output_dir)) dir.create(output_dir)

# 1) Cargar matrices de cuentas (6h y 24h) --------------------

# Built by name from the sample sheet (see load_mirna_3v3() above).
counts_6  <- mirna_3v3[["6h"]]
counts_24 <- mirna_3v3[["24h"]]

# 3) Alinear miRNAs entre matrices y fusionar -----------------

common_ids <- intersect(rownames(counts_6), rownames(counts_24))
counts_6   <- counts_6[common_ids, ]
counts_24  <- counts_24[common_ids, ]

mirna_counts <- cbind(counts_6, counts_24)

# Orden de columnas (muestras) consistente: from the sample table
samples_mirna <- mirna_coldata$sample

mirna_counts <- mirna_counts[, samples_mirna]

# 4) Metadatos de las muestras (colData) ----------------------

sampleTable_mirna <- mirna_coldata[, c("sample", "treatment", "time")]

sampleTable_mirna$treatment <- relevel(sampleTable_mirna$treatment, ref = "Control")
sampleTable_mirna$time      <- relevel(sampleTable_mirna$time,      ref = "6h")

# 5) Crear DESeqDataSet y correr DESeq2 -----------------------

dds_mirna <- DESeqDataSetFromMatrix(
  countData = mirna_counts,
  colData   = sampleTable_mirna,
  design    = ~ time + treatment + time:treatment
)

# Prefiltrado: eliminar miRNAs con muy pocas cuentas
keep_mi <- rowSums(counts(dds_mirna)) >= 10
dds_mirna <- dds_mirna[keep_mi, ]

dds_mirna <- DESeq(dds_mirna)
resultsNames(dds_mirna)
# Esperado: "Intercept", "time_24h_vs_6h", "treatment_NE_vs_Control", "time24h.treatmentNE"

colData(dds_mirna)$group <- with(colData(dds_mirna),
                                 paste(treatment, time, sep = "_"))

# 6) Transformación VST y QC ----------------------------------

vsd_mirna <- varianceStabilizingTransformation(dds_mirna, blind = FALSE)

pcaData_mi <- plotPCA(vsd_mirna, intgroup = "group", returnData = TRUE)
percentVar_mi <- round(100 * attr(pcaData_mi, "percentVar"))

p_pca_mi <- ggplot(pcaData_mi,
                   aes(PC1, PC2, color = group)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = name), size = 3) +
  xlab(paste0("PC1: ", percentVar_mi[1], "%")) +
  ylab(paste0("PC2: ", percentVar_mi[2], "%")) +
  theme_bw() +
  ggtitle("PCA – miRNAs NE vs Control (6h / 24h)")

ggsave(file.path(output_dir, "PCA_miRNA_6h_24h.png"),
       p_pca_mi, width = 7, height = 6, dpi = 300)

# Heatmap de distancias
sampleDists_mi <- dist(t(assay(vsd_mirna)))
sampleDistMatrix_mi <- as.matrix(sampleDists_mi)
colors_mi <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

png(file.path(output_dir, "Heatmap_distancias_miRNA.png"),
    width = 2000, height = 1800, res = 250)
pheatmap(sampleDistMatrix_mi,
         clustering_distance_rows = sampleDists_mi,
         clustering_distance_cols = sampleDists_mi,
         col = colors_mi,
         main = "Distancias entre muestras – miRNAs")
dev.off()

# 7) Contrastes: NE vs Control a 6h y a 24h -------------------

# NE vs Ctrl 6h = coeficiente principal de tratamiento
res_mi_6h <- results(dds_mirna, name = "treatment_NE_vs_Control", alpha = 0.05)

# NE vs Ctrl 24h = tratamiento + interacción
res_mi_24h <- results(
  dds_mirna,
  contrast = list(c("treatment_NE_vs_Control", "time24h.treatmentNE")),
  alpha = 0.05
)

res_mi_6h  <- res_mi_6h[order(res_mi_6h$padj), ]
res_mi_24h <- res_mi_24h[order(res_mi_24h$padj), ]

write.csv(as.data.frame(res_mi_6h),
          file.path(output_dir, "miRNA_res_NE_vs_Ctrl_6h.csv"))
write.csv(as.data.frame(res_mi_24h),
          file.path(output_dir, "miRNA_res_NE_vs_Ctrl_24h.csv"))

# 8) Definir dirección (UP/DOWN) y preparar listas para miRWalk -----

add_direction_mi <- function(df, lfc_cut = 0.5) {
  df %>%
    mutate(
      direction = case_when(
        padj < 0.05 & log2FoldChange >=  lfc_cut  ~ "UP",
        padj < 0.05 & log2FoldChange <= -lfc_cut  ~ "DOWN",
        TRUE                                      ~ "NS"
      )
    )
}

res_mi_6h_tbl <- as.data.frame(res_mi_6h) %>%
  rownames_to_column("miRNA_id") %>%
  add_direction_mi(lfc_cut = 0.5)

res_mi_24h_tbl <- as.data.frame(res_mi_24h) %>%
  rownames_to_column("miRNA_id") %>%
  add_direction_mi(lfc_cut = 0.5)

# Filtrar sólo miRNAs DE (UP o DOWN)
mi_6h_DE <- res_mi_6h_tbl %>% filter(direction != "NS")
mi_24h_DE <- res_mi_24h_tbl %>% filter(direction != "NS")

write.table(mi_6h_DE,
            file = file.path(output_dir, "miRNA_DE_NE_vs_Ctrl_6h_for_miRWalk.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(mi_24h_DE,
            file = file.path(output_dir, "miRNA_DE_NE_vs_Ctrl_24h_for_miRWalk.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 9) Volcano plots para miRNAs -------------------------------

make_volcano_mi <- function(df,
                            title,
                            outfile,
                            x_axis_limit = 6,
                            top_labels = 15) {
  
  df_sub <- df %>%
    mutate(
      padj_plot = ifelse(is.na(padj) | padj <= 0, NA, padj),
      negLog10Padj = -log10(padj_plot)
    ) %>%
    filter(!is.na(negLog10Padj))
  
  if (nrow(df_sub) == 0) {
    message("No hay miRNAs para plotear en: ", title)
    return(NULL)
  }
  
  df_sub <- df_sub %>% mutate(absLFC = abs(log2FoldChange))
  
  label_df <- bind_rows(
    df_sub %>% filter(direction == "UP")   %>% arrange(desc(log2FoldChange)) %>% head(top_labels),
    df_sub %>% filter(direction == "DOWN") %>% arrange(log2FoldChange)       %>% head(top_labels),
    df_sub %>% arrange(desc(negLog10Padj)) %>% head(top_labels)
  ) %>%
    distinct(miRNA_id, .keep_all = TRUE)
  
  p <- ggplot(df_sub,
              aes(x = log2FoldChange,
                  y = negLog10Padj,
                  color = direction)) +
    geom_point(alpha = 0.7, size = 1.7) +
    scale_color_manual(values = c(
      "DOWN" = "royalblue",
      "NS"   = "grey70",
      "UP"   = "firebrick"
    )) +
    xlim(-x_axis_limit, x_axis_limit) +
    labs(
      title = title,
      x = "log2 Fold Change (NE vs Ctrl)",
      y = expression(-log[10]("padj"))
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.title = element_blank(),
      legend.position = "right",
      text = element_text(size = 12)
    ) +
    geom_text_repel(
      data = label_df,
      aes(label = miRNA_id),
      size = 3,
      max.overlaps = Inf,
      min.segment.length = 0.1,
      box.padding = 0.3,
      point.padding = 0.2,
      seed = 123,
      fontface = "bold"
    )
  
  png(file.path(output_dir, outfile),
      width = 2200, height = 2000, res = 300)
  print(p)
  dev.off()
  
  return(p)
}

# Volcano 6h
p_mi_6h <- make_volcano_mi(
  df = res_mi_6h_tbl,
  title   = "NE vs Ctrl 6h – miRNAs",
  outfile = "Volcano_miRNA_NE_vs_Ctrl_6h.png",
  x_axis_limit = 6,
  top_labels   = 15
)

# Volcano 24h
p_mi_24h <- make_volcano_mi(
  df = res_mi_24h_tbl,
  title   = "NE vs Ctrl 24h – miRNAs",
  outfile = "Volcano_miRNA_NE_vs_Ctrl_24h.png",
  x_axis_limit = 6,
  top_labels   = 15
)

message("Análisis de miRNAs completado (DESeq2, QC, volcanos y listas para miRWalk).")


##Veamos con efecto batch
# batch = H vs SQ, from the sample ID. The original wrote it by position
# ("H","SQ","SQ" per group), which is right at 6 h but wrong at 24 h, where
# replicate 2 (H3_mi, H4_mi) is the H pair, not replicate 1 (SQ15_mi, SQ16_mi).
samples_mirna <- mirna_coldata$sample

mirna_counts <- mirna_counts[, samples_mirna]

sampleTable_mirna <- mirna_coldata[, c("sample", "treatment", "time")]
sampleTable_mirna$batch <- mirna_coldata$series

sampleTable_mirna$treatment <- relevel(sampleTable_mirna$treatment, ref = "Control")
sampleTable_mirna$time      <- relevel(sampleTable_mirna$time,      ref = "6h")
sampleTable_mirna$batch     <- relevel(sampleTable_mirna$batch,     ref = "H")

dds_mirna <- DESeqDataSetFromMatrix(
  countData = mirna_counts,
  colData   = sampleTable_mirna,
  design    = ~ batch + time + treatment + time:treatment
)

keep_mi   <- rowSums(counts(dds_mirna)) >= 10
dds_mirna <- dds_mirna[keep_mi, ]

dds_mirna <- DESeq(dds_mirna)
resultsNames(dds_mirna)

vsd_mirna <- varianceStabilizingTransformation(dds_mirna, blind = FALSE)

colData(vsd_mirna)$group <- with(colData(vsd_mirna),
                                 paste(treatment, time, sep = "_"))

pcaData_mi <- plotPCA(vsd_mirna, intgroup = "group", returnData = TRUE)
percentVar_mi <- round(100 * attr(pcaData_mi, "percentVar"))

p_pca_mi <- ggplot(pcaData_mi,
                   aes(PC1, PC2, color = group, shape = colData(vsd_mirna)$batch[name])) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = name), size = 3) +
  xlab(paste0("PC1: ", percentVar_mi[1], "%")) +
  ylab(paste0("PC2: ", percentVar_mi[2], "%")) +
  theme_bw() +
  ggtitle("PCA – miRNAs NE vs Control (6h / 24h; shape = H/SQ series)") +
  labs(shape = "batch")

ggsave(file.path(output_dir, "PCA_miRNA_6h_24h_batchCorrected.png"),
       p_pca_mi, width = 7, height = 6, dpi = 300)


####Nuevo
# ==============================
# QC miRNAs NE 6h / 24h (PCA + heatmap)
# ==============================

library(DESeq2)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

# 1) Archivos y carpetas -------------------------------------

output_dir_mi <- file.path(out_dir, "miRNA_QC_multifactorial")
if (!dir.exists(output_dir_mi)) dir.create(output_dir_mi)

# 2) Cargar matrices de cuentas ------------------------------

# Built by name from the sample sheet (see load_mirna_3v3() above).
counts_6  <- mirna_3v3[["6h"]]
counts_24 <- mirna_3v3[["24h"]]

# 3) Alinear miRNAs entre matrices y fusionar ----------------

common_ids <- intersect(rownames(counts_6), rownames(counts_24))
counts_6   <- counts_6[common_ids, ]
counts_24  <- counts_24[common_ids, ]

mirna_counts <- cbind(counts_6, counts_24)

# Orden coherente de muestras: from the sample table
samples <- mirna_coldata$sample

mirna_counts <- mirna_counts[, samples]

# 4) Metadata (colData) --------------------------------------

sampleTable_mi <- mirna_coldata[, c("sample", "treatment", "time", "group")]

# 5) DESeqDataSet y filtrado básico --------------------------

dds_mi <- DESeqDataSetFromMatrix(
  countData = mirna_counts,
  colData   = sampleTable_mi,
  design    = ~ time + treatment + time:treatment
)

# Prefiltrado un poco más estricto para miRNAs
keep_mi <- rowSums(counts(dds_mi) >= 5) >= 3
dds_mi  <- dds_mi[keep_mi, ]

dds_mi <- DESeq(dds_mi)

# 6) Transformación VST (para QC) ----------------------------

vsd_mi <- varianceStabilizingTransformation(dds_mi, blind = TRUE)

# 7) PCA -----------------------------------------------------

pcaData_mi    <- plotPCA(vsd_mi, intgroup = c("time","treatment"),
                         returnData = TRUE)
percentVar_mi <- round(100 * attr(pcaData_mi, "percentVar"))

p_pca_mi <- ggplot(pcaData_mi,
                   aes(PC1, PC2,
                       color = time,
                       shape = treatment,
                       label = name)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(size = 3) +
  xlab(paste0("PC1: ", percentVar_mi[1], "%")) +
  ylab(paste0("PC2: ", percentVar_mi[2], "%")) +
  coord_fixed() +
  theme_bw() +
  ggtitle("PCA – miRNAs NE vs Control (6h / 24h)")

ggsave(file.path(output_dir_mi, "PCA_miRNA_multifactorial.png"),
       p_pca_mi, width = 7, height = 6, dpi = 300)

# 8) Heatmap de distancias entre muestras --------------------

sampleDists_mi      <- dist(t(assay(vsd_mi)))
sampleDistMatrix_mi <- as.matrix(sampleDists_mi)
colors_mi <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

png(file.path(output_dir_mi, "Heatmap_distancias_miRNA_multifactorial.png"),
    width = 2000, height = 1800, res = 250)
pheatmap(sampleDistMatrix_mi,
         clustering_distance_rows = sampleDists_mi,
         clustering_distance_cols = sampleDists_mi,
         col = colors_mi,
         main = "Distancias entre muestras – miRNAs")
dev.off()


library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# Per-time-point DE: DESeq2 ~ pair + condition on the raw counts, padj < 0.05
# and |log2FC| >= 0.5. This writes the DE_miRNA_*_NE6/_NE24 files that R14,
# R21 and the temporal sections below read.
#
# The original (miRNAs_6_24.R:473-600) is one hand-edited block: it read the
# 6 h matrix, defined condition first for 24 h and then for 6 h, and wrote only
# the NE6 files. The NE24 files every later section reads were produced by
# re-running that block on the 24 h matrix. Here the block is one function run
# for both time points.
#
# Changed (B. Borges, 22 Dec 2026): the original added 1 to every count, ran
# ComBat_seq with batch = replicate and then fitted ~ condition on the
# corrected counts. DESeq2 does not know the counts were adjusted, so its
# standard errors ignore the batch fit, and with one Control and one NE per
# batch that inflates significance; DESeq2 needs no pseudocount. The pairing
# now goes in the design instead (~ pair + condition), on the raw counts.
de_dir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_DE_per_timepoint"))

run_mirna_de_timepoint <- function(tp) {
  t_num <- sub("h$", "", tp)
  lev   <- paste0(c("Ctrl_", "NE_"), t_num)

  # 1) Raw counts (Ctrl reps then NE reps)
  countdata_clean <- na.omit(mirna_3v3[[tp]])

  # 2) Condition and pair, from the sample table
  cd <- mirna_coldata[match(colnames(countdata_clean), mirna_coldata$sample), ]
  coldata <- data.frame(
    row.names  = cd$sample,
    condition  = factor(ifelse(cd$treatment == "Control", lev[1], lev[2]), levels = lev),
    pair       = droplevels(cd$pair)
  )

  # 3-4) DESeqDataSet, pair as a blocking factor
  dds <- DESeqDataSetFromMatrix(
    countData = countdata_clean,
    colData   = coldata,
    design    = ~ pair + condition
  )

  # 5) At least 5 reads in at least 3 samples
  keep <- rowSums(counts(dds) >= 5) >= 3
  dds <- dds[keep,]
  message("[R03] ", tp, ": ", nrow(dds), " miRNAs after the expression filter")

  # 6) DESeq2
  dds <- DESeq(dds)

  # 7) QC (sample-distance heatmap and PCA only). The original called vst(),
  # which stops below 1,000 rows - fewer than the rat miRBase set holds. The
  # other miRNA sections use varianceStabilizingTransformation(); so does this.
  vsdata <- varianceStabilizingTransformation(dds, blind = FALSE)
  sampleDists <- dist(t(assay(vsdata)))
  sampleDistMatrix <- as.matrix(sampleDists)
  rownames(sampleDistMatrix) <- vsdata$condition
  colnames(sampleDistMatrix) <- vsdata$condition
  colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

  png(file.path(de_dir, paste0("Heatmap_sample_distances_NE", t_num, ".png")),
      width = 1800, height = 1600, res = 250)
  pheatmap(sampleDistMatrix,
           clustering_distance_rows = sampleDists,
           clustering_distance_cols = sampleDists,
           col = colors,
           fontsize = 10)
  dev.off()
  ggsave(file.path(de_dir, paste0("PCA_NE", t_num, ".png")),
         plotPCA(vsdata, intgroup = "condition"), width = 6, height = 5, dpi = 300)

  # 8) Results and the combined table
  res   <- results(dds, contrast = c("condition", lev[2], lev[1]))   # NE vs Ctrl at this time point
  sigs  <- res

  norm_counts <- counts(dds, normalized = TRUE)

  resdata <- merge(
    as.data.frame(sigs),
    as.data.frame(norm_counts),
    by = "row.names",
    sort = FALSE
  )
  names(resdata)[1] <- "miRNA_id"

  resdata$status <- ifelse(
    resdata$padj < 0.05 & resdata$log2FoldChange >= 0.5, "Upregulated",
    ifelse(
      resdata$padj < 0.05 & resdata$log2FoldChange <= -0.5, "Downregulated",
      "NotSig"
    )
  )

  res_sig <- subset(resdata, status != "NotSig")

  sfx <- paste0("NE", t_num)
  write.table(resdata,
              file = file.path(de_dir, paste0("DE_miRNA_All_with_status_", sfx, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(res_sig,
              file = file.path(de_dir, paste0("DE_miRNA_Significant_only_", sfx, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(subset(res_sig, status == "Upregulated"),
              file.path(de_dir, paste0("DE_miRNA_Up_", sfx, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(subset(res_sig, status == "Downregulated"),
              file.path(de_dir, paste0("DE_miRNA_Down_", sfx, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  print(table(resdata$status))
  invisible(resdata)
}

de_per_tp <- lapply(c("6h", "24h"), run_mirna_de_timepoint)
names(de_per_tp) <- c("6h", "24h")

# --- miRNA lists for the IntaRNA query FASTAs -------------------------------
# R14 turns miRNAs_{UP,DOWN}_{6,24}hr.txt (one miRNA ID per line) into the
# query FASTAs of bash stages 12 and 16. No script in any package wrote these
# four files; they were made by hand. They are built here from one of two DE
# definitions in this stage (--mirna-list-source):
#   per_timepoint  (default) DE_miRNA_Up/Down_NE{6,24}.txt above. R14, R21 and
#                  R24 classify miRNA direction from these tables, so the
#                  IntaRNA queries and the triplet filter use the same miRNAs.
#   mirwalk_export miRNA_DE_NE_vs_Ctrl_{6h,24h}_for_miRWalk.txt (section 1,
#                  multifactorial model), the lists prepared for miRWalk.
# Which one the authors used is not recorded. The supplied miRWalk outputs
# (data/external/) show which miRNAs were submitted for UP24, DOWN24 and
# DOWN6, so both definitions are compared against them in
# miRNA_lists_vs_miRWalk_history.tsv. A miRNA with no target passing the
# miRWalk score cut-off is absent from those files, so the historical sets are
# a lower bound: a matching rule contains all of them.
list_dir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_lists_for_IntaRNA"))
list_source <- match.arg(.opt$`mirna-list-source`, c("per_timepoint", "mirwalk_export"))

split_mirna_ids <- function(x) {
  # miRge3.0 joins miRNAs that share a mature sequence with "/" and keeps the
  # species/family prefix only on the first name: "rno-miR-103-1-5p/103-2-5p/
  # 107-5p" is rno-miR-103-1-5p, rno-miR-103-2-5p and rno-miR-107-5p (the
  # library's rat/annotation.Libs/rat_merges_miRBase.csv). R14 needs single
  # miRBase IDs, so each bare suffix gets the first name's prefix back.
  # OPEN_ISSUES 6.4.
  expand_one <- function(id) {
    parts <- trimws(strsplit(id, "/", fixed = TRUE)[[1]])
    parts <- parts[nzchar(parts)]
    if (length(parts) < 2) return(parts)
    prefix <- regmatches(parts[1], regexpr("^[a-z]{3}-(miR|let)-", parts[1]))
    bare <- !grepl("^[a-z]{3}-", parts[-1])
    if (any(bare) && !length(prefix))
      stop("[R03] cannot expand merged miRNA ID: ", id, call. = FALSE)
    parts[-1][bare] <- paste0(prefix, parts[-1][bare])
    parts
  }
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  sort(unique(unlist(lapply(x, expand_one))))
}

mirna_sets <- list(
  per_timepoint = list(
    "6h"  = list(UP   = de_per_tp[["6h"]]$miRNA_id[de_per_tp[["6h"]]$status == "Upregulated"],
                 DOWN = de_per_tp[["6h"]]$miRNA_id[de_per_tp[["6h"]]$status == "Downregulated"]),
    "24h" = list(UP   = de_per_tp[["24h"]]$miRNA_id[de_per_tp[["24h"]]$status == "Upregulated"],
                 DOWN = de_per_tp[["24h"]]$miRNA_id[de_per_tp[["24h"]]$status == "Downregulated"])),
  mirwalk_export = list(
    "6h"  = list(UP   = mi_6h_DE$miRNA_id[mi_6h_DE$direction == "UP"],
                 DOWN = mi_6h_DE$miRNA_id[mi_6h_DE$direction == "DOWN"]),
    "24h" = list(UP   = mi_24h_DE$miRNA_id[mi_24h_DE$direction == "UP"],
                 DOWN = mi_24h_DE$miRNA_id[mi_24h_DE$direction == "DOWN"])))
mirna_sets <- rapply(mirna_sets, split_mirna_ids, how = "replace")

for (.tp in c("6h", "24h")) {
  for (.dir in c("UP", "DOWN")) {
    ids <- mirna_sets[[list_source]][[.tp]][[.dir]]
    f <- file.path(list_dir, sprintf("miRNAs_%s_%shr.txt", .dir, sub("h$", "", .tp)))
    writeLines(ids, f)
    message("[R03] ", basename(f), ": ", length(ids), " miRNAs (", list_source, ")")
  }
}

# Comparison with the miRNAs present in the supplied miRWalk outputs.
history_rows <- list()
for (.tp in c("6h", "24h")) {
  for (.dir in c("UP", "DOWN")) {
    tag <- paste0(.dir, sub("h$", "", .tp))
    hist_files <- vapply(sprintf("miRWalk_miRNA_Targets_%s_%s.csv", c("3UTR", "5UTR", "CDS"), tag),
                         function(f) find_input(f, in_dir = base_dir, optional = TRUE),
                         character(1))
    hist_files <- hist_files[!is.na(hist_files)]
    hist_ids <- if (length(hist_files)) {
      sort(unique(unlist(lapply(hist_files, function(f)
        readr::read_csv(f, show_col_types = FALSE, col_select = 1)[[1]]))))
    } else character()
    for (.src in names(mirna_sets)) {
      gen <- mirna_sets[[.src]][[.tp]][[.dir]]
      history_rows[[length(history_rows) + 1]] <- tibble(
        list = sprintf("miRNAs_%s_%shr.txt", .dir, sub("h$", "", .tp)),
        rule = .src,
        written = .src == list_source,
        n_generated = length(gen),
        n_miRWalk_history = length(hist_ids),
        n_history_in_generated = sum(hist_ids %in% gen),
        history_missing_from_generated = paste(setdiff(hist_ids, gen), collapse = ","),
        miRWalk_files_found = length(hist_files))
    }
  }
}
write.table(bind_rows(history_rows),
            file.path(list_dir, "miRNA_lists_vs_miRWalk_history.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

#####tiempo análisis
# miRNA_temporal_summary.R
# Integra resultados DE de 6h y 24h (ya calculados)
# y genera:
#   - Tabla resumen por miRNA
#   - Clase temporal (Early / Late / Sustained / Non_DE)
#   - Patrón detallado (Sustained_UP, Switch_UP_to_DOWN, etc.)
#   - Barplot de conteos por patrón
# =========================================================

library(dplyr)
library(tibble)
library(ggplot2)
library(readr)

# ------------ 0. INPUTS: CAMBIA AQUÍ LAS RUTAS  ------------

de_6_file  <- file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt")   # archivo 6h
de_24_file <- file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt")  # archivo 24h

outdir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_temporal_summary"))
if (!dir.exists(outdir)) dir.create(outdir)

# Si tus txt son tabulados:
read_fun <- function(x) read.delim(x, header = TRUE, check.names = FALSE)
# Si son CSV, cambia por:
# read_fun <- function(x) read.csv(x, header = TRUE, check.names = FALSE)

# ------------ 1. Leer resultados de 6h y 24h  ------------

de6  <- read_fun(de_6_file)
de24 <- read_fun(de_24_file)

# Asegurar nombre de ID
if (!"miRNA_id" %in% colnames(de6)) {
  de6 <- de6 %>% rename(miRNA_id = 1)
}
if (!"miRNA_id" %in% colnames(de24)) {
  de24 <- de24 %>% rename(miRNA_id = 1)
}

# Chequeo básico
message("Columnas detectadas en 6h:");  print(colnames(de6))
message("Columnas detectadas en 24h:"); print(colnames(de24))

# ------------ 2. Normalizar la columna 'status' a UP/DOWN/NS ------------

# Esta función convierte el texto de `status`
# en una dirección uniforme: "UP", "DOWN" o "NS"
status_to_dir <- function(x) {
  x <- as.character(x)
  case_when(
    is.na(x)                          ~ "NS",
    grepl("not",  x, ignore.case=TRUE) ~ "NS",
    grepl("ns",   x, ignore.case=TRUE) ~ "NS",
    grepl("up",   x, ignore.case=TRUE) ~ "UP",
    grepl("down", x, ignore.case=TRUE) ~ "DOWN",
    TRUE                               ~ "NS"
  )
}

de6 <- de6 %>%
  mutate(direction = status_to_dir(status))

de24 <- de24 %>%
  mutate(direction = status_to_dir(status))

# Reducimos a columnas clave
de6_red <- de6 %>%
  dplyr::select(miRNA_id, log2FoldChange, padj, direction) %>%
  rename(log2FC_6h = log2FoldChange,
         padj_6h   = padj,
         dir_6h    = direction)

de24_red <- de24 %>%
  dplyr::select(miRNA_id, log2FoldChange, padj, direction) %>%
  rename(log2FC_24h = log2FoldChange,
         padj_24h   = padj,
         dir_24h    = direction)

# ------------ 3. Unir 6h y 24h, crear clases temporales ------------

summary_df <- full_join(de6_red, de24_red, by = "miRNA_id") %>%
  # Asegurar que las direcciones vacías queden como NS
  mutate(
    dir_6h  = ifelse(is.na(dir_6h),  "NS", dir_6h),
    dir_24h = ifelse(is.na(dir_24h), "NS", dir_24h)
  ) %>%
  # Clase temporal gruesa
  mutate(
    temporal_class = case_when(
      dir_6h != "NS" & dir_24h == "NS" ~ "Early_6h_only",
      dir_6h == "NS" & dir_24h != "NS" ~ "Late_24h_only",
      dir_6h != "NS" & dir_24h != "NS" ~ "Sustained_both",
      TRUE                             ~ "Non_DE"
    ),
    # Patrón más detallado usando dirección
    temporal_pattern = case_when(
      dir_6h == "UP"   & dir_24h == "UP"   ~ "Sustained_UP",
      dir_6h == "DOWN" & dir_24h == "DOWN" ~ "Sustained_DOWN",
      dir_6h == "UP"   & dir_24h == "DOWN" ~ "Switch_UP_to_DOWN",
      dir_6h == "DOWN" & dir_24h == "UP"   ~ "Switch_DOWN_to_UP",
      dir_6h != "NS"   & dir_24h == "NS"   ~ paste0("Early_", dir_6h),
      dir_6h == "NS"   & dir_24h != "NS"   ~ paste0("Late_", dir_24h),
      TRUE                                 ~ "Non_DE"
    )
  )

# ------------ 4. Guardar tabla resumen ------------

write.csv(summary_df,
          file.path(outdir, "miRNA_temporal_summary_table.csv"),
          row.names = FALSE)

message("Guardado: miRNA_temporal_summary_table.csv")

# ------------ 5. Gráfico de conteos por patrón temporal ------------

plot_df <- summary_df %>%
  filter(temporal_pattern != "Non_DE") %>%
  group_by(temporal_pattern) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n))

if (nrow(plot_df) > 0) {
  p <- ggplot(plot_df,
              aes(x = reorder(temporal_pattern, -n), y = n)) +
    geom_bar(stat = "identity") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Resumen temporal de miRNAs",
         x = "Patrón temporal",
         y = "Número de miRNAs")
  
  ggsave(file.path(outdir, "miRNA_temporal_patterns_barplot.png"),
         p, width = 7, height = 5, dpi = 300)
  
  message("Guardado: miRNA_temporal_patterns_barplot.png")
} else {
  message("No hay miRNAs DE para graficar patrones temporales.")
}

# =========================================================
# miRNA_volcano_upset.R
# - Lee resultados DE de miRNA a 6h y 24h (ya calculados)
# - Hace volcanos con eje X simétrico y homogéneo
# - Genera UpSet de UP/DOWN por tiempo (UP_6h, DOWN_6h, UP_24h, DOWN_24h)
# =========================================================

library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(UpSetR)

# ---------- 0. INPUTS: ajusta rutas y tipo de lectura ----------

de_6_file  <- file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt")
de_24_file <- file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt")

outdir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_volcano_upset"))
if (!dir.exists(outdir)) dir.create(outdir)

# Si tus archivos son tabulados:
read_fun <- function(x) read.delim(x, header = TRUE, check.names = FALSE)
# Si fueran CSV:
# read_fun <- function(x) read.csv(x, header = TRUE, check.names = FALSE)

alpha_cut <- 0.05
lfc_cut   <- 0.5   # |log2FC| para considerar UP/DOWN

# ---------- 1. Leer resultados de 6h y 24h ----------

de6  <- read_fun(de_6_file)
de24 <- read_fun(de_24_file)

if (!"miRNA_id" %in% colnames(de6))  de6  <- de6  %>% rename(miRNA_id = 1)
if (!"miRNA_id" %in% colnames(de24)) de24 <- de24 %>% rename(miRNA_id = 1)

# Normalizar status -> UP / DOWN / NS
status_to_dir <- function(x, padj, lfc,
                          alpha = alpha_cut, lfc_cut = lfc_cut) {
  x <- as.character(x)
  # Si ya tienes status bien armado, esto lo respeta
  dir_status <- case_when(
    grepl("up",   x, ignore.case = TRUE) ~ "UP",
    grepl("down", x, ignore.case = TRUE) ~ "DOWN",
    grepl("not",  x, ignore.case = TRUE) ~ "NS",
    grepl("ns",   x, ignore.case = TRUE) ~ "NS",
    TRUE                                  ~ NA_character_
  )
  # Si status es NA o raro, usa padj + log2FC
  dir_final <- ifelse(
    is.na(dir_status),
    ifelse(!is.na(padj) & padj < alpha & lfc >=  lfc_cut, "UP",
           ifelse(!is.na(padj) & padj < alpha & lfc <= -lfc_cut, "DOWN", "NS")),
    dir_status
  )
  dir_final
}

de6 <- de6 %>%
  mutate(
    direction = status_to_dir(status, padj, log2FoldChange,
                              alpha = alpha_cut, lfc_cut = lfc_cut)
  )

de24 <- de24 %>%
  mutate(
    direction = status_to_dir(status, padj, log2FoldChange,
                              alpha = alpha_cut, lfc_cut = lfc_cut)
  )

# ---------- 2. Función de volcano CON eje simétrico ----------

make_volcano <- function(df, title, outfile,
                         xlim_global = NULL,
                         top_labels = 15) {
  
  df_sub <- df %>%
    mutate(
      padj_plot    = ifelse(is.na(padj) | padj <= 0, NA, padj),
      negLog10Padj = -log10(padj_plot)
    ) %>%
    filter(!is.na(negLog10Padj))
  
  if (nrow(df_sub) == 0) {
    message("No hay miRNAs para plotear en: ", title)
    return(NULL)
  }
  
  # Calcular límite simétrico si no se pasa explícito
  if (is.null(xlim_global)) {
    max_lfc <- max(abs(df_sub$log2FoldChange), na.rm = TRUE)
    xlim_global <- ceiling(max_lfc)  # redondea hacia arriba
  }
  
  label_df <- bind_rows(
    df_sub %>% filter(direction == "UP")   %>%
      arrange(desc(log2FoldChange)) %>% head(top_labels),
    df_sub %>% filter(direction == "DOWN") %>%
      arrange(log2FoldChange) %>% head(top_labels),
    df_sub %>% arrange(desc(negLog10Padj)) %>% head(top_labels)
  ) %>% distinct(miRNA_id, .keep_all = TRUE)
  
  p <- ggplot(df_sub,
              aes(x = log2FoldChange,
                  y = negLog10Padj,
                  color = direction)) +
    geom_point(alpha = 0.7, size = 1.7) +
    scale_color_manual(values = c(
      "DOWN" = "royalblue",
      "NS"   = "grey70",
      "UP"   = "firebrick"
    )) +
    xlim(-xlim_global, xlim_global) +
    labs(
      title = title,
      x     = "log2 Fold Change (NE vs Ctrl)",
      y     = expression(-log[10]("padj"))
    ) +
    theme_bw() +
    theme(
      plot.title   = element_text(hjust = 0.5, face = "bold"),
      legend.title = element_blank(),
      text         = element_text(size = 12)
    ) +
    geom_text_repel(
      data            = label_df,
      aes(label = miRNA_id),
      size            = 3,
      max.overlaps    = Inf,
      min.segment.length = 0.1,
      box.padding     = 0.3,
      point.padding   = 0.2,
      seed            = 123,
      fontface        = "bold"
    )
  
  png(file.path(outdir, outfile),
      width = 2200, height = 2000, res = 300)
  print(p)
  dev.off()
  
  invisible(p)
}

# ---------- 3. Volcanos 6 h y 24 h con MISMO xlim ----------

# Límite global usando ambos tiempos
max_lfc_global <- max(
  abs(c(de6$log2FoldChange, de24$log2FoldChange)),
  na.rm = TRUE
)
max_lfc_global <- ceiling(max_lfc_global) # ej: 3.2 -> 4

make_volcano(de6,
             title       = "miRNAs 6 h – NE vs Ctrl",
             outfile     = "Volcano_miRNA_6h.png",
             xlim_global = max_lfc_global)

make_volcano(de24,
             title       = "miRNAs 24 h – NE vs Ctrl",
             outfile     = "Volcano_miRNA_24h.png",
             xlim_global = max_lfc_global)

###nuevo volcano y upsetplot con otros cutoffs
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(UpSetR)

# ---------- 0. INPUTS: ajusta rutas y tipo de lectura ----------

de_6_file  <- file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt")
de_24_file <- file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt")

outdir <- ensure_out_dir(file.path(.suz_out_root, "miRNA_volcano_upset"))
if (!dir.exists(outdir)) dir.create(outdir)

# Si tus archivos son tabulados:
read_fun <- function(x) read.delim(x, header = TRUE, check.names = FALSE)
# Si fueran CSV:
# read_fun <- function(x) read.csv(x, header = TRUE, check.names = FALSE)

alpha_cut <- 0.05
lfc_cut   <- 0.5   # |log2FC| para considerar UP/DOWN

# ---------- 1. Leer resultados de 6h y 24h ----------

de6  <- read_fun(de_6_file)
de24 <- read_fun(de_24_file)

if (!"miRNA_id" %in% colnames(de6))  de6  <- de6  %>% rename(miRNA_id = 1)
if (!"miRNA_id" %in% colnames(de24)) de24 <- de24 %>% rename(miRNA_id = 1)

# Normalizar status -> UP / DOWN / NS
status_to_dir <- function(x, padj, lfc,
                          alpha = alpha_cut, lfc_cut = lfc_cut) {
  x <- as.character(x)
  # Si ya tienes status bien armado, esto lo respeta
  dir_status <- dplyr::case_when(
    grepl("up",   x, ignore.case = TRUE) ~ "UP",
    grepl("down", x, ignore.case = TRUE) ~ "DOWN",
    grepl("not",  x, ignore.case = TRUE) ~ "NS",
    grepl("ns",   x, ignore.case = TRUE) ~ "NS",
    TRUE                                  ~ NA_character_
  )
  # Si status es NA o raro, usa padj + log2FC
  dir_final <- ifelse(
    is.na(dir_status),
    ifelse(!is.na(padj) & padj < alpha & lfc >=  lfc_cut, "UP",
           ifelse(!is.na(padj) & padj < alpha & lfc <= -lfc_cut, "DOWN", "NS")),
    dir_status
  )
  dir_final
}

de6 <- de6 %>%
  mutate(
    direction = status_to_dir(status, padj, log2FoldChange,
                              alpha = alpha_cut, lfc_cut = lfc_cut)
  )

de24 <- de24 %>%
  mutate(
    direction = status_to_dir(status, padj, log2FoldChange,
                              alpha = alpha_cut, lfc_cut = lfc_cut)
  )

# ---------- 2. Función de volcano CON eje simétrico
#     y POCAS etiquetas seleccionadas ----------

make_volcano <- function(df, title, outfile,
                         xlim_global = NULL,
                         top_up = 8,
                         top_down = 8,
                         top_most_sig = 5,
                         min_neglog10 = 2) {
  
  df_sub <- df %>%
    mutate(
      padj_plot    = ifelse(is.na(padj) | padj <= 0, NA, padj),
      negLog10Padj = -log10(padj_plot)
    ) %>%
    filter(!is.na(negLog10Padj))
  
  if (nrow(df_sub) == 0) {
    message("No hay miRNAs para plotear en: ", title)
    return(NULL)
  }
  
  # Límite simétrico global
  if (is.null(xlim_global)) {
    max_lfc <- max(abs(df_sub$log2FoldChange), na.rm = TRUE)
    xlim_global <- ceiling(max_lfc)  # redondea hacia arriba
  }
  
  # --- selección de etiquetas ---
  # Sólo miRNAs DE (UP/DOWN) y por encima de cierto -log10(padj)
  de_only <- df_sub %>%
    filter(direction != "NS",
           negLog10Padj >= min_neglog10)
  
  # Top por log2FC (UP y DOWN)
  label_up <- de_only %>%
    filter(direction == "UP") %>%
    arrange(desc(log2FoldChange)) %>%
    head(top_up)
  
  label_down <- de_only %>%
    filter(direction == "DOWN") %>%
    arrange(log2FoldChange) %>%
    head(top_down)
  
  # Top por significancia global
  label_sig <- de_only %>%
    arrange(desc(negLog10Padj)) %>%
    head(top_most_sig)
  
  label_df <- bind_rows(label_up, label_down, label_sig) %>%
    distinct(miRNA_id, .keep_all = TRUE)
  
  # --- plot ---
  p <- ggplot(df_sub,
              aes(x = log2FoldChange,
                  y = negLog10Padj,
                  color = direction)) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_color_manual(values = c(
      "DOWN" = "royalblue",
      "NS"   = "grey80",
      "UP"   = "firebrick"
    )) +
    xlim(-xlim_global, xlim_global) +
    labs(
      title = title,
      x     = "log2 Fold Change (NE vs Ctrl)",
      y     = expression(-log[10]("padj"))
    ) +
    theme_bw() +
    theme(
      plot.title   = element_text(hjust = 0.5, face = "bold"),
      legend.title = element_blank(),
      text         = element_text(size = 12)
    ) +
    geom_text_repel(
      data            = label_df,
      aes(label = miRNA_id),
      size            = 3,
      max.overlaps    = 50,       # límite para que no explote
      min.segment.length = 0.1,
      box.padding     = 0.3,
      point.padding   = 0.2,
      seed            = 123,
      fontface        = "bold"
    )
  
  png(file.path(outdir, outfile),
      width = 2200, height = 2000, res = 300)
  print(p)
  dev.off()
  
  invisible(p)
}

# ---------- 3. Volcanos 6 h y 24 h con MISMO xlim ----------

# Límite global usando ambos tiempos
max_lfc_global <- max(
  abs(c(de6$log2FoldChange, de24$log2FoldChange)),
  na.rm = TRUE
)
max_lfc_global <- ceiling(max_lfc_global) # ej: 3.2 -> 4

make_volcano(de6,
             title       = "miRNAs 6 h – NE vs Ctrl",
             outfile     = "Volcano_miRNA_6h.png",
             xlim_global = max_lfc_global)

make_volcano(de24,
             title       = "miRNAs 24 h – NE vs Ctrl",
             outfile     = "Volcano_miRNA_24h.png",
             xlim_global = max_lfc_global)

library(UpSetR)
library(dplyr)
library(readr)

# Cargar tus archivos procesados (los que tú generaste)
res6  <- read.table(file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt"),  header = TRUE, sep = "\t")
res24 <- read.table(file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt"), header = TRUE, sep = "\t")

# Filtrar solo los Up y Down reales (padj < 0.05 & |log2FC| >= 0.5)
up_6h    <- res6  %>% filter(status == "Upregulated")   %>% pull(miRNA_id)
down_6h  <- res6  %>% filter(status == "Downregulated") %>% pull(miRNA_id)

up_24h   <- res24 %>% filter(status == "Upregulated")   %>% pull(miRNA_id)
down_24h <- res24 %>% filter(status == "Downregulated") %>% pull(miRNA_id)

# Listas para UpSet
updown_list <- list(
  UP_6h    = up_6h,
  DOWN_6h  = down_6h,
  UP_24h   = up_24h,
  DOWN_24h = down_24h
)

updown_data <- fromList(updown_list)

upset(
  updown_data,
  nsets = 4,
  nintersects = 10,
  order.by = "freq",
  mainbar.y.label = "Number of miRNAs (UP/DOWN)",
  sets.x.label    = "miRNAs per group (UP/DOWN)"
)

library(DESeq2)
library(dplyr)
library(tibble)
library(Mfuzz)
library(Biobase)

# -------- 0. INPUTS --------

outdir_lrt   <- ensure_out_dir(file.path(.suz_out_root, "miRNA_LRT_temporal"))
outdir_mfuzz <- ensure_out_dir(file.path(.suz_out_root, "miRNA_Mfuzz_temporal"))

if (!dir.exists(outdir_lrt))   dir.create(outdir_lrt)
if (!dir.exists(outdir_mfuzz)) dir.create(outdir_mfuzz)

# Parámetros de filtrado (miRNAs)
min_counts  <- 5    # >=5 lecturas
min_samples <- 3    # en al menos 3 muestras

# -------- 1. Cargar matrices de counts (6h y 24h) --------

# Built by name from the sample sheet (see load_mirna_3v3() above).
counts_6  <- mirna_3v3[["6h"]]
counts_24 <- mirna_3v3[["24h"]]

# Mantener sólo miRNAs presentes en ambos tiempos
common_ids <- intersect(rownames(counts_6), rownames(counts_24))
counts_6   <- counts_6[common_ids, ]
counts_24  <- counts_24[common_ids, ]

# Columns are already Ctrl6_rep1 ... NE24_rep4, Ctrl before NE (load_mirna_3v3()).

# Combinar en una sola matriz (12 muestras)
counts_all <- cbind(counts_6, counts_24)
samples_all <- colnames(counts_all)

# -------- 2. colData multifactorial (time + treatment + pair) --------

sampleTable_all <- mirna_coldata[match(samples_all, mirna_coldata$sample),
                                 c("sample", "treatment", "time", "pair")]

# -------- 3-4. DESeqDataSet on the raw counts, pairs nested in time --------
# Changed (B. Borges, 22 Dec 2026): the original ran ComBat_seq with batch =
# replicate index across both time points and then fitted the interaction
# model on the corrected counts. The pairing now goes in the design, nested in
# time because whether a 6 h and a 24 h pair share an isolation is not recorded
# (DESeq2 vignette, "individuals nested within groups"):
#   full    ~ time + time:pair + time:treatment
#   reduced ~ time + time:pair + treatment
# The LRT still asks whether the NE effect differs between 6 h and 24 h.
dds_all <- DESeqDataSetFromMatrix(
  countData = as.matrix(counts_all),
  colData   = sampleTable_all,
  design    = ~ time + time:pair + time:treatment
)

# Filtro suave para miRNAs
keep_all <- rowSums(counts(dds_all) >= min_counts) >= min_samples
dds_all  <- dds_all[keep_all, ]

# -------- 5. LRT: ¿cambia el efecto de NE entre 6h y 24h? --------

dds_all <- DESeq(dds_all,
                 test    = "LRT",
                 reduced = ~ time + time:pair + treatment)  # quitamos la interacción

res_LRT <- results(dds_all)
res_LRT_tbl <- as.data.frame(res_LRT) %>%
  rownames_to_column("miRNA_id") %>%
  arrange(padj)

write.csv(res_LRT_tbl,
          file.path(outdir_lrt,
                    "miRNA_LRT_time_treatment_interaction_full.csv"),
          row.names = FALSE)

alpha_lrt <- 0.05
sig_LRT <- res_LRT_tbl %>%
  filter(!is.na(padj) & padj < alpha_lrt)

write.csv(sig_LRT,
          file.path(outdir_lrt,
                    paste0("miRNA_LRT_signif_padj_", alpha_lrt, ".csv")),
          row.names = FALSE)

message("LRT completado. Resultados en carpeta: ", outdir_lrt)

# -------- 6. VST y matriz de promedios por grupo (para Mfuzz) --------

vsd_all <- varianceStabilizingTransformation(dds_all, blind = TRUE)
vst_mat <- assay(vsd_all)

group_all2 <- with(colData(vsd_all),
                   paste(treatment, time, sep = "_"))
groups <- unique(group_all2)

vst_group_means <- sapply(groups, function(g) {
  rowMeans(vst_mat[, group_all2 == g, drop = FALSE])
})
colnames(vst_group_means) <- groups   # Control_6h, NE_6h, Control_24h, NE_24h

write.table(vst_group_means,
            file = file.path(outdir_mfuzz,
                             "miRNA_VST_group_means_for_Mfuzz.txt"),
            sep = "\t", quote = FALSE)

# -------- 7. Mfuzz: clustering de patrones temporales --------

eset <- ExpressionSet(assayData = vst_group_means)
eset <- standardise(eset)

m_val <- mestimate(eset)
c_clusters <- 4   # ajusta si quieres

set.seed(123)
cl <- mfuzz(eset, c = c_clusters, m = m_val)

png(file.path(outdir_mfuzz, "miRNA_Mfuzz_clusters.png"),
    width = 2000, height = 2000, res = 250)
# mfuzz.plot() takes no xlab/ylab (the original passed them, which stops the
# stage), and new.window = FALSE keeps it on the open png() device instead of
# opening an X11 window, which fails without a display.
mfuzz.plot(eset, cl = cl,
           mfrow       = c(2, 2),
           time.labels = colnames(vst_group_means),
           new.window  = FALSE)
dev.off()

membership_tbl <- as.data.frame(cl$membership) %>%
  rownames_to_column("miRNA_id")

cluster_tbl <- data.frame(
  miRNA_id = names(cl$cluster),
  cluster  = cl$cluster
)

write.csv(membership_tbl,
          file.path(outdir_mfuzz, "miRNA_Mfuzz_membership.csv"),
          row.names = FALSE)

write.csv(cluster_tbl,
          file.path(outdir_mfuzz, "miRNA_Mfuzz_clusters.csv"),
          row.names = FALSE)

message("Mfuzz completado. Resultados en carpeta: ", outdir_mfuzz)
message("Script LRT + Mfuzz para miRNAs finalizado.")

summary(res_LRT)
table(res_LRT$pvalue < 0.05, useNA = "ifany")
sum(res_LRT$padj < 0.1, na.rm = TRUE)

###intento de genración de clusters

# =========================================================
# miRNA_Mfuzz_DEonly.R
# - Usa solo miRNAs DE (UP/DOWN en 6h o 24h)
# - Lee:
#     * DE_miRNA_All_with_status_NE6.txt
#     * DE_miRNA_All_with_status_NE24.txt
#     * miRNA_VST_group_means_for_Mfuzz.txt
# - Corre Mfuzz sólo sobre esos miRNAs
# - Genera:
#     * miRNA_Mfuzz_clusters.csv (miRNA_id, cluster)
#     * miRNA_Mfuzz_membership.csv
# =========================================================

library(dplyr)
library(tibble)
library(Mfuzz)
library(Biobase)

# -------- 0. INPUTS --------

# Archivos DE por tiempo (los que tú generaste con status)
de_6_file  <- file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt")
de_24_file <- file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt")

# Carpeta donde ya guardaste la matriz VST por grupo
outdir_mfuzz <- ensure_out_dir(file.path(.suz_out_root, "miRNA_Mfuzz_temporal"))

vst_file <- file.path(outdir_mfuzz,
                      "miRNA_VST_group_means_for_Mfuzz.txt")

if (!dir.exists(outdir_mfuzz)) dir.create(outdir_mfuzz)

# -------- 1. Leer DE 6h y 24h, definir miRNAs DE --------

# tus archivos son tabulados:
read_fun <- function(x) read.delim(x, header = TRUE, check.names = FALSE)

de6  <- read_fun(de_6_file)
de24 <- read_fun(de_24_file)

if (!"miRNA_id" %in% colnames(de6))  de6  <- de6  %>% rename(miRNA_id = 1)
if (!"miRNA_id" %in% colnames(de24)) de24 <- de24 %>% rename(miRNA_id = 1)

# miRNAs DE (status != NotSig)
de6_ids  <- de6  %>% filter(status != "NotSig") %>% pull(miRNA_id)
de24_ids <- de24 %>% filter(status != "NotSig") %>% pull(miRNA_id)

miRNA_DE_union <- union(de6_ids, de24_ids)

cat("miRNAs DE en 6h:",  length(de6_ids),  "\n")
cat("miRNAs DE en 24h:", length(de24_ids), "\n")
cat("Unión de miRNAs DE (6h U 24h):", length(miRNA_DE_union), "\n")

# -------- 2. Leer matriz VST por grupo --------

if (!file.exists(vst_file)) {
  stop("No se encontró el archivo VST: ", vst_file,
       "\nPrimero corre el script que genera miRNA_VST_group_means_for_Mfuzz.txt")
}

vst_group_means <- as.matrix(
  read.delim(vst_file, header = TRUE,
             row.names = 1, check.names = FALSE)
)

cat("Dimensión VST total: ",
    nrow(vst_group_means), "miRNAs x", ncol(vst_group_means), "condiciones\n")

# -------- 3. Filtrar VST sólo a miRNAs DE --------

common_ids <- intersect(rownames(vst_group_means), miRNA_DE_union)

cat("miRNAs DE con VST disponible (intersección):",
    length(common_ids), "\n")

if (length(common_ids) < 5) {
  stop("Muy pocos miRNAs DE tras la intersección con la matriz VST. ",
       "Revisa que los IDs coincidan entre DE y VST.")
}

vst_de <- vst_group_means[common_ids, , drop = FALSE]

# -------- 4. Mfuzz sobre miRNAs DE --------

# ExpressionSet y estandarización
eset_de <- ExpressionSet(assayData = vst_de)
eset_de <- standardise(eset_de)

# Estimar parámetro de fuzziness
m_val <- mestimate(eset_de)

# Número de clusters (ajusta a gusto: 3–6 suele ser razonable)
c_clusters <- 6

set.seed(123)
cl_de <- mfuzz(eset_de, c = c_clusters, m = m_val)

# Plot de los clusters
png(file.path(outdir_mfuzz, "miRNA_Mfuzz_clusters_DEonly.png"),
    width = 2000, height = 2000, res = 250)
mfuzz.plot(eset_de, cl = cl_de,
           mfrow       = c(2, 2),
           time.labels = colnames(vst_de),
           new.window  = FALSE)
dev.off()

# -------- 5. Guardar membresía y cluster (formato compatible con mega tabla) --------

membership_tbl <- as.data.frame(cl_de$membership) %>%
  rownames_to_column("miRNA_id")

cluster_tbl <- data.frame(
  miRNA_id = names(cl_de$cluster),
  cluster  = cl_de$cluster
)

write.csv(membership_tbl,
          file.path(outdir_mfuzz, "miRNA_Mfuzz_membership.csv"),
          row.names = FALSE)

write.csv(cluster_tbl,
          file.path(outdir_mfuzz, "miRNA_Mfuzz_clusters.csv"),
          row.names = FALSE)

cat("Mfuzz DE-only completado. Archivos generados en:", outdir_mfuzz, "\n")

##Ahora si continuar con esto
# =============================================================
# miRNA_temporal_summary_FINAL.R
# Integra:
#   - DESeq2 6h
#   - DESeq2 24h
#   - dirección UP/DOWN/NS
#   - categoría temporal (Early/Late/Sustained/Switch)
#   - Mfuzz cluster (solo miRNAs DE)
# Genera la mega tabla final
# =============================================================

library(dplyr)
library(tibble)
library(readr)

# -------- 0. INPUTS --------

de6_file  <- file.path(de_dir, "DE_miRNA_All_with_status_NE6.txt")
de24_file <- file.path(de_dir, "DE_miRNA_All_with_status_NE24.txt")
mfuzz_file <- file.path(.suz_out_root, "miRNA_Mfuzz_temporal", "miRNA_Mfuzz_clusters.csv")

out_file <- file.path(.suz_out_root, "miRNA_temporal_MEGA_TABLE.csv")

# -------- 1. Leer datos DE 6h y 24h --------

read_fun <- function(x) read.delim(x, header = TRUE, check.names = FALSE)

de6  <- read_fun(de6_file)
de24 <- read_fun(de24_file)

if (!"miRNA_id" %in% colnames(de6))
  de6 <- de6 %>% rename(miRNA_id = 1)

if (!"miRNA_id" %in% colnames(de24))
  de24 <- de24 %>% rename(miRNA_id = 1)

# -------- 2. Mantener columnas relevantes --------

de6_clean <- de6 %>%
  dplyr::select(miRNA_id, log2FoldChange, padj, status) %>%
  rename(
    log2FC_6h = log2FoldChange,
    padj_6h   = padj,
    status_6h = status
  )

de24_clean <- de24 %>%
  dplyr::select(miRNA_id, log2FoldChange, padj, status) %>%
  rename(
    log2FC_24h = log2FoldChange,
    padj_24h   = padj,
    status_24h = status
  )

# -------- 3. Merge 6h + 24h --------

mega <- full_join(de6_clean, de24_clean, by = "miRNA_id")

# -------- 4. Categorías temporales --------

mega <- mega %>%
  mutate(
    temporal_category = case_when(
      status_6h != "NotSig" & status_24h == "NotSig" ~ "Early",
      status_6h == "NotSig" & status_24h != "NotSig" ~ "Late",
      status_6h != "NotSig" & status_24h != "NotSig" &
        sign(log2FC_6h) == sign(log2FC_24h) ~ "Sustained",
      status_6h != "NotSig" & status_24h != "NotSig" &
        sign(log2FC_6h) != sign(log2FC_24h) ~ "Switch",
      TRUE ~ "Not_DE"
    )
  )

# -------- 5. Agregar cluster Mfuzz --------

# The original read this CSV twice, first with read.delim() (tab-separated),
# which gives one unusable column and stops the left_join(); only the read.csv()
# read is kept.
mfuzz <- read.csv(mfuzz_file, header = TRUE, check.names = FALSE)

mega <- mega %>%
  left_join(mfuzz, by = "miRNA_id")


# -------- 6. Guardar tabla final --------

write.csv(mega, out_file, row.names = FALSE)

cat("MEGA TABLA generada en:", out_file, "\n")
