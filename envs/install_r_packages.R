#!/usr/bin/env Rscript
# Install the R packages the analysis stages under scripts/R/ need, into the
# R that runs this script. Used by the Dockerfile (rocker/r-ver base); also
# works on any host R of the same version.
#
# The list is the same as envs/environment_r.yml, the conda route for hosts
# without Docker. Keep the two in step.
#
# Run in four steps, one Docker layer each, so a failure in a later step does
# not redo the earlier ones:
#   biocmanager  BiocManager, then pin the Bioconductor release (BIOC_VERSION)
#   cran         the CRAN packages, from options("repos"); in the image that is
#                a dated Posit Public Package Manager snapshot (binaries)
#   bioc         the Bioconductor packages, from the pinned release
#   check        stop if any package does not load; write the lock file
#                (every installed non-base package and its version)
# With no step given, all four run in order.
#
# Usage:  Rscript envs/install_r_packages.R [biocmanager|cran|bioc|check]
# Env:    BIOC_VERSION (default 3.24), R_LOCK_FILE, NCPUS

cran <- c(
  "optparse", "R.utils", "readr", "readxl", "data.table",
  "tidyverse", "dplyr", "tidyr", "stringr", "tibble", "purrr", "forcats",
  "magrittr", "rlang",
  "ggplot2", "ggrepel", "scales", "RColorBrewer", "viridisLite", "pheatmap",
  "cowplot", "gridExtra", "patchwork", "ggnewscale", "UpSetR", "ggvenn",
  "circlize", "Cairo", "MASS", "Hmisc", "reshape2"
)

bioc <- c(
  "DESeq2", "apeglm", "tximport", "biomaRt", "rtracklayer", "GenomicRanges",
  "Biostrings", "Biobase", "AnnotationDbi", "org.Rn.eg.db",
  "clusterProfiler", "enrichplot", "DOSE", "ComplexHeatmap",
  "EnhancedVolcano", "Mfuzz", "genefilter", "vsn",
  "sva"   # ComBat_seq, called by R03 (miRNA)
)

ncpus <- as.integer(Sys.getenv("NCPUS", unset = parallel::detectCores()))
options(Ncpus = max(1L, ncpus))
bioc_version <- Sys.getenv("BIOC_VERSION", unset = "3.24")

# install.packages() only warns on failure; make a failure stop the build.
require_loadable <- function(pkgs, step) {
  ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  if (!all(ok)) {
    stop("[R] ", step, ": these packages did not install or do not load: ",
         paste(pkgs[!ok], collapse = ", "), call. = FALSE)
  }
  message("[R] ", step, ": all ", length(pkgs), " packages load")
}

step_biocmanager <- function() {
  message("[R] CRAN repository: ", getOption("repos")[["CRAN"]])
  install.packages("BiocManager")
  require_loadable("BiocManager", "biocmanager")
  BiocManager::install(version = bioc_version, ask = FALSE, update = FALSE)
  message("[R] Bioconductor release: ", as.character(BiocManager::version()))
}

step_cran <- function() {
  message("[R] CRAN repository: ", getOption("repos")[["CRAN"]])
  install.packages(cran)
  require_loadable(cran, "cran")
}

step_bioc <- function() {
  message("[R] Bioconductor release: ", as.character(BiocManager::version()))
  BiocManager::install(bioc, version = bioc_version, ask = FALSE, update = FALSE)
  require_loadable(bioc, "bioc")
}

step_check <- function() {
  wanted <- c(cran, "BiocManager", bioc)
  require_loadable(wanted, "check")
  if (as.character(BiocManager::version()) != bioc_version) {
    stop("[R] check: Bioconductor is ", as.character(BiocManager::version()),
         ", expected ", bioc_version, call. = FALSE)
  }
  ip <- installed.packages(fields = "Repository")
  ip <- ip[is.na(ip[, "Priority"]) | ip[, "Priority"] != "base", , drop = FALSE]
  lock <- data.frame(
    package    = ip[, "Package"],
    version    = ip[, "Version"],
    repository = ifelse(is.na(ip[, "Repository"]), "", ip[, "Repository"]),
    requested  = ip[, "Package"] %in% wanted,
    row.names  = NULL
  )
  lock <- lock[order(lock$package), ]
  lock_file <- Sys.getenv("R_LOCK_FILE", unset = "envs/R_packages.lock.tsv")
  writeLines(c(
    paste0("# ", R.version.string),
    paste0("# Bioconductor ", as.character(BiocManager::version())),
    paste0("# CRAN ", getOption("repos")[["CRAN"]])
  ), lock_file)
  suppressWarnings(write.table(lock, lock_file, sep = "\t", quote = FALSE,
                               row.names = FALSE, append = TRUE))
  message("[R] lock file: ", lock_file, " (", nrow(lock), " packages)")
}

steps <- list(biocmanager = step_biocmanager, cran = step_cran,
              bioc = step_bioc, check = step_check)
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) args else names(steps)
bad <- setdiff(todo, names(steps))
if (length(bad)) {
  stop("unknown step(s): ", paste(bad, collapse = ", "),
       ". Use one of: ", paste(names(steps), collapse = ", "), call. = FALSE)
}
for (s in todo) steps[[s]]()
