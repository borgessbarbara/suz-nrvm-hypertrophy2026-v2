# Handoff — step 8 (R14, R19), 22 Dec 2026

Branch `claude/seba-final-decisions`. Work rules as in steps 5-7: one stage at
a time; review → report → wait for OK → fix → test → commit → push → ask.
Delete this file when step 8 is done.

## Done

- Steps 1-7 (circRNA branch: bash 12, 12b, 13, 14, 15, 16; R04, R04b).
- R02: `ann_small` defined (it was never created, so R02 stopped before
  writing the mRNA/lncRNA DE tables). Tested on a synthetic annotation.

## Next: R14 (fixes approved by B. Borges)

1. Fixed input paths, no basename search (`find_input` / `in_file`):
   - mRNA DE: `<in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed/NE_vs_Ctrl_{6h,24h}_mRNA_DE.txt`
   - phase lists: `<in-dir>/R02_deseq2_mRNA_lncRNA/DESeq2_Multifactorial_Results_fixed2/{early,sustained,late}_mRNA.csv`
     (`_fixed2` decided by B. Borges, 22 Dec 2026; `OPEN_ISSUES.md` §8.0)
   - KEGG: `<in-dir>/R02_deseq2_mRNA_lncRNA/GSEA_results/KEGG_6h_vs_24h_{Only6h,Only24h,Shared}_long_format_SYMBOLS.txt`
   - miRNA DE: `<in-dir>/R03_mirna_deseq2/miRNA_DE_per_timepoint/DE_miRNA_{Up,Down}_NE{6,24}.txt`
   - miRNA lists: `<in-dir>/R03_mirna_deseq2/miRNA_lists_for_IntaRNA/miRNAs_{UP,DOWN}_{6,24}hr.txt`
   - `mature.fa` and miRWalk tables: `data/external/` (`--external-dir`)
2. `--out-dir` default `<in-dir>/R14_mirna_mRNA_integration` (bash 12 and 16
   read `$RESULTS_DIR/R14_mirna_mRNA_integration/miRNA_FASTA_by_condition/`).
3. Read the mRNA DE table by column name, not position (X3, X7, X8, X11).
4. Missing inputs stop the run, except the known gap: the three 6 h miRNA-Up
   miRWalk tables (`OPEN_ISSUES.md` §6.2) — skip that combination and log it.
5. miRNA FASTAs: report matched/missing counts; stop if a listed miRNA has
   no sequence. Check which miRBase release the stage 00 miRge3 rat library
   uses vs `data/external/mature.fa` (release unstated, likely 22.1) and
   report before choosing the sequence source.
6. FEELnc / Supp Fig 3A block (hard-coded `MSTRG.*` IDs, which change with
   every StringTie run): move to R08 if R08 lacks it, replace the hard-coded
   IDs — or defer to step 10.
7. Defer to step 10: Source Sans 3, no bold, Spanish labels, `--dpi`
   overridden by a hard-coded 600.
8. Help text says "R13".

A partial patch for items 1-2 and 4 was set aside, not committed. Re-derive it
from the list above.

## Then: R19

Review → report → OK → fix. R19 writes `Candidates_lncRNA_{6h,24h}_{UP,DOWN}.fa`
into `<in-dir>/R19_intarna_lncRNA_candidates/`, which bash 12 now reads by
fixed path. Check: fixed inputs, `--out-dir` under `<in-dir>`, kept samples,
missing inputs stop the run.

## Later steps (planned)

- Step 9: ceRNA, R20-R25. R20 must stop re-running DESeq2 on
  `raw_count_matrix_all_*` (rows from two callers; see `OPEN_ISSUES.md` §7.5).
- Step 10: figure stages R05-R13, R15-R18 (fixed paths, Source Sans 3, no
  bold, PDF/PNG pairs). R05 and R11 also read the phase lists: use `_fixed2` (§8.0).
- Step 11: R26 and a full dry run of `_run_r_analysis.sh` in Docker.

## Testing setup that worked

- `dockerd` may need starting; `rocker/r-ver:4.6.2` with `--network host -e
  HTTPS_PROXY -e https_proxy -v /root/.ccr/ca-bundle.crt:/ca.crt -e
  CURL_CA_BUNDLE=/ca.crt`. Install optparse, readr, dplyr, stringr, tidyr,
  purrr, tibble, BiocManager, then Bioconductor 3.24 DESeq2 and Biostrings
  (about 10 minutes); `docker commit` the container to reuse it.
- Checks: `bash scripts/checks/check_hardcoded_paths.sh`,
  `bash scripts/commands/make_checksums.sh --verify` (regenerate after
  `metadata/` changes), `Rscript scripts/checks/check_io_graph.R`.
