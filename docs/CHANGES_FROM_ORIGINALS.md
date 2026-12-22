# Changes from the originals

What this repository does differently from the scripts and notebooks received,
and why. **Ordered the way the pipeline runs**, so a stage can be reviewed
against its original without hunting.

Nothing here was changed silently. Every entry names the original file under
`archive/`, which holds every package received byte-for-byte and is never
executed.

### How to read an entry

| | |
|---|---|
| **Original** | the file under `archive/` this stage was built from |
| **Changed** | what differs, and why |
| **Manuscript** | where the v14 Methods disagree with the original script, and which one this repository follows |

Manuscript sources compared: `NE_NRVM_CDDIS_adapted_v14-SL.docx`,
`NE_NRVM_CDDIS_Supplementary_Information_v14.docx`,
`Final_Supplementary_Tables_S1-S8_v14_2.xlsx`, and figures 1-6 / S1-S5.
`bash_scripts.txt` below means
`archive/raw_scripts_original/bash_scripts/bash_scripts.txt`, the raw command
log; line numbers are to that file.

Anything still unresolved is in [`OPEN_ISSUES.md`](OPEN_ISSUES.md), not here.

---

# Part 1 — changes that apply to every stage

These were made once, in a shared place, rather than 27 times.

## 1.1 No path is baked in

The originals carried five different machine roots between them:
`C:/Users/sebau/...`, `C:/Users/sebau/Downloads`, `/mnt/data`,
`/home/vmaracaja/shared-projects/SUZ_sr_2025` and
`/home/vmaracaja/shared-projects/sebauz_sr`, plus `D:` and `E:` drive letters
in the circRNA notebooks. 17 scripts had one hard-coded;
`12_ceRNA_coherent_pairs_and_triplets_ALL_RECORDS_FINAL.R` had the same one
three times (`:8`, `:21`, `:28`).

Every R stage now takes `--in-dir` / `--out-dir` through optparse, and every
bash stage reads its directories from environment variables named in its
header. Inputs resolve by **basename** through `find_input()` in
`scripts/R/lib/io.R`, which searches `--in-dir` recursively and then the
working directory, and passes a full path through unchanged.

`scripts/checks/check_hardcoded_paths.sh` fails on any reintroduction.

## 1.2 Browser-download duplicates removed

Seven scripts listed `name(1).csv`-style filenames as **first-preference**
input candidates: `31_`, `32f_`, `35_`, `36b_`, `37c_`, `39e_` and
`24_FINAL_circRNA_lncRNA_miRNA_mRNA_cross_reference.R`. A stale copy left in a
download folder would have been picked over the real file.

All removed. `find_input()` rejects the `name(N).ext` pattern outright rather
than deprioritising it.

## 1.3 Every stage owns its output directory

The raw `12_*` script and all three `Figure8_*` variants wrote **identical
filenames** into one shared `Paper_ceRNA_candidates/` directory, so whichever
ran last won.

Each stage now writes to `results/R<NN>_<stage>/` and nothing writes into
another stage's directory. Each output directory also gets a
`00_INPUT_manifest.csv` recording which file was resolved for each input role,
with size and mtime.

## 1.4 One pinned Ensembl connection

Four unpinned biomaRt call sites existed: `useEnsembl(..., version = 114)` in
the metadata notebook, `useEnsembl(mirror = "uswest")`, and two bare
`useMart("ensembl")` calls in the circRNA annotation notebook.

All replaced by `connect_ensembl()` in `scripts/R/lib/ensembl.R`, pinned to the
archive host for the active release. `version=` is deliberately **not** passed
alongside an archive host — biomaRt's resolution between the two has changed
across package versions.

Two defects fixed in the same place:

- **`https://sep2025.archive.ensembl.org/` with a trailing slash** fails with
  `Error: Can't retrieve empty body`. `suz_normalize_host()` strips it.
- **`getBM(values = ...)` with no `filters = ...`**
  (`00_annotation_biomart.Rmd:47,129`) is silently ignored by biomaRt, so those
  chunks never retrieved what they appear to. `suz_getBM()` refuses the
  pattern instead of returning the wrong table.

`scripts/checks/check_biomart_pinning.sh` fails on any other call.

## 1.5 One CLI convention

`MASTER_results_report_builder_v3_8_1.R` was the only already-parameterised
script in the corpus. Its `commandArgs` pattern became the house style, lifted
to optparse: every R stage takes `--in-dir`, `--out-dir`, `--dpi` and `--help`.

While porting, 16 stages were found to rebind `out_dir` to a bare relative path
**after** the CLI had set it — every one of them would have written into the
current working directory instead of `--out-dir`. All now nest under
`.suz_out_root`.

## 1.6 Three shared libraries instead of copy-paste

| `scripts/R/lib/` | Replaces |
|---|---|
| `io.R` | per-script delimiter sniffing (`12_*:40-44` tab/comma, `24_FINAL_*` semicolons), the column resolver from `MASTER_results_report_builder:157`, and the Windows MAX_PATH guard from `32f_*:28-31` |
| `ensembl.R` | the four biomaRt call sites |
| `plotting.R` | per-script `ggsave` calls and per-script colour choices; one direction, RNA-class and temporal-phase palette so panels assembled side by side agree |

## 1.7 Figures are always a PDF/PNG pair

`save_figure()` writes `<stem>.pdf` (cairo where available, with a fallback)
and `<stem>_<dpi>dpi.png`, default 600 dpi. The originals mixed formats, dpi
and devices.

## 1.8 The conda environments

The original material records only one environment name, `IntaRNA_lncRNA`, in
`archive/raw_scripts_original/intarna_related/command_lines.txt`. Everything
else about the software stack had to be reconstructed from the commands and
version strings in the scripts, which is what
`metadata/software_tool_inventory.tsv` holds.

Five environments, matching the names the stages activate:

| File | Environment | Stages |
|---|---|---|
| `envs/environment_qc_align.yml` | `env_qc_align` | bash 01-10, 09b-09e |
| `envs/environment_mirge.yml` | `env_mirge` | bash 11 |
| `envs/environment_intarna.yml` | `env_intarna` | bash 12, 16 |
| `envs/environment_circrna.yml` | `env_circrna` | bash 13-15 |
| `envs/environment_feelnc.yml` | `env_feelnc` | bash 09 |

The R stages use the Docker image's R (rocker), not a conda environment;
`envs/environment_r.yml` was removed with the host conda route (below).

They are split rather than merged because the splits are forced: IntaRNA pulls
a Boost/ViennaRNA stack that conflicts with the aligners (and was separate in
the original analysis too), and the R/Bioconductor stack shares nothing with
the command-line tools.

**Changed 21 Dec 2026 (B. Borges): Docker only, latest versions.** The
environments are built only inside the Docker image; the host conda route
(`scripts/commands/create_envs.sh`, `envs/environment_r.yml`) is removed. Its
verification part survives as `scripts/checks/check_conda_envs.sh`, which the
image's check stage runs. Every tool is pinned to the newest bioconda/
conda-forge release that solves together with the rest of its environment, as
checked on 21 Dec 2026 with `mamba env create --dry-run` in
`condaforge/miniforge3:26.9.4-2`. Bumped: Salmon 2.8.0 → 2.14.0, gawk 5.4.1 →
5.4.2, ucsc-gtfToGenePred 482 → 502, samtools 1.24 → 1.25 and r-base 4.6.1 →
4.6.2 in `env_mirge`. Held below the latest because they do not solve:
samtools 1.24 in `env_qc_align` and `env_circrna` (StringTie 3.0.3 needs
htslib < 1.25), ViennaRNA 2.7.2 (IntaRNA 3.4.1 needs < 2.8), curl 8.23.0
(8.24.0 needs openssl 4, which wget 1.25.0 and the `env_mirge` stack refuse).
Each file's header records its exceptions. The image writes what resolved to
`/opt/suz-env/envs/*.lock.yml`; `metadata/software_tool_inventory.tsv` lists
the pinned version beside the original run's.

The earlier text here ("No version is pinned") was out of date: the files had
been pinned when the image was first built.

Four defects were fixed in the environment files themselves, none of which
would have survived a single `conda env create`:

| Defect | Fix |
|---|---|
| Every file declared `name: suz_<x>` while all 16 bash stages run `conda activate env_<x>`. **Nothing would have activated.** | Renamed to `env_<x>`, matching both the activation call and the error message `_activate_env.sh` prints. `create_envs.sh` now refuses to build a file whose `name:` does not match |
| `clear` was listed as a bioconda dependency. **It does not exist there** (404). CLEAR installs from source | Removed from `dependencies`, and its build requirements added instead — CIRCexplorer2, HISAT2, **StringTie** (which was missing), pysam, pybedtools. The `git clone` + `setup.py install` command is in the file header and `create_envs.sh` prints it |
| `mirge3=3.0` pinned a version that does not exist. The tool is branded miRge3.0 but the bioconda package is versioned independently, currently 0.1.4 | Unpinned, with the discrepancy explained in the header so nobody re-pins it |
| All five listed the `defaults` channel alongside conda-forge and bioconda, which breaks bioconda's required channel order and can fail outright on Anaconda's terms of service | `conda-forge`, `bioconda`, `nodefaults`. `create_envs.sh` also sets `channel_priority strict`, which bioconda requires and a YAML file cannot express |

Also: `openjdk` was dropped from the circRNA environment — it was there only
for CIRI-vis, which the same comment called "not part of the pipeline".

**Stages 09b-09e did not activate any environment**, although the chain's whole
reason for pinning `gawk` is that stage 09e needs GNU awk's three-argument
`match()`. All four now activate `env_qc_align`, after argument parsing so
`--help` still works without conda.

### The container

The README has always said the pipeline is Linux-first and that Windows should
go through WSL2 or Docker, but no `Dockerfile` existed. There is one now: a
single image with R from rocker and five conda tool environments, with CLEAR
built in.

**Changed 21 Dec 2026 (B. Borges): the base is `rocker/r-ver:4.6.2`.** The
first version was built on `condaforge/miniforge3` with all five conda
environments, R included. R and its packages now come from rocker, installed
by `envs/install_r_packages.R`:
CRAN binaries from a dated Posit Package Manager snapshot (`CRAN_DATE`),
Bioconductor pinned to 3.24 (`BIOC_VERSION`). The installer runs in four
steps, one layer each (BiocManager, CRAN, Bioconductor, check), stops on any
package that fails to load, and writes `envs/R_packages.lock.tsv`. `env_r` is no longer built in the image.

Four choices in it are load-bearing:

- **conda is still needed**, for the tools: FEELnc, miRge3, CIRIquant,
  IntaRNA, gffcompare and most others exist only on bioconda, and
  `scripts/bash/_activate_env.sh` calls `conda info --base` and then
  `conda activate` directly (micromamba provides neither). `/opt/conda` is
  copied from the official `condaforge/miniforge3:26.9.4-2` image, which
  defaults to conda-forge and ships no `defaults` channel, matching
  `envs/*.yml`. It sits at the **end** of `PATH`, so the image's R stays first;
  each bash stage puts its environment in front when it activates it.
- **The environment files had never been solved.** The first build found three
  problems, fixed 21 Dec 2026 (B. Borges): `python=3.15.0rc3`, a release
  candidate only available from conda-forge's `python_rc` label, is now
  unpinned in qc_align, mirge and circrna; FEELnc moved to `env_feelnc` (see
  stage 09); in circrna, the `perl=5.44.0` pin is removed, and so are
  `perl-bioperl` and `coreutils`: BioPerl's `perl-bio-samtools` needs zlib
  below 1.3, which conflicts with `samtools=1.24`, and nothing in the
  repository uses BioPerl (the `ciri2` and `ciri-as` packages bring their own
  dependencies); coreutils comes with the OS. `setuptools` is added to
  circrna: CLEAR's `setup.py` needs it and current Python no longer ships it.
- **`set -u` is switched off during `conda activate`.** The compiler packages
  in `env_feelnc` ship activation scripts that read unset variables
  (`ADDR2LINE`), which aborted any caller running under `set -u` — every bash
  stage, and `create_envs.sh`. `_activate_env.sh` and `create_envs.sh` now turn
  nounset off for activation only and restore it afterwards.
- **`ENV BASH_ENV=/opt/conda/etc/profile.d/conda.sh`** rather than an entrypoint
  wrapper. `conda activate` does not work in a non-interactive shell unless
  `conda.sh` has been sourced, and `BASH_ENV` makes every `bash -c` source it.
  `/etc/bash.bashrc` covers the interactive case.
- **`--platform linux/amd64`.** bioconda publishes linux-64 only; without it the
  build silently fails to solve on Apple silicon.

The environments are built from `envs/` *before* the rest of the repository is
copied, so editing a stage script does not invalidate the expensive
environment layers; the R packages are installed before both, from
`envs/install_r_packages.R` alone. The build then runs the repository's own
checks, `create_envs.sh --verify-only` (now `scripts/checks/check_conda_envs.sh`) and every R stage's `--help`, so a
broken image fails instead of shipping. The image carries its own version
manifest under `/opt/suz-env/`: `envs/*.lock.yml` and `R_packages.lock.tsv`.

**Changed 21 Dec 2026 (B. Borges): the image holds no repository code.** It
is the software environment only; the clone is mounted at `/work` at run time,
so code and data come from git, not from the image, and nothing from
`archive/` or `data/` is published with it. The checks still run during the
build, in a separate `check` stage that copies the repository; only the marker
`/opt/suz-env/CHECKS_PASSED` reaches the final image. Image tags name the
environment version (`env-2026.12`), not a commit. The image is published as
`itsiaguara/suz-nrvm` on Docker Hub.

`archive/` is deliberately **not** in `.dockerignore`: it is 1.5 MB, and 96 of
the 127 rows in `metadata/frozen_inputs_checksums.tsv` point into it, so the
`check` stage needs it in the build context.

## 1.9 Line endings

`.gitattributes` forces LF on every script. The pipeline is Linux-first and
CRLF breaks shebang lines.

---

# Part 2 — the bash stages, in run order

## Stage 00 — `00_download_references.sh`

**Original:** `archive/starter_v1_original/metadata/reference_manifest.tsv` and
`commands/example_future_pipeline_call.sh`.

**Changed — the annotation filename.** The starter package, the circRNA
addendum and the manuscript Methods all name
`Rattus_norvegicus.mRatBN7.2.115.gtf`. **That file has never existed.** The rat
assembly switched from mRatBN7.2 to GRCr8 at release 114, so release 115 ships
`Rattus_norvegicus.GRCr8.115.gtf`. Wherever the impossible name appears, a
release number and an assembly name have been combined from two different
sources.

| Release | Rat GTF | Assembly | biomaRt archive |
|---|---|---|---|
| 112, 113 | `mRatBN7.2.<rel>.gtf.gz` | mRatBN7.2 (rn7) | — |
| **114** | `GRCr8.114.gtf.gz` | **GRCr8 (rn8)** | `may2025.archive.ensembl.org` |
| **115** | `GRCr8.115.gtf.gz` | **GRCr8 (rn8)** | `sep2025.archive.ensembl.org` |
| **116** | `GRCr8.116.gtf.gz` | **GRCr8 (rn8)** | `jun2026.archive.ensembl.org` |

**Active release: 115** (S. Urquiza, 2 Nov 2026: "use Ensembl 115 consistently";
the repository had been locked at 116). `metadata/reference_release.tsv`
marks 115 active and every stage defaults to it; `ENSEMBL_RELEASE=116` (or 114)
still selects the others. Stage 00 writes the exact FASTA/GTF filenames and
their md5s into `metadata/reference_manifest.tsv`, which is what Seba asked the
manifest to carry.

**Changed — primary assembly, not toplevel.** The stage now builds
`dna.primary_assembly`, preferring a single published archive and otherwise
downloading the per-chromosome parts and concatenating them. It **refuses to
fall back to toplevel silently.**

The manuscript Methods were right about this and an earlier version of this
repository was wrong: it had been downloading `dna.toplevel.fa` on the
incorrect claim that Ensembl publishes no primary assembly for GRCr8. Ensembl
publishes `Rattus_norvegicus.GRCr8.dna.primary_assembly.*`, split per
chromosome, and its own FASTA README settles what that means — toplevel
"includes ... N padded haplotype/patch regions", while the primary assembly
excludes them and "is best used for performing sequence similarity searches
where patch and haplotype sequences would confuse analysis". Only when no
primary-assembly file is published are the two equivalent.

The raw command log shows this was understood at the time: `:46` marks the
toplevel index **`(NO USAR)`** — do not use — and `:49-50` points at the
primary-assembly index. The circRNA branch agrees:
`rat_primary_assembly_orderr8.fa`.

`PRIMARY_PARTS` defaults to `1..20 X Y MT`. **`nonchromosomal` is excluded**
(B. Borges, 8 Oct 2026).

**Changed — one release switch.** `metadata/reference_release.tsv` drives the
GTF path, the FASTA URLs and the biomaRt archive together. `ENSEMBL_RELEASE`
overrides for one run. A `url_exists()` probe now fails with the URL it tried
rather than writing a zero-byte file.

**Manuscript:** genome FASTA correct; GTF filename impossible and the release
number contested — see [`OPEN_ISSUES.md`](OPEN_ISSUES.md) §3.1.

## Stages 01-05 — QC, trimming, alignment, BAM

**Original:** carried over from the starter package's stage scripts, which were
already sound.

**Changed:** headers normalised to one house style (purpose, settings, `Usage`,
`Env`, `Next`). No parameter changed.

**Manuscript:** agrees throughout — fastp
`-f 10 -F 10 -3 --cut_tail_mean_quality 28 -q 30` (`:66`), HISAT2
`--dta-cufflinks -S` (`:78-90`). The Methods omit fastp's `-3` and the thread
count; both are carried.

## Stage 06 — `06_stringtie_assemble_merge.sh`

**Changed:** `STRINGTIE_EXTRA` added, defaulting to **empty** — plain
reference-guided assembly, which is what the Methods describe.

**Changed — assembly and merge use the 12 kept samples.** The stage reads
`metadata/longRNA_samples.tsv` and assembles only the samples with
`include_final_analysis = yes`; SQ3_ln, SQ4_ln, SQ5_ln and SQ6_ln are left
out, so no transcript enters the catalogue on the excluded libraries' evidence
alone. A missing BAM stops the stage. The list of GTFs merged is kept as
`06_stringtie_assembly/merge_list.txt`. Decision: B. Borges, 21 Dec 2026.

This departs from every merge recorded in `bash_scripts.txt`, which included
libraries that were later excluded (SQ3/SQ4 at `:138` and `:158`;
SQ3/SQ4/SQ6 at `:190`). The GRCr8 merge itself was not recorded. Expect the
novel-transcript set to differ from the old run for this reason as well as
the release change.

**The GRCr8 StringTie invocation was never recorded.** Every StringTie command
in `bash_scripts.txt` is rn7-era (`mRatBN7.2.ensembl.gtf` or `.112.gtf`). Among
those, `--conservative` appears in five (`:107`, `:109`, `:152`, `:154`,
`:156`) and two early single-sample tests add `-f 0.05 -m 200 -t -s 3.0`
(`:107`, `:109`). Which, if any, carried into the final run is unknown, so the
flags are a variable rather than a default:

```bash
STRINGTIE_EXTRA="--conservative" bash scripts/bash/06_stringtie_assemble_merge.sh
```

**Manuscript:** describes guided assembly with no extra parameters, which is
the default here. See [`OPEN_ISSUES.md`](OPEN_ISSUES.md) §3.4.

## Stages 07-08 — gffcompare, gffread

**Changed:** gffcompare `-r <reference>`, as before. The tmap and refmap
are moved to fixed names, `07_gffcompare/merged.tmap` and `merged.refmap`
(gffcompare names them after the input and, depending on version, writes
them beside it). R01 reads `merged.tmap`. Stages 06-08 now write under `${RESULTS_DIR}`. gffread
extracts all transcripts plus the novel intergenic subset
(`class_code "u"`). Both match `:149`, `:182`, `:185`, `:188` and the Methods.

## Stage 09 — `09_feelnc_classify.sh`

**Changed — the classifier window is 1 kb, not 200 bp.**

The Methods say "a 200 bp to 100 kb window (`--window=200 --maxwindow=100000`)".
The final 6+24 h GRCr8 run, `:300`, is:

```
FEELnc_classifier.pl ... --window=1000 --maxwindow=100000
  > lncRNA_classes_CNE624_rn8_8_annotated_1kb_100kb.txt
```

That output filename is exactly what the downstream stages consume.
`--window=200` appears only in six earlier exploratory runs (`:199`, `:207`,
`:209`, `:219`, `:227`), every one of which used maxwindow 10 000 or 50 000 and
produced a differently named file that nothing reads. The Methods sentence
pairs the window from the discarded runs with the maxwindow from the final one.

This repository follows the data: **1 kb to 100 kb**, with the evidence quoted
in the script header. The Methods text needs correcting.

**Changed — codpot parameters carried forward.** `bash_scripts.txt` has the
heading `M2` with **nothing under it** (`:295-297`): Module 1 and Module 3 of
the final run were recorded, Module 2 was not. The stage uses the parameters
that were identical across all four earlier recorded codpot runs —
`--mode=intergenic -b transcript_biotype=protein_coding -b transcript_status=KNOWN`
— plus `--monoex=1`, which the Methods confirm.

**Changed — the filter step no longer passes `-b transcript_status=KNOWN`.**
The recorded GRCr8 filter command (`:293`) uses only
`-b transcript_biotype=protein_coding --monoex=1`; the extra flag had been
added here without a source. It has no effect on Ensembl input: the GRCr8.115
GTF carries no `transcript_status` attribute, and FEELnc rejects a line only
when the attribute is present with another value (`lib/Parser.pm`,
`parseAttributes`). The codpot flag is kept as recorded, with the same
(non-)effect. Decision: B. Borges, 21 Dec 2026.

Stages 09-09e now write under `${RESULTS_DIR}`.

**Changed — FEELnc has its own environment, `env_feelnc`.** feelnc 0.2, the
only bioconda release, is built against perl 5.26 and old perl modules. It did
not solve inside `env_qc_align` under the strict channel priority bioconda
requires; on its own, with flexible priority, it does (perl 5.26.2, bioperl
1.7.2). Stage 09 now activates `env_feelnc`. Found in the first Docker build,
21 Dec 2026.

**Manuscript:** three modules and `--monoex=1` agree; the window does not.

## Stage 09b — `09b_feelnc_split_exon_gtfs.sh` — RECONSTRUCTED

**Original: none.** The metadata chain begins by reading an `exons/` directory
whose generating command is in neither the metadata folder nor
`bash_scripts.txt`.

It was identified from the data, and the evidence is strong:

- FEELnc's 42,040 classified lncRNA transcripts are **100 % contained** in
  `exons/*.lncRNA.gtf` — the set difference in that direction is exactly 0;
- `.lncRNA.gtf` and `.otherRNAs.gtf` are **disjoint**;
- all 46,030 transcript IDs are gffcompare `.tmap` `qry_id`s;
- the subset spans all 13 class codes, so it is not class-code driven;
- the files are exon lines only, with the minimal attribute set.

That is the FEELnc_codpot signature: `.annotated.gtf` is the candidate set,
`.lncRNA.gtf` the coding-potential lncRNA calls, `.otherRNAs.gtf` the
complement. Two residuals confirm it — 42,127 − 42,040 = **87** lncRNA
transcripts the classifier drops as orphans with no partner in the
1 kb/100 kb window, and 46,030 − 42,127 − 3,822 = **81** in codpot's `noORF`
bucket.

`scripts/checks/check_feelnc_split_counts.sh` reproduces 46,030 / 42,127 /
3,822 with both invariants, and **currently passes exactly** against the
historical directory. That check is the only evidence the reconstruction is
right; the command itself still needs confirming.

## Stages 09c-09e — the transcript-metadata chain

**Originals:** `archive/transcriptome_metadata_original/` —
`extract_transcript_ids.sh`, `subset_merged_gtfs.sh`,
`filter_out_lncRNAs.sh`.

These three shell scripts run **before** the metadata notebook that became R01,
and R01 is unreproducible without them. Previous versions of this repository
omitted the chain entirely.

**Changed — the hard-coded `case` block.** `subset_merged_gtfs.sh` dispatched on
a 12-arm `case` with no arm for `CNE_24_STAR.annotated`, only the misspelled
`CNE24_STAR.annotated` that happened to match one odd filename. A
correctly-named file fell through to `*)` and was skipped with a warning only.
Stages 09c-09e process only the files for `PREFIX` (default
`CNE_6_24_HISAT2`), named exactly; other files in their folders are ignored
and a missing one stops the stage.

**Changed — one working directory.** The three originals carry two different
server roots: `SUZ_sr_2025` in the first two, `sebauz_sr` in the third. That
looked like a sign the chain had been run in pieces against different data, but
it was not — the directory was renamed by accident partway through, and it is
one data generation (B. Borges, 15 Oct 2026). All three stages now default
to folders under `${RESULTS_DIR}`.

**Fixed — 09e output folder.** `--transcripts-dir` did not move the output,
because the output folder had already been set from the default.

**Changed — intermediates go under `results/`.** The `<id>_transcript_ids.txt`
files and `transcript_extraction_*.log` were written beside their inputs. They
now land in the stage's own output directory.

**Changed — gawk is now required, loudly.** `filter_out_lncRNAs.sh:26` uses GNU
awk's three-argument `match()`. Under mawk or BSD awk the capture group is
never populated, **every line passes the filter**, and the output is an
unfiltered GTF that looks correct. Stage 09e checks for gawk and aborts;
`envs/environment_qc_align.yml` pins it as a hard dependency, not a nicety.

**Changed — HISAT2 only.** The originals covered both the HISAT2 and STAR
branches. Confirmed with S. Urquiza that only HISAT2 feeds the manuscript, so
the STAR half is dropped.

## Stage 10 — `10_salmon_index_quant.sh`

**Changed — a decoy-aware gentrome index.** The Methods say "a genome-aware
decoy/gentrome index", and they are right. `:232-235`:

```
salmon index -t gentrome_CNE624_8_H.fa -i transcripts_CNE624_H_index \
             --decoys decoys.txt -p 6 -k 31
```

This repository had been building a transcriptome-only index, which gives
different quantifications. Stage 10 now builds a gentrome (transcripts +
genome) with a decoy list, same `--decoys` and `-k 31`. `BUILD_DECOY=0`
restores the old behaviour and warns.

Quantification at `:286-288` uses `-l A -p 8 --validateMappings`, which agrees
with the Methods and is kept.

**Changed — Salmon 2.14.0, not 1.10.3.** The original run used Salmon v1.10.3
(`:280`). **Decision (B. Borges, 21 Dec 2026): use the latest release**, 2.14.0
(19 Dec 2026), pinned in `envs/environment_qc_align.yml`. This replaces the
same day's choice of 2.8.0, which had been taken for the latest. The Methods
must say 2.14.0. A 1.x index cannot be loaded by 2.x, and 2.9.0 changed the
index format again, so the index is always built by stage 10. The release
notes record changes to quantification after 2.8.0: from 2.10.0 the
fragment-length distribution is estimated from every concordant pair, and from
2.12.0 selective alignment pairs small dovetails by default. Quantifications
will therefore not be identical to the 1.10.3 run; the size of the difference
is unknown until the re-run. Source: https://github.com/COMBINE-lab/salmon/releases.

**Changed — only the 12 kept samples are quantified** (B. Borges, 21 Dec 2026).
The stage no longer globs `02_trimmed_fastq/`; it loops over `LONGRNA_KEEP_IDS`
(`include_final_analysis = yes`) and reads
`<sample_id>_1_trimmed.fastq.gz` / `_2_trimmed.fastq.gz` by fixed path. A
missing file for any kept sample stops the stage before Salmon runs. SQ3_ln,
SQ4_ln, SQ5_ln and SQ6_ln are never quantified. Output stays
`10_salmon_quant/<sample_id>/quant.sf`.

**Changed — the index is rebuilt when its input changes** (B. Borges, 21 Dec
2026). An existing `salmon_index/` used to be reused whatever it was built
from. Stage 10 now writes `salmon_index.fingerprint` (sha256 of
`merged_transcripts.fasta` plus `BUILD_DECOY`) after a successful build and
rebuilds when it differs or is missing. The genome FASTA is not part of the
fingerprint.

**Changed:** defaults under `${RESULTS_DIR:-results}`; the single-end branch is
removed (every library is paired-end, and `_samples.sh` already enforces it).

**Changed:** `REPO_ROOT` was used but never defined — the stage would have
aborted under `set -u`.

## Stage 11 — `11_mirge3_run.sh`

**Original:** `archive/raw_scripts_original/miRge_scripts/miRge_3.txt`.

**Changed — the flags the Methods name do not exist.** The Methods say "the rat
miRBase library (`-lib` and `-rat`)". There is no `-rat` flag. The recorded
invocation is:

```
-lib <miRge3_Lib> -on rat -db mirbase
-a AGATCGGAAGAGCACACGTCT          3' adapter
-g GTTCAGAGTTCTACAGTCCGACGATC     5' adapter
-dex -mdt DESmetadata_24h.csv
```

`-on rat` is the organism flag and `-db mirbase` is what makes it miRBase.
Confirmed by S. Urquiza, 2 Jul 2026: the Methods text will be corrected.

**Changed — rewritten to run both time points (2 Nov 2026 decisions).** Only the
24 h command survives; S. Urquiza's recovery package carries a 6 h template
reconstructed from it (`archive/resource_recovery_v1_original/commands/`).
The stage now:

- requires `SMALLRNA_FASTQ_DIR` and `MIRGE_LIB`, and reads the small-RNA sheet
  by column name (`sample_id`, `time`, `treatment`, `fastq`);
- runs miRge3.0 once per time point with the recorded flags plus `-cpu` and
  `-mEC`; the 6 h run is labelled reconstructed in the log;
- copies the newest `miRge.*/miR.Counts.csv` to
  `miR.Counts_{6h,24h}_3v3.csv`, which R03 reads.

**Changed — only the kept libraries are quantified** (B. Borges, 22 Dec 2026).
The 24 h command ran on all eight libraries. Stage 11 now runs on the six
`include_final_analysis = yes` libraries per time point (3 Control + 3 NE,
checked) and never on SQ5_mi, SQ6_mi, SQ3_mi or SQ4_mi. Every FASTQ is checked
before miRge starts. miRge counts each library separately, so the kept
libraries' counts should be the same either way; what changes is that nothing
is computed jointly with the excluded ones.

**Changed — `-dex` off by default** (B. Borges, 22 Dec 2026). miRge's own
DESeq2 output is read by nothing downstream (R03 runs DESeq2), and its `-mdt`
file `DESmetadata_24h.csv` is unrecoverable. `MIRGE_DEX=1` turns it on and
writes `DESmetadata_<tp>.csv` (`sample,group`) for the kept libraries, in the
format `rScripts/difxp_DESeq.R` in the miRge3.0 source reads.

The 3 v 3 matrices are derived, not external inputs.

## Stage 12 — `12_intarna_run.sh`

**Original:**
`archive/final_package_v3_original/03_INTARNA_COMMANDS/IntaRNA_commands_as_used.sh`
and `archive/raw_scripts_original/intarna_related/command_lines.txt`, the only
record of `conda activate IntaRNA_lncRNA`.

**Changed:** the four lncRNA–miRNA commands are parameterised, keeping
`--mode=M --outMode=C` and, critically, **the output filenames**, which must
keep matching the `Interact_*.csv` glob that R21 reads. Verified against
`IntaRNA_manifest.tsv`.

All eight runs (four here, four in stage 16) deliberately pair UP ncRNAs
against DOWN miRNAs and vice versa, because a sponging relationship predicts
opposite directions. The Methods' MFE ≤ −20 kcal/mol is applied downstream in
R21.

**Fixed 22 Dec 2026 (B. Borges): the script did not do what this entry
said.** It globbed every `*.fa` in its input folder (so R19's
`Candidates_lncRNA_<tp>_ALL.fa` would also have run, against the UP
miRNAs), wrote names such as
`Interact_Candidates_lncRNA_6h_UP_miRNAs_DOWN_6hr.csv` (from which R21's
patterns recover neither direction), looked for the miRNA FASTAs in
`11_mirge3_output/` (R14 writes them), read lncRNA targets from
`results/10_intarna_candidates/` (R19 writes
`R19_intarna_lncRNA_candidates/`), and skipped a run with only a warning
when a query was missing. It now runs exactly the four recorded commands, by
fixed paths under `${RESULTS_DIR:-results}`, with the recorded output names;
all eight FASTAs are checked first and a missing or empty one stops the run.

## Stages 13-16 — the circRNA branch

The 31 Jul 2026 addendum reintroduced circRNA as an independent module. The
previous repository still described it as archived and "not included in the
final 7-figure manuscript", which is no longer true.

### Stage 12b — `12b_circrna_references.sh` — NEW

No original exists; the stage builds the STAR index, refFlat, BWA index and
`.fai` that the circRNA stages need (see `OPEN_ISSUES.md` §7.4). **Changed
22 Dec 2026 (B. Borges):** the three outputs default under `$REF_DIR` (set
by `_references.sh`, default `references/`) instead of a fixed
`<repo>/references/`, so they follow the genome and GTF when `REF_DIR` is
moved. With `REF_DIR` unset the paths are unchanged.

### Stage 13 — `13_circrna_circexplorer.sh`

**Originals:** `CIRCexp3_run_all_2023_SebaNECardio.sh`, `_2.sh`, `_3.sh`.

**Changed:** three near-identical scripts consolidated into one sample-sheet
loop. `set -euo pipefail` added. **Each sample gets its own scratch
directory** — the originals shared one `*.fq` glob and were unsafe to run
concurrently.

**Changed 22 Dec 2026 (B. Borges):**

- **Kept libraries only.** The loop runs over `LONGRNA_KEEP_IDS`
  (`include_final_analysis = yes`), so SQ3_ln, SQ4_ln, SQ5_ln and SQ6_ln are
  never processed. `--only` accepts kept samples only. FASTQ paths come from
  the sample sheet (`fastq_path`, `FASTQ_DIR`), not `fastq_manifest.tsv`.
- **Fixed inputs with defaults, all checked before the first sample:** genome
  and GTF from `_references.sh`, refFlat and STAR index from stage 12b, the
  HISAT2 index from stage 04 (`$RESULTS_DIR/04_hisat2_sam/hisat2_index`).
  Outputs go under `${RESULTS_DIR:-results}/13_circexplorer`.
- **`run3.py` replaced by an explicit HISAT2 step.** `run3.py` was a
  lab-local file that was never supplied; upstream CLEAR has only
  `src/run.py`, which also requires a TopHat-Fusion (bowtie1) index. The new
  step uses the HISAT2 arguments of `run.py`'s `hisat_align()` verbatim
  (`--no-softclip --score-min L,-16,0 --mp 7,7 --rfg 0,7 --rdg 0,7 --dta -k 1
  --max-seeds 20`) and writes what `run.py` writes: a sorted, indexed
  `align.bam` of the mapped records and an `unmapped.fq` of the unmapped ones
  under their bare read names. What `run3.py` changed relative to `run.py`
  is unknown.
- **Known splice sites from the GTF.** `run.py` builds them with
  `hisat2_extract_splice_sites.py` from its `-G` argument, documented as the
  annotation GTF. The original call passed the refFlat there, from which that
  script extracts no sites; the GTF is used now.
- **fastp reads the `.gz` files directly** (same settings); the separate
  decompression step is gone.
- **`CIRCexplorer2 parse -b`** writes each sample's
  `back_spliced_junction.bed` into its own result folder instead of the
  working directory, where an earlier sample's file could be reused.
- **`circ_quant`** is called as the console script CLEAR's `setup.py`
  installs, with the original arguments (`-c -b -t -r -o`). `--clear-src` is
  gone.

`CIRCexplorer2 parse`, `CIRCexplorer2 annotate`, STAR and the fastp settings
are otherwise as in the original.

**Manuscript: the Methods are right, and an earlier version of this document
was wrong to question them.** It said the Methods should "name what ran",
implying CIRCexplorer3 was a misnomer for CIRCexplorer2. It is not.

**CLEAR and CIRCexplorer3 are the same tool.** The YangLab repository is
titled "CLEAR/CIRCexplorer3". There is no separate CIRCexplorer3 binary to
invoke: CLEAR declares CIRCexplorer2 >= 2.3.6 as a dependency and calls its
`parse` and `annotate` subcommands itself, then adds `circ_quant` for FPBcirc,
FPBlinear and CIRCscore. The original script makes this plain — it runs
`.../CIRCexp3/CLEAR/src/run3.py` and `.../CIRCexp3/CLEAR/src/circ_quant.py`
around the two CIRCexplorer2 calls.

So seeing `CIRCexplorer2` in the commands is what using CIRCexplorer3 looks
like, and the pipeline is already doing it.

Two real defects remain in that Methods sentence:

- **"v1.0.0" is invented.** CLEAR publishes no version number at all. Replace
  it with the citation and the installed commit, which the image records at
  `/opt/CLEAR/INSTALLED_COMMIT`.
- **The CLEAR paper is not cited.** Ma XK, Wang MR, Liu CX, Dong R, Carmichael
  GG, Chen LL, Yang L. *A CLEAR pipeline for direct comparison of circular and
  linear RNA expression.* doi:10.1101/668657.

One note for the Methods, not a defect: `circ_quant` is run, so FPBcirc,
FPBlinear and CIRCscore are computed, but differential expression uses the raw
`readNumber` back-splice counts from `annotate`. A reader told the pipeline is
CLEAR will expect CIRCscore to appear somewhere; it does not.

### Stage 14 — `14_circrna_ciriquant.sh`

**Originals:** `CIRIquant_all_run_2023_Seba_NE_Cardio_1.sh`, `_2.sh`, `_3.sh`.

**Changed:** same consolidation. The `rn8.yml` config is not in any package;
with no `--config` the stage generates an equivalent one from the active
reference and the indexes of stages 12b and 04, and prints it
(`OPEN_ISSUES.md` §7.4).

**Changed 22 Dec 2026 (B. Borges):**

- **Kept libraries only** (`LONGRNA_KEEP_IDS`); SQ3_ln, SQ4_ln, SQ5_ln and
  SQ6_ln are never processed, and `--only` accepts kept samples only. FASTQ
  paths come from the sample sheet (`fastq_path`, `FASTQ_DIR`), not
  `fastq_manifest.tsv`.
- **Defaults fixed:** the HISAT2 index now defaults to where stage 04 writes
  it (`$RESULTS_DIR/04_hisat2_sam/hisat2_index`; the old default
  `references/hisat2_GRCr8/GRCr8` is built by no stage), the BWA index to
  `$REF_DIR/bwa_GRCr8/GRCr8`. Outputs go under
  `${RESULTS_DIR:-results}/14_ciriquant`.
- **Every input checked before the first sample:** references or `--config`,
  all FASTQs, the tools, and with `--use-circexplorer-prior` each sample's
  stage 13 file. The stage stops if CIRIquant writes no `<sample>.gtf`.
- **fastp reads the `.gz` files directly** (same settings).
- The `--use-circexplorer-prior` directory is made absolute, because
  CIRIquant runs from inside the output directory. The option stays off by
  default.

### Stage 15 — `15_circrna_ciri_as.sh`

**Original:** `CIRI_2_run_all_seba.sh`.

**Changed:** parameterised BWA-MEM `-T 19 -t 20` → CIRI2 → CIRI-AS, with the
original CIRI2 and CIRI-AS arguments. The original loop is `for m in
{13..16}`, SQ13-SQ16 only. **Widened by decision (B. Borges, 14 Oct 2026;
`OPEN_ISSUES.md` §7.3)** to every sample in the analysis; `--only
SQ13_ln,SQ14_ln,SQ15_ln,SQ16_ln` reproduces the original four.

**Changed 22 Dec 2026 (B. Borges):**

- **"Every sample" now means the 12 kept libraries** (`LONGRNA_KEEP_IDS`);
  SQ3_ln, SQ4_ln, SQ5_ln and SQ6_ln are never processed, and `--only`
  accepts kept samples only. FASTQ paths come from the sample sheet
  (`fastq_path`, `FASTQ_DIR`), not `fastq_manifest.tsv`.
- **Every input checked before the first sample:** genome, GTF, BWA index
  (default `$REF_DIR/bwa_GRCr8/GRCr8`), all FASTQs, CIRI2, CIRI-AS and the
  tools. The stage stops if CIRI2 writes no `.ciri`. Outputs go under
  `${RESULTS_DIR:-results}/15_ciri_as`.
- **fastp reads the `.gz` files directly** (same settings, including
  `-b 140 -B 140 -l 140`).
- The leftover `--all` and `--yes-widen` flags, which did nothing, are gone.

**Not carried:** two defects in the sibling `vis_run_ciri2_seba.sh` — its sample
list reads `Q13 Q14 Q15 Q16` instead of `SQ13…SQ16`, and it `rm`s the PDFs it
has just generated. Both are preserved in `archive/` and not reproduced.

### Stage 16 — `16_circrna_intarna.sh` — RECONSTRUCTED

**Original:** the four circRNA–miRNA commands in
`IntaRNA_commands_as_used.sh`, with no runner script.

**Changed:** rebuilt as a stage, same `--mode=M --outMode=C` and the same output
names. It depends on CIRI-AS sequences, so stage 15's coverage question gates
it.

**Changed 22 Dec 2026 (B. Borges):**

- **Fixed input paths under `${RESULTS_DIR:-results}`:** targets from
  `R04b_circRNA_de_temporal/`, queries from
  `R14_mirna_mRNA_integration/miRNA_FASTA_by_condition/`. The old query
  default, `results/13_mirna_mrna_integration/...`, is a folder no stage
  writes. Output goes to `${RESULTS_DIR:-results}/16_intarna_circrna`.
- **All eight FASTAs are checked before the first run, and an empty one stops
  the run too** (an empty set would otherwise fail inside IntaRNA). The output
  folder is created only after the check.
- The closing message named R20 as the stage that applies MFE <= -20
  kcal/mol; it is R21 (`energy_high <- -20`).
- The unused `MANIFEST` variable (a path into `archive/`) is gone; `--help`
  works without activating the environment.

---

# Part 3 — the R stages, in run order

## R01 — `01_transcriptome_metadata_annotation.R`

**Original:** the transcriptome-metadata Quarto notebook
(`2_nrvm_transcriptome_metadata_handling.qmd`, B. Borges). Per the decision
taken for this rebuild, no `.qmd` enters the repository; the notebook originals
stay outside it and `archive/ARCHIVE_NOTES.md` records where. The three shell
scripts of the same chain **do** come in, as stages 09c-09e.

**Changed:** ported to a clean `Rscript` with the standard CLI, HISAT2 config
only, carrying steps 1-8 of the notebook — tmap read, `getBM`, compatibility
filter, exon lengths from the GTF, `_meta_ann.csv`, `_meta_novel_lncRNA.csv`,
FEELnc validation, `_final_annotated.gtf`.

**Changed:** biomaRt pinned. The notebook called
`useEnsembl(..., version = 114)`; the stage uses `connect_ensembl()` and adds
`--dry-run-biomart`, which reports the host and release without running the
analysis.

**Changed:** depends on bash 09b-09e, which previous versions of the repository
did not contain at all.

**Changed — fixed input paths, no search.** R01 reads
`07_gffcompare/merged.tmap`, `09_feelnc_classify/lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt`
and the two `09d_transcripts/` GTFs directly under `--in-dir`, and stops if one
is missing. It used to search by name under `--in-dir`, then the whole working
directory, taking the newest copy, so an old results folder could become an
input. The output folder defaults to `<in-dir>/R01_transcriptome_metadata`
instead of a fixed `results/`.

**Changed — novel-transcript classification (B. Borges, 22 Dec 2026).**
The notebook kept as "novel" only FEELnc lncRNA calls with class code u, i or
x, and dropped reference transcripts FEELnc called lncRNA against Ensembl
(classes other than "=" and "c"). R01 now:

- calls a transcript novel when its ID is not a transcript ID of the reference
  GTF (new input: the active release's GTF under `$REF_DIR`, or `--ref-gtf`);
  reference transcripts are those IDs, whatever their class code;
- routes novel transcripts by GffCompare class code: u, x, i and y make novel
  genes; c, j, k, m, n, o (and "=" with a non-reference ID) are novel isoforms
  assigned to the reference gene in `ref_gene_id`; e, s, p, r are excluded;
- splits i into `i_sense` / `i_antisense` by comparing the transcript's strand
  with the reference transcript whose intron holds it (GffCompare assigns i on
  both strands);
- takes coding potential from FEELnc only (stage 09 unchanged, decision
  B. Borges 22 Dec 2026: no CPC2): coding = in `codpot/<P>.mRNA.gtf`,
  non-coding = FEELnc candidate not called mRNA, otherwise not tested. FEELnc's
  200 nt minimum is the only length filter;
- labels genes: reference genes and novel isoforms follow the reference
  `gene_biotype`; a novel gene is protein_coding if any of its transcripts is
  coding, lncRNA if all tested transcripts are non-coding (B. Borges,
  22 Dec 2026), with mixed genes flagged (`mixed_coding`);
- lncRNA subtypes: u intergenic, i_sense sense_intronic, i_antisense
  antisense_intronic, x antisense_exonic, y intron_host (gene level: longest
  tested transcript);
- keeps every reference transcript with its Ensembl biotype;
  `_incompatible_lncRNA.csv` is now a report, nothing is removed;
- writes three new tables: `_novel_transcripts_classified.csv`,
  `_novel_genes.csv`, `_tx2gene.csv`. `_meta_novel_lncRNA.csv` keeps its
  layout (transcripts of novel lncRNA genes) and gains `class_detail`,
  `feelnc_call`, `transcript_lncRNA_subtype`, `gene_lncRNA_subtype`,
  `mixed_subtype`. The final GTF now also holds novel protein-coding genes and
  novel isoforms, with an `assigned_gene_id` attribute.

This changes the novel lncRNA counts and adds novel isoforms and novel
protein-coding genes; the frozen tables (data/frozen/) are not comparable
class for class. See OPEN_ISSUES §8.4-8.6.

**Noted, not changed:** every row of the shipped classifier output
`lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt` already has `isBest == 1`
(42,040 of 42,040), so the `isBest` filter in R08/R14 is a **no-op on this
input**. The filter is kept, but it is not evidence that filtering occurred and
should not be described as a filtering step.

**The shipped tables are frozen rather than regenerated.** `data/frozen/` holds
`hisat2_6_24_meta_ann.csv.gz` and `hisat2_6_24_meta_novel_lncRNA.csv.gz`,
produced by this notebook at Ensembl 114, because Figure 2B was built from
them and they cannot be regenerated byte-identically — the committed notebook
is not quite the code that produced them (`.Rhistory` shows
`run_full_analysis()` called with a fourth `exon_attributes` argument the
committed version does not accept). `data/frozen/README.md` has the full
reasoning, the checksums and the column lists. Pass `--meta-ann` /
`--meta-novel` to use freshly generated output instead.

**Figure 2B reproduces exactly from them** — 21,981 protein-coding / 16,149
annotated lncRNA / 840 novel lncRNA / 1,778 snoRNA / 1,517 snRNA / 204 miRNA,
every number in the published panel, with no tuning. That is the strongest
single piece of evidence that the frozen tables are the right inputs and that
the reconstructed chain 09b-09e is faithful.

## R02 — `02_deseq2_mRNA_lncRNA.R`

**Original:**
`archive/raw_scripts_original/R_scripts/Integrated_Bulk_v3_6_24h.R` (2,564
lines).

**Changed:** CLI and path handling per Part 1. The multifactorial design
(`~ time + treatment + time:treatment`), the thresholds (padj < 0.05,
|log2FC| ≥ 1) and the correlation settings (**Pearson**, |rho| ≥ 0.8, p < 0.05,
on VST counts) are carried unchanged and all agree with the Methods.

**Noted:** `:30-33` reads `Ctrl6_rep1, Ctrl6_rep2, Ctrl6_rep4, …` — **three
replicates per group, replicate 3 excluded.** That holds across the whole
corpus: the miRNA matrices are `*_3v3_new.csv` and the final circRNA volcano
script drops `_3`. The manuscript legends say N = 3, so the manuscript is
internally consistent; the 4v4 historical circRNA notebooks are the outlier.

**But `*_3v3_new.csv` proves only that the miRNA branch used three per group,
not that it dropped the same libraries.** Total-RNA and small-RNA sequencing
are separate protocols with separate library preparations and separate QC
(B. Borges, 20 Oct 2026), so the four libraries missing from the miRNA matrices
need not be the biological replicates excluded from the long-RNA DE. Which four
they are is unrecorded — [`OPEN_ISSUES.md`](OPEN_ISSUES.md) §5.3.
`metadata/longRNA_samples.tsv` marks the four replicate-3 rows
`include_final_analysis = no_excluded_from_final_DE`.

The sample sheets describe 16 long-RNA libraries; 12 were analysed.

**Changed — the sample table comes from the sample sheet** (B. Borges, 21 Dec
2026). The original hard-coded the 12 labels and the treatment/time layout by
position three times (once per DESeq2 block) and read
`<dir>/<label>_quant/quant.sf`. R02 now builds the table once from the kept
rows of `metadata/longRNA_samples.tsv`: label `<condition>_rep<replicate>`,
treatment and time from the sheet, file `10_salmon_quant/<sample_id>/quant.sf`.
Rows are ordered Ctrl6, NE6, Ctrl24, NE24, replicates ascending, which gives the
original's labels and column order exactly (`Ctrl6_rep1 = H1_ln`,
`Ctrl6_rep2 = SQ1_ln`, `Ctrl6_rep4 = SQ13_ln`, …). Factor levels are unchanged:
treatment Control then NE, time 6h then 24h.

**Changed — fixed input paths, all outputs in the out-dir** (B. Borges, 21 Dec
2026). `--out-dir` defaults to `<in-dir>/R02_deseq2_mRNA_lncRNA`. The GTF is
`<in-dir>/07_gffcompare/merged.annotated.gtf` (no recursive search; `--gtf`
overrides), and the R01 tables are read from
`<in-dir>/R01_transcriptome_metadata/hisat2_6_24_meta_ann.csv` and
`…_meta_novel_lncRNA.csv` instead of the working directory. `--gtf` and
`--salmon-dir` are now declared options. `tx2gene_fixed.tsv` is written to the
out-dir; the KEGG intermediates (`KEGG_6h_vs_24h_Shared.txt` read back,
`…_Shared_with_core_symbols.txt`, `…_long_format_SYMBOLS.txt`) are read from
and written to `GSEA_results/`, where `compare_times()` writes the KEGG tables.

**Fixed — tx2gene header read as data.** `tx2gene.tsv` and
`tx2gene_fixed.tsv` are written with a header but were read back with
`col_names = c(...)`, which turned the header into a data row. They are now
read with their header.

**Fixed — two places where the original stops** (B. Borges, 21 Dec 2026). Both
are in `Integrated_Bulk_v3_6_24h.R` as received (`:1896-1913`, `:2055-2177`)
and only ran interactively, out of order.

- The first two lncRNA volcano calls ran before `make_volcano()` was defined
  and passed `xlim_range`, which the definition does not take. They are
  removed. The same two volcanoes are drawn after the definition, to the same
  file names, so no output is lost.
- The KEGG symbol step ran on `KEGG_6h_vs_24h_Shared.txt` only; the "no shared"
  long format then selected `NES` and `p.adjust` from that Shared table, which
  has `NES_6h`/`NES_24h` and `p.adjust_6h`/`p.adjust_24h` instead.
  `KEGG_6h_vs_24h_Only6h_long_format_SYMBOLS.txt`, read by R05, R09, R14 and
  R24, was never written. The steps are now one function run on Shared,
  Only6h and Only24h, each keeping the original's columns (the Shared select
  for Shared, the "no shared" select for the other two). A single-gene
  `core_enrichment` or an empty table is read as character so `strsplit()`
  does not fail. New intermediates: `KEGG_6h_vs_24h_Only6h_with_core_symbols.txt`
  and `…_Only24h_with_core_symbols.txt`.

**Changed — one replicate numbering across every sheet.** Two incompatible
schemes were in `metadata/` at once, and `fastq_manifest.tsv` disagreed with
itself: its long-RNA rows used one, its small-RNA rows the other, which is also
the one in `longRNA_samples.tsv` and Seba's starter sheet. Because R04 keys its
sample labels on `condition + time + replicate` and R04b filters with
`--replicates`, "drop rep3" resolved to two disjoint sets of libraries.

The long-RNA block of `fastq_manifest.tsv` was confirmed authoritative
(B. Borges, 19 Oct 2026) and every other sheet renumbered to it. It is the only
scheme that pairs each control with its norepinephrine partner by consecutive
sample ID at both time points — 6 h: H1/H2, SQ1/SQ2, SQ5/SQ6, SQ13/SQ14;
24 h: SQ15/SQ16, H3/H4, SQ3/SQ4, SQ7/SQ8. The other breaks that pattern at
24 h.

So the excluded libraries are **`SQ5_ln`, `SQ6_ln`, `SQ3_ln` and `SQ4_ln`**,
and the Methods can name them. Full evidence in
[`OPEN_ISSUES.md`](OPEN_ISSUES.md) §8.1. `salmon_quant_alias` remains
`TO_CONFIRM`: nothing records whether the person who made the quant
directories used this numbering, so the mapping is a strong inference rather
than a document.

**Fixed 22 Dec 2026 (B. Borges): `ann_small` is now defined.** R02 joined
the DE results to `ann_small` (lines 1634-1638, 1741-1743, and the
`res6_full`/`res24_full` tables that become `NE_vs_Ctrl_*_mRNA_DE.txt`), but
nothing created it — the original (`Integrated_Bulk_v3_6_24h.R:1534`) used it
from an interactive session — so a clean run stopped before writing the mRNA
and lncRNA DE tables. It is now the gene-level annotation R02 already builds
from R01 (`ann_merged`): `gene_id`, `gene_name`, `gene_biotype`, `source`.
Tested on a synthetic annotation: the DE tables keep their column order
(`gene_name` 8th, `direction` 11th).


**Changed — transcript-to-gene from R01 (B. Borges, 22 Dec 2026).** The
original built `tx2gene` twice: from the StringTie `gene_id` of the merged GTF
(first block, `DESeq2_Multifactorial_Results/`), then "fixed" with
`ref_gene_id` from the same GTF (`_fixed/`, `_fixed2/`). `ref_gene_id` is set
only on reference transcripts, so novel isoforms of known genes stayed in
separate MSTRG genes. Every block now uses R01's `hisat2_6_24_tx2gene.csv`:
reference transcripts and novel isoforms go to the reference gene, novel genes
keep their StringTie gene, and `gene_source = excluded` rows (class codes e, s,
p, r; unstranded novel transcripts) are left out, so tximport drops them. The
`--gtf` option is replaced by `--tx2gene`; the merged GTF is no longer read.
Novel protein-coding genes from R01's `_novel_genes.csv` are added to
`ann_merged` as `novel_protein_coding`, outside the mRNA/lncRNA groups
(OPEN_ISSUES §8.7). Gene counts and DE results change on the re-run.

**Fixed — four places that stopped the stage in a headless run (22 Dec
2026).** Found on the first end-to-end test past the KEGG step: (1)
`mfuzz.plot()` opens an X11 window by default; the four calls now pass
`new.window = FALSE` (the plots are unchanged). (2) The per-cluster heatmap
loop now skips cluster/biotype sets with fewer than two genes, which
`pheatmap` cannot cluster. (3) Two interactive leftovers printed
`lnc_DE_ids` and `mrna_DE_ids` before they are defined; removed. (4)
`org.Rn.eg.db`, loaded for GSEA, masks `dplyr::select`; the two later
`select()` calls (`_fixed2` annotation) are qualified.

## R03 — `03_mirna_deseq2.R`

**Original:** `archive/raw_scripts_original/R_scripts/miRNAs_6_24.R` (1,560
lines).

**Changed — builds its own 3 v 3 matrices.** The original read
`miR.Counts_C{6,24}_NE{6,24}_3v3_new.csv`, made by hand from the miRge output,
and then re-selected columns by position (`[,6:13]`, `[,-3]`) under comments
naming H/SQ libraries. That code is replaced by `load_mirna_3v3()`:

- new `--smallrna-samples` option (default `metadata/smallRNA_samples.tsv`);
- keeps rows with `include_final_analysis == "yes"` (S. Urquiza, 2 Nov 2026:
  SQ5_mi, SQ6_mi, SQ3_mi, SQ4_mi excluded), requires 3 Control + 3 NE per time
  point, and selects columns from `miR.Counts_{6h,24h}_3v3.csv` by
  `sample_id`;
- names columns `<condition>_rep<replicate>` and writes the matrices under
  their original names plus `miRNA_3v3_sample_map.csv` to
  `<out>/miRNA_3v3_counts/`.

The comments at `miRNAs_6_24.R:45-50` named different 24 h columns; they are
superseded by the decision and removed with the positional code.

**Changed — the per-time-point DE runs at both time points.** The original
block (`miRNAs_6_24.R:473-600`) was edited by hand for 6 h only. It is now
`run_mirna_de_timepoint()`, looped over 6 h and 24 h, writing
`DE_miRNA_{All_with_status,Significant_only,Up,Down}_NE{6,24}.txt` to
`<out>/miRNA_DE_per_timepoint/`. The steps are unchanged: `+1`, `ComBat_seq`
with batch = replicate index, `DESeq(~condition)`, the ≥5-in-≥3 filter, status
at padj < 0.05 and |log2FC| ≥ 0.5.

**Changed — `vst()` → `varianceStabilizingTransformation()`** for the QC heatmap
and PCA. Rat miRBase has ~764 mature miRNAs, below `vst()`'s default `nsub =
1000`, so `vst()` stops. The DE itself does not use the transform.

**Changed:** the LRT and Mfuzz outputs and every re-read of the DE tables
(including the Mfuzz clusters read in the last section) are under `--out-dir`;
they had been written to and read from the working directory.

**Added — the IntaRNA miRNA lists.** `miRNAs_{UP,DOWN}_{6,24}hr.txt` were made by
hand and no script wrote them. R03 now writes them to
`<out>/miRNA_lists_for_IntaRNA/` from the per-time-point DE tables (default) or
the miRWalk export lists (`--mirna-list-source mirwalk_export`). IDs joined
with `/` are split into single miRBase IDs; each bare suffix gets the first
name's prefix back (`rno-miR-103-1-5p/103-2-5p/107-5p` gives
`rno-miR-103-2-5p` and `rno-miR-107-5p`, not `103-2-5p` and `107-5p`; fixed
22 Dec 2026, `OPEN_ISSUES.md` §6.4). Both rules are compared with the
miRNAs in the supplied miRWalk outputs in
`miRNA_lists_vs_miRWalk_history.tsv`. `OPEN_ISSUES.md` §6.3.

**Changed — no ComBat_seq, no `+1`; pairing in the design** (B. Borges,
22 Dec 2026; closes `OPEN_ISSUES.md` §5.4). The per-time-point DE added 1 to
every count, ran `ComBat_seq` with batch = replicate and then fitted
`~ condition` on the corrected counts; the LRT/Mfuzz section did the same
across both time points. DESeq2 does not know the counts were adjusted, so its
standard errors ignore the batch fit, and with one Control and one NE per batch
that inflates significance. DESeq2 needs no pseudocount. Now:

- per time point: `~ pair + condition` on the raw counts, where `pair` is the
  matched Control/NE pair of a replicate (consecutive sample IDs, one NRVM
  isolation; §8.1);
- LRT: full `~ time + time:pair + time:treatment`, reduced
  `~ time + time:pair + treatment`, pairs nested in time because whether a 6 h
  and a 24 h pair share an isolation is not recorded (the DESeq2 vignette's
  "individuals nested within groups" design). The Mfuzz input is the blind VST
  of these raw counts.

**This changes the miRNA DE results**: the `DE_miRNA_*_NE{6,24}.txt` tables,
the IntaRNA miRNA lists built from them, the LRT table and the Mfuzz clusters,
and every downstream stage that reads them (R09, R14, R21, R24, the bash 12/16
IntaRNA queries).

**Changed — one sample table from the sheet** (B. Borges, 22 Dec 2026). The
12 labels and the treatment/time layout were written out by position in three
more places, and the H/SQ batch of the exploratory "efecto batch" PCA was
positional too: `"H","SQ","SQ"` per group, right at 6 h but wrong at 24 h,
where replicate 2 (H3_mi, H4_mi) is the H pair and replicate 1 (SQ15_mi,
SQ16_mi) is SQ. All models now take their colData from `mirna_coldata`, built
once from the sheet and written to `miRNA_3v3_counts/miRNA_sample_table.csv`;
H/SQ comes from the sample-ID prefix. That PCA's title no longer says "batch
corrected" (a VST does not remove batch).

**Changed — fixed input path, out-dir default, rounding** (B. Borges, 22 Dec
2026). The count matrices are read from
`<in-dir>/11_mirge3_output/miR.Counts_<tp>_3v3.csv` (no recursive search).
`--out-dir` defaults to `<in-dir>/R03_mirna_deseq2`. miRge writes counts as
floats; they are now rounded, with a warning if any is not a whole number,
instead of truncated by `storage.mode <- "integer"`.

**Fixed — two places where the original stops** (B. Borges, 22 Dec 2026),
found by running R03 end to end on synthetic counts in R 4.6.2 /
Bioconductor 3.24:

- `mfuzz.plot()` was passed `xlab` and `ylab`, which it does not take
  (Mfuzz 2.74), and it opened an X11 window by default, which fails without a
  display. Both calls now pass `new.window = FALSE` and no axis labels.
- The miRNA mega table read `miRNA_Mfuzz_clusters.csv` twice, first with
  `read.delim()` (tab-separated), which gives one unusable column and stops
  the `left_join()`. Only the `read.csv()` read is kept.

## R04 and R04b — the circRNA reconstruction

**Original: none.** Seven final scripts read four file families that **nothing
in any package produces**:

| File family | Read by |
|---|---|
| `raw_count_matrix_all_{6,24}.txt` | R06, R20 |
| `0{6,7}_circRNA_sequences_de{6,24}_DE_complete_table.txt` | R13, R20, R21, R22 |
| `circRNA_{UP,DOWN}_{6,24}h_all_records.fa` | bash 16 |
| `12_STRICT_DE_coherent_circRNA_triplets.csv` | R23, R24 |

The last one turned out **not** to be an orphan: it is output `12_` of the
cross-reference stage. Reordering so R22 runs before R23/R24 removed that gap
outright. The other three are rebuilt here from
`archive/final_package_v3_original/02_CIRCRNA_UPSTREAM_RAW_PROVENANCE/03_tool_comparation.Rmd`.

**Changed — split into two stages**, following the v3 merge plan's
recommendation rather than collapsing them, and the split is load-bearing:

- **R04 is deterministic** — parse both callers, reconcile coordinates, merge
  loci, emit an **unfiltered** BSJ count matrix and a locus annotation table.
- **R04b holds the contested parameters** as flags: `--bsj-min` (2),
  `--alpha` (0.05), `--lfc-cut` (0.5). (`--replicates` was removed on
  22 Dec 2026: the samples now come from the sheet through R04.)

The BSJ rule and the replicate set are decided (B. Borges, 14 Oct 2026;
confirmed by S. Urquiza, 2 Nov 2026), but DE stays re-runnable under the
historical values without re-parsing every caller output.

**Carried verbatim from the notebook:**

- the **asymmetric `+1` start-coordinate correction applied to CIRCexplorer
  only, not CIRIquant** (`03_tool_comparation.Rmd:16` vs `:23`) — a deliberate
  0-based/1-based reconciliation, not a bug;
- merge key `c("chr","Start","End")` and the `software` tags
  `circexp3_and_ciriquant` / `circexp3` / `ciriquant`;
- the recorded locus counts — intersection 46,302, CIRCexplorer-only 3,419,
  CIRIquant-only 23,739 — reported next to the observed ones on every run
  (a warning until 22 Dec 2026; see below).

**Changed 22 Dec 2026 (B. Borges), R04:**

- **Kept libraries only.** R04 reads the sample sheet and parses only the
  `include_final_analysis = yes` samples; SQ3_ln, SQ4_ln, SQ5_ln and SQ6_ln
  are never read, so no locus in `all_circrnas.csv`, no count and no matrix
  column comes from them. Every kept sample must have both its stage 13 and
  its stage 14 file, or R04 stops before parsing (it used to skip a missing
  sample silently).
- **Fixed input paths:** `<in-dir>/13_circexplorer/<s>_circexplorer_results/
  <s>_CIRCRNA_circularRNA_known.txt` and `<in-dir>/14_ciriquant/<s>/<s>.gtf`.
  The fallback to CIRIquant's `.ciri` file is gone. R04 now has the `--in-dir`
  option the pipeline runner (`_run_r_analysis.sh`) already passed it, which
  it previously rejected; `--out-dir` defaults to
  `<in-dir>/R04_circRNA_annotation_merge`.
- **One count matrix per caller, never mixed.** The reconstruction had built
  one matrix per time point, taking for each locus and sample the larger of
  the CIRCexplorer2 and CIRIquant counts. No original does that: the
  historical analysis ran DESeq2 separately on each caller's counts
  (`01_circexp3.Rmd`, `02_ciriquant.Rmd`) and merged the DE results
  afterwards (`03_tool_comparation.Rmd:71-98`). Mixing is also unsound: the
  callers count back-splice reads differently, so a row could switch between
  measurements from sample to sample, and the per-sample maximum inflates
  counts most where the callers disagree. R04 now writes
  `bsj_count_matrix_unfiltered_{circexplorer,ciriquant}_{6,24}.txt`; R04b
  runs DESeq2 per caller. Within one caller, a locus listed on more than one
  row for a sample keeps the maximum (same reads), not the sum.
- **New output `circRNA_sample_table.csv`:** matrix label (`c6_1` ...),
  sample_id, condition, treatment, time and replicate, built from the sheet,
  so R04b builds its design from the sheet rather than decoding labels.
  Every kept sample gets a matrix column even with no calls.
- **CIRIquant `bsj` parsing anchored** to the attribute name, so `rnaser_bsj`
  cannot be read instead; records with no count are dropped before the
  per-sample maximum (which used to give `-Inf`).
- The startup message no longer claims ComBat_seq is applied in R04b. The
  recorded historical locus counts are reported for comparison, no longer as
  a warning: the historical run's sample set is not documented, and with the
  12 kept libraries they are not expected to match.

**Changed:** R04b emits **raw** counts, not the normalised matrix the notebook
writes, because the consumers want `raw_count_matrix_all_*`.

**Changed 22 Dec 2026 (B. Borges), R04b — rebuilt:**

- **DESeq2 per caller.** For each time point R04b runs DESeq2 separately on
  the CIRCexplorer2 and the CIRIquant counts (`circRNA_DE_<caller>_<tp>.txt`),
  as `01_circexp3.Rmd` and `02_ciriquant.Rmd` did, then combines them with a
  fixed priority: the CIRCexplorer2 result where it has a p value, otherwise
  the CIRIquant result (`03_tool_comparation.Rmd:91-98`; column `de_source`).
  The priority never depends on which p value is smaller.
  `raw_count_matrix_all_<tp>.txt` holds, for each locus, the counts of the
  caller its result came from. (The notebook's combined count table preferred
  CIRIquant, `03_tool_comparation.Rmd:290-305`, and its `n24_*` columns fall
  back to `c24_*` values by a copy-paste slip; neither is reproduced.)
- **Design `~ condition`, unpaired** (NE vs Control), as R02 uses for the same
  12 libraries (B. Borges, 22 Dec 2026; `OPEN_ISSUES.md` §7.5). The colData
  comes from R04's `circRNA_sample_table.csv`, not from column names, and
  `--replicates` is gone.
- **CIRIquant's fractional counts are rounded**, not truncated, and the
  number rounded is logged.
- **Size factors:** DESeq2's default; when every locus has a zero in some
  sample (common for back-splice counts) it cannot be computed, and DESeq2's
  sparse-data estimator `poscounts` is used instead. The choice is logged
  per caller and time point and written to `README_RECONSTRUCTION.txt`.
- **IntaRNA target sequences from exon structure.** CIRI-AS 1.2 writes no
  sequences: its `<prefix>.list` gives one row per cirexon (checked against
  the bioconda package source). The previous R04b searched for a "seq"
  column, did not read `<prefix>.list` at all, and so could never write the
  FASTAs. Now each Up/Down circRNA's spliced sequence is taken from the
  genome: CIRI-AS cirexons where CIRI-AS reconstructed the whole circle (first
  exon at the circle's start, last at its end; the sample with the most
  junction reads), otherwise the CIRCexplorer2 annotation (R04's new
  `circRNA_exons_circexplorer.tsv`), reverse-complemented on the minus
  strand. A circRNA with neither is left out of the FASTA and listed in
  `circRNA_<dir>_<tp>_sequence_source.tsv`. The intronic genomic span is
  never used. Decision: B. Borges, 22 Dec 2026.
- **FASTA headers in the composite format R21 parses**
  (`<tp>|<UP/DOWN>|<chr>_<start>_<end>|<chr>_<start>_<end>_<host>|<length>`),
  checked with R21's own parser. The DE tables gain `strand`, `de_source`,
  `regulations`, `circRNA_ID2`, `length`, `circRNA_id_AS`,
  `sequence_source` and `source_sample`.
- **Fixed inputs, all checked first:** R04's outputs, each kept sample's
  `15_ciri_as/AS_results/<s>.ASout.list`, and the genome (`--genome-fasta`,
  default `$GENOME_FASTA`, else the stage 00 assembly). R04b now accepts the
  `--in-dir` the pipeline runner passes; `--out-dir` defaults to
  `<in-dir>/R04b_circRNA_de_temporal`. The `_LOCI_ONLY.tsv` fallback is gone.

**Changed:** `circRNA_sequences_de{6,24}_2.fa` are written by the notebook with
`write.table(sep="\t", col.names=TRUE)` and read back with
`read.table(header=TRUE)` — they are **TSVs with a `.fa` extension**. The
behaviour is kept; the outputs are named `.tsv`.

**Manuscript — two contradictions this stage exposes.**

- **BSJ threshold.** The Methods say "only circRNAs with **at least two** BSJ
  counts were carried forward". The code is `readNumber > 2`
  (`01_circexp3.Rmd:91`, `02_ciriquant.Rmd:85`) — i.e. **at least three**.
  These give different inventories, so Figure 2B's 8,736 loci and every
  circRNA count in Figures 3 and S3 move with it. **Decided: ≥ 2, the
  Methods rule** (B. Borges, 14 Oct 2026; S. Urquiza, 2 Nov 2026).
  `--bsj-min` defaults to 2 and logs the choice; `--bsj-min 3` reproduces the
  notebooks.
- **ComBat_seq.** The Methods do not mention it. The historical notebooks apply
  it before DE (`01_circexp3.Rmd:132`, `:219`); the final volcano script does
  not. **Removed (S. Urquiza, 2 Nov 2026: not part of the final circRNA DE).**
  The `--use-combat` option, the `sva` branch and its report line are gone from
  R04b; the historical route survives only in the archived notebooks.

## R05 — `05_tf_kegg_integration.R`

**Original:**
`archive/final_package_v3_original/01_FINAL_FIGURE_AND_ANALYSIS_SCRIPTS/script_final_depurado_TF_KEGG.R`
(1,300 lines, three stages in one file).

**Changed:** CLI and path handling; the three stages take explicit inputs
instead of relying on objects left in the session. The GRN rules (TFLink,
expressed > 0 in at least one replicate, mean normalised count > 10) are
carried unchanged and agree with the Methods.

**Changed — inputs resolved by `find_input()`.** The original read 39 bare
filenames from the working directory; each now goes through `in_file()`, which
searches `--in-dir`, the working directory and `data/external/`.
`pathways_selected_for_TF.csv` is read from where this stage's first part
writes it.

The three Cytoscape GRN edge exports arrived from S. Urquiza on 2 Nov 2026 and
are in `data/external/`. `TFLink_Rattus_norvegicus_interactions_All_simpleFormat_v1.0.tsv`
is committed with them as provenance; no stage reads it, because the GRN exports
already carry the TFLink columns.

## R06 — `06_transcriptome_overview.R`

**Original:** `.../26_transcriptome_overview_with_circRNA.R`.

**Changed:** reads the frozen metadata tables through `read_frozen()` by
default. Produces **Figure 2B**, which reproduces the published panel exactly
(see R01).

## R07 — `07_lncRNA_characterization_gtf.R`

**Original:** `.../15_lncRNA_characterization_from_GTF.R`.

**Changed — panel letters.** The script named all three outputs `SuppFig2A_*`.
The published Figure S2 is **A** exon-count distribution, **B** isoform
complexity, **C** transcript length, so they are now `FigureS2A_`,
`FigureS2B_`, `FigureS2C_`.

**Noted:** the script infers novelty from the `^MSTRG` / `^ENSRNOG` prefixes,
and its own summary carries a caveat worth reusing in the manuscript — because
this is a transcriptome reconstruction framework, novel MSTRG entries are best
described conservatively as novel reconstructed lncRNA loci rather than
definitively novel lncRNA genes, unless orthogonal evidence supports
locus-level novelty.

## R08 — `08_feelnc_panels.R`

**Original:** `archive/raw_scripts_original/R_scripts/14_FEELnc_supplement_panels.R`,
with the equivalent block at `script_miRNA_mRNA_6_24.R:438+`.

**Changed:** CLI and path handling. The `isBest == 1` filter is kept and
documented as a no-op on this input (see R01).

## R09 — `09_de_counts_heatmaps_gba.R`

**Original:**
`.../35_FINAL_missing_figures_miRNA_heatmap_DE_GBA.R`.

**Changed — the curated KEGG allowlist moved out of the code.** It was an
inline `tribble` at `35_:30+`, silently duplicated against
`01C3_selected_KEGG_allowlist_used.csv` written by `32f_`. It is now
`metadata/curated_kegg_allowlist.tsv`, and both this stage and R24 read the
same copy.

Produces **Figures 3A, 3C miRNA, 5A and S4A**.

## R10 — `10_figure3B_temporal_programs.R`

**Original:** `.../36b_Figure3_panelB_DOWN_bottom_UP_top.R`.

**Changed:** the `/mnt/data` input path at `36b_:30` removed. Stacked-bar
ordering (DOWN at the base, UP on top, white in-bar counts) is kept — both
`36b_` and `39e_` insist on it, so it lives in `lib/plotting.R` now.

**Manuscript — the published panel is stale.** For lncRNA only, Figure 3B
disagrees with both the Results text and Figure S3C, which agree with each
other:

| lncRNA program | Results text | Figure S3C (derived) | Figure 3B (published) |
|---|---|---|---|
| Early | 148 (62 up, 86 down) | 148 (62, 86) | **145 (61, 84)** |
| Sustained | 258 (86 up, 172 down) | 258 (86, 172) | **275 (95, 180)** |
| Late | 336 (109 up, 227 down) | 336 (109, 227) | **328 (104, 224)** |

Summing the annotated and novel matrices of Figure S3C gives
Early = (47+15) up, (70+16) down; Sustained = (66+20), (128+44);
Late = (92+17), (163+64) — every number matching the Results text. mRNA, miRNA
and circRNA reconcile across Figure 3A, 3B, S3C and the text. **It is the
figure that is wrong**, and regenerating it with this stage fixes it.

## R11, R12 — Figure 3C mRNA and lncRNA heatmaps

**Originals:** `.../05_Figure3_mRNA_programs.R` and
`.../37c_lncRNA_temporal_heatmaps_annotated_novel_MSTRG_FIXED.R`.

**Changed:** CLI and path handling. `37c_`'s reclassification of MSTRG-prefixed
entries as novel is kept.

## R13 — `13_figure3C_circRNA_heatmap.R` — NEW

**Original: none.** No standalone script for this panel existed in any package;
it was flagged `FIG3C_CIRC` as open in the v3 audit.

Written to follow its sibling panels: classifies loci as Early, Sustained, Late
or Reversal from the two state-specific DE tables, draws the heatmap, and
writes the per-phase locus lists R21 reads. **Its output has never been
compared against the manuscript figure.**

## R14 — `14_mirna_mRNA_integration.R`

**Original:** `.../script_miRNA_mRNA_6_24.R`.

**Changed:** CLI and path handling; emits the miRNA FASTAs that bash 12 and 16
consume.

Step 8 (B. Borges, 22 Dec 2026):

- **Fixed input paths**, no basename search: R02's
  `DESeq2_Multifactorial_Results_fixed/` (mRNA DE), `..._fixed2/` (phase lists,
  `OPEN_ISSUES.md` §8.0), `GSEA_results/` (KEGG); R03's
  `miRNA_DE_per_timepoint/` and `miRNA_lists_for_IntaRNA/`; `mature.fa` and the
  miRWalk tables from `--external-dir` (default `$SUZ_EXTERNAL_DIR`, else
  `data/external/`). `--out-dir` defaults to `<in-dir>/R14_mirna_mRNA_integration`,
  where bash 12 and 16 read the FASTAs.
- **The mRNA DE table is read by column name** (`log2FoldChange`, `padj`,
  `gene_name`, `direction`). The original read it headerless and took columns
  X3, X7, X8 and X11; on R02's current table these are the same four columns,
  but the header row was read as a data row.
- **Missing inputs stop the run.** The original skipped any combination with a
  missing file, and the phase lists were optional (targets became
  "Unclassified"). The one exception is the known gap: the three 6 h miRNA-Up
  miRWalk tables (§6.2), whose combination is skipped and logged.
- **miRNA FASTAs:** each list reports listed/matched/missing counts (also in
  `miRNA_FASTA_match_summary.tsv`), and a listed miRNA with no `mature.fa`
  sequence stops the run. The original silently dropped non-`rno-` IDs and
  unmatched ones (written only to `*_not_found.csv`).
- **The FEELnc / Supp Fig 3A block was removed.** It duplicated R08 (same
  FEELnc table, same `isBest` filter, the same 11 hard-coded candidate IDs);
  R14's copy counted rows, R08 counts unique lncRNA genes. The hard-coded
  `MSTRG.*` IDs stay in R08 for step 10.
- Help text said "R13".
- Deferred to step 10: Source Sans 3, no bold, Spanish axis labels, and the
  hard-coded `dpi_png <- 600` that overrides `--dpi`.

`data/external/` holds `mature.fa` and 9 of the 12 miRWalk files; the three
6 h-Up files are missing, so that combination is skipped. The four
`miRNAs_{UP,DOWN}_{6,24}hr.txt` lists it reads are now written by R03
(`OPEN_ISSUES.md` §6.3). The miRWalk settings (score ≥ 0.95,
3'UTR/5'UTR/CDS, miRDB support) agree with the Methods.

Produces **Figures 5B-C**.

## R15 — `15_lncRNA_hubs.R`

**Original:** `.../06_Figure4_refine_heatmap_hubs.R`.

**Changed — this is no longer a figure.** The v3 audit map listed a top
lncRNA-hubs panel as Figure S4C. The published Figure S4 has **only one
panel**, the curated KEGG representation (R09). The hub rankings live in
Supplementary Table S5D instead, so this stage produces tables.

## R16 — `16_volcanoes_lncRNA.R`

**Original:** `.../07_Figure4_clean_volcanoes.R`.

**Changed:** CLI and path handling only.

**Manuscript:** the Methods require lncRNAs to pass adjusted p < 0.05 **and
|log2FC| ≥ 0.5**. The script sets `absfc_cutoff <- 0` — significance on padj
alone. This stage is **left as ported**, because it produces a published panel
and changing the threshold would change the figure. Figure S3's legend says the
dashed lines mark "the thresholds used for classification", so the panel and
the Methods should be made to agree one way or the other. **Unresolved.**

## R17 — `17_volcanoes_mRNA_miRNA.R` — NEW

**Original: none** as a standalone script. The plotting code was embedded in
`Integrated_Bulk_v3_6_24h.R` and `miRNAs_6_24.R` and was never isolated;
flagged `S3_MRNA_MIRNA` as open in the v3 audit.

Applies the class-specific Methods thresholds: `--lfc-cut-mrna 1`,
`--lfc-cut-mirna 0.5`, both with padj < 0.05. **Its output has never been
compared against the manuscript figure.**

## R18 — `18_directional_overlap.R`

**Original:**
`.../39e_lncRNA_directional_overlap_barplot_UP_top_DOWN_bottom_FINAL.R`.

**Changed:** extended from lncRNA only to mRNA, lncRNA and miRNA, because the
published Figure S3C has all of them. The circRNA panel of S3C comes from R22.

## R19 — `19_extract_lncRNA_for_intarna.R`

**Original:** `archive/raw_scripts_original/R_scripts/09_extract_lncRNA_candidates_for_IntaRNA.R`.

**Changed:** CLI and path handling. Writes the lncRNA target FASTAs bash 12
reads, so it must run before it.

Step 8 (B. Borges, 22 Dec 2026):

- **Fixed input paths**, no search (the original searched four folders, then
  recursively): R02's `DESeq2_Multifactorial_Results_fixed/` lncRNA DE tables,
  `..._fixed2/` phase lists (`OPEN_ISSUES.md` §8.0), `tx2gene_fixed.tsv`;
  stage 10 `quant.sf` of the kept libraries (from the sample sheet, by name);
  stage 08 `merged_transcripts.fasta` (the original hard-coded the historical
  `merged_annotated_rn8_CNE624_8_H.fa`). `--out-dir` defaults to
  `<in-dir>/R19_intarna_lncRNA_candidates`, where bash 12 reads.
- **Dominant isoform per gene and time point** instead of the transcript R02's
  de-duplication happened to keep (`OPEN_ISSUES.md` §6.5). The candidate table
  gains `n_isoforms`, `isoform_mean_TPM` and `isoform_TPM_share`; the phase
  lists' `transcript_id` / `transcript_biotype` are no longer used, and
  `lncRNA_gene_to_transcript_map_from_classes.csv` is no longer written.
- **Novel lncRNAs were labelled "annotated".** They are listed in both
  `*_lncRNA.csv` and `*_novel_lncRNA.csv`; the original set `source` from the
  file name and kept the first (annotated) copy. `source` now comes from the
  files' own column. Affected FASTA headers, candidate tables, summaries and the
  PRIORITY table, not the sequences.
- **No silent drops:** a DE lncRNA with no transcript, or a transcript with no
  sequence, stops the run (the original excluded them with a message). The
  regex fallback that searched whole FASTA headers was removed: exact ID only.
- Removed a stray `colnames(lnc_de)`; help text said "R18".

## R20 — `20_circRNA_volcanoes.R`

**Original:** `.../25_recreate_circRNA_volcanoes_with_all_NS.R`.

**Changed:** CLI and path handling. Thresholds kept: nominal p < 0.05 and
|log2FC| ≥ 0.5 (`:26-27`), which agree with the Methods.

**Noted:** this is a **nominal** p value, not an FDR. circRNA differential
expression is exploratory throughout — the phase-aware script says so
explicitly — and Figure 3C circRNA and Figure S3A-B circRNA should be described
that way.

Step 9 (B. Borges, 22 Dec 2026):

- **No DESeq2 in R20.** The original re-ran pairwise DESeq2 on
  `raw_count_matrix_all_{6,24}.txt`. In the reconstruction those rows come from
  two callers, so the size factors mixed CIRCexplorer2 and CIRIquant counts, and
  the p values differed from R04b's, which Figure 3C, the IntaRNA FASTAs and
  the triplets use. R20 now plots R04b's `06_`/`07_circRNA_sequences_de*_DE_complete_table.txt`,
  which hold every tested locus (`OPEN_ISSUES.md` §7.5). Its README no longer
  says those tables hold only selected circRNAs (true of the historical files,
  not of R04b's).
- **Nominal status taken from R04b** (`status`, set by R04b's `--alpha` and
  `--lfc-cut`) instead of being recomputed with fixed values.
- **FDR audit plots kept, with a caveat** in the subtitle and README: `padj`
  comes from two per-caller Benjamini-Hochberg corrections merged into one table.
- Fixed input paths under `<in-dir>/R04b_circRNA_de_temporal/` (the original
  searched `--in-dir` recursively and skipped a missing annotation silently);
  `--out-dir` defaults to `<in-dir>/R20_circRNA_volcanoes`; help text said "R19".
- Deferred to step 10: Source Sans 3, no bold, hard-coded `png_dpi <- 600`.

## R21 — `21_ceRNA_coherent_pairs_triplets.R`

**Original:**
`.../12_ceRNA_coherent_pairs_and_triplets_ALL_RECORDS_FINAL.R` (982 lines).

**Changed:** the same hard-coded `base_dir` appeared three times (`:8`, `:21`,
`:28`); all removed. Reads the eight `Interact_*.csv` files from bash 12 and
16.

**Changed:** `read_miRWalk_targets()` also lists `data/external/`, and its column
candidates include `mirnaid` and `genesymbol`, the headers of the supplied
miRWalk CSVs. Before this it fell back to `refseqid` as the gene column.

**Manuscript — "no additional interaction tiers were used".** The Methods say
"Only interactions with MFE ≤ −83.7 kJ/mol (−20 kcal/mol) were retained; no
additional interaction tiers were used." The script defines three —
`energy_high -20`, `energy_moderate -15`, `energy_exploratory -10` — and sets
`minimum_pair_energy <- energy_exploratory`, so intermediate outputs retain
pairs down to −10.

The **final** networks do use −20
(`HIGH_CONFIDENCE_ceRNA_triplets_E_le_minus20.csv`, and the MFE20 naming
through R24/R25), so the figures match the Methods; the sentence is just not
literally true of the script. The tiers are retained because they produce audit
output. Either soften the sentence or state that the tiers exist only as
intermediate audit output.

Step 9 (B. Borges, 22 Dec 2026):

- **Fixed input paths**, no recursive search (the original listed every file
  under `--in-dir` and took the first basename match, so the `_fixed` and
  `_fixed2` copies of the mRNA phase lists were picked arbitrarily). Phase
  lists from `_fixed2` (`OPEN_ISSUES.md` §8.0), DE tables from `_fixed`; the
  eight IntaRNA outputs by name from `12_intarna_interactions/` and
  `16_intarna_circrna/`; R19, R04b, R03 tables; R13's circRNA phase lists
  (`--circ-phase-dir`, default `<in-dir>/R13_figure3C_circRNA_heatmap`); the
  miRWalk tables from `--external-dir`. A missing input stops the run, except
  the three UP6 miRWalk tables (§6.2), which are logged.
- **Fallbacks removed:** the lncRNA map rebuilt from the phase files when R19's
  table was missing (it carried the novel-labelled-"annotated" bug), and the
  misnamed `06_circRNA_sequences_de24_...` file.
- **circRNA phases from R13 only.** Without phase files, the original inferred
  circRNA phases from `padj`, while circRNA DE is defined on the nominal p, so
  nearly every locus would be "Unassigned"; that fallback is removed. The path
  that reads phase files had never worked: joining them duplicated
  `circ_locus` and the next `group_by()` failed. Fixed (join on the key and
  phase only).
- **lncRNA IntaRNA IDs:** the transcript ID is the first word of `id1`; time
  point and direction come from the file name, the rest from R19's table. The
  original split `id1` on `|`, which with R19's spaced headers would have set
  the time point to `" timepoint=6h"` if IntaRNA keeps the full header.
- miRNA DE read by its `miRNA_id` column (the original found it only as the
  first column); miRWalk time point and direction set from a fixed file list,
  not parsed from the name. `--out-dir` defaults to
  `<in-dir>/R21_ceRNA_coherent_pairs`; help text said "R20".
- Deferred to step 10: the two summary figures (bold, font, hard-coded dpi 400).

## R22 — `22_circRNA_cross_reference.R`

**Original:**
`archive/circrna_addendum_v1_original/scripts/24_FINAL_circRNA_lncRNA_miRNA_mRNA_cross_reference.R`
(894 lines).

**Changed — moved earlier in the order.** Its output `12_` is
`12_STRICT_DE_coherent_circRNA_triplets.csv`, which R23 and R24 read. In the
original ordering those two ran first and the file looked like an orphan
external input. Running R22 before them removes the gap.

**Changed:** maps mRNA IDs to symbols through the frozen `meta_ann` table.

**Changed:** the miRWalk search adds `data/external/`, and `read_mirwalk()`
accepts `mirnaid` as the miRNA column; with the supplied files it had returned
no rows.

Produces the **Figure S3C circRNA** panel and the cross-ncRNA modules.

## R23 — `23_ceRNA_phase_aware_plots.R`

**Original:** `.../31_phase_aware_ceRNA_coherence_plots.R`.

**Changed — this is Figure S5A, not Figure 6A.** The v3 audit map had Figure 6
and Figure S5 transposed. The published figures are:

| | Published v14 |
|---|---|
| **Figure 6A** | integrated **UP-DOWN-UP** network (Sustained + Late), 197 triplets |
| **Figure 6B** | integrated **DOWN-UP-DOWN** network (Early + Sustained + Late), 2,396 triplets |
| **Figure S5A** | phase-aware median log2FC trajectories with IQR |
| **Figure S5B-F** | the five phase-specific networks |

The output was named `Figure6A_phase_timepoint_ceRNA_coherence_RECOMMENDED.pdf`
and is now `FigureS5A_phase_timepoint_ceRNA_coherence`.
`metadata/figure_script_map.tsv` was rewritten from the v14 legends rather than
the audit map, which predates the final figures — **13 panels were remapped.**

## R24 — `24_ceRNA_cytoscape_export.R`

**Original:** `.../32f_export_ceRNA_cytoscape_TF11_curatedKEGG_MFE20.R`
(1,163 lines).

**Changed — an explicit `ALL_MFE20` pair.** R25 looks for
`ALL_MFE20_{nodes,edges}.csv`, but this script wrote `<module>_{nodes,edges}.csv`
— the two only ever met if a module happened to be named `ALL`. The stage now
emits an explicit `ALL_MFE20_nodes.csv` / `ALL_MFE20_edges.csv` pair alongside
the per-module tables.

**Changed:** reads the curated KEGG allowlist from `metadata/` rather than
rebuilding it. The Windows MAX_PATH guard from `32f_:28-31` moved into
`lib/io.R`, where every stage gets it.

Produces the node/edge tables behind **Figures 6A-B and S5B-F**.

## R25 — `25_cytoscape_key_validation.R`

**Original:** `.../33_validate_fix_cytoscape_import_keys.R`.

**Changed:** takes the `ALL_MFE20` pair as a CLI argument instead of assuming
its filename. Writes `*_CYTOSCAPE_SAFE.tsv`,
`ALL_MFE20_edges_MINIMAL.tsv` and an ID-match report.

## R26 — `26_results_report.R`

**Original:** `archive/raw_scripts_original/R_scripts/MASTER_results_report_builder_v3_8_1.R`
(1,512 lines) — the only script in the corpus that already took command-line
arguments. Its `commandArgs` pattern and its column resolver became the house
style for all 27 stages.

**Changed:** CLI lifted to optparse; the column resolver generalised into
`choose_col()` in `lib/io.R`.

**Changed — report root.** `PROJECT_ROOT` and `REPORT_DIR` were taken from the
first two positional arguments. Under the runner the first is `--in-dir`, so
the root was the literal string. They now come from `--in-dir` and `--out-dir`.

**Added — manuscript checkpoints** (S. Urquiza, 2 Nov 2026). New
`--checkpoints` option, default `metadata/manuscript_checkpoints.tsv`: 61 rows
in his five groups (inventory; mRNA/lncRNA/miRNA/circRNA DE counts at 6 h and
24 h; Early/Sustained/Late; curated KEGG/TF; ceRNA triplets). Each row names a
source table by basename, a filter and a reduction (`nrow`, `sum:<col>`,
`n_distinct:<col>`). R26 writes `checkpoints_vs_manuscript.tsv` with the rerun
value, the manuscript value and the difference. Manuscript values are filled
only where the repository already records them (Figure 2B/2C, the lncRNA
Results text, Figure 6A-B); the rest are blank for the authors to fill.

**Not changed:** `is_valid_gene_label()` is called but defined nowhere, here or
in the original, so the report stops at `report_cross_layer()`. The checkpoint
table is written before that. `OPEN_ISSUES.md` §15.12.

---

# Part 4 — the full Methods-versus-scripts list

Everything from Parts 2 and 3 in one table, so the Methods can be revised in
one pass. "Follows" is what this repository does.

| # | Stage | Methods say | Scripts do | Follows | State |
|---|---|---|---|---|---|
| 1 | 00 | `Rattus_norvegicus.mRatBN7.2.115.gtf` | `GRCr8.114.gtf` (`:293`, `:300`, `CIRI_2_run_all_seba.sh:6`) | `GRCr8.${RELEASE}.gtf` | the Methods filename is impossible; fix the text |
| 2 | 00 | release 115 implied | every executed command is 114 | **115**, by decision | settled (S. Urquiza, 2 Nov 2026): everything is re-run at 115. 114, 115 and 116 are all GRCr8 and all selectable |
| 3 | 00 | `GRCr8.dna.primary_assembly` | agrees (`:46` marks toplevel `NO USAR`) | primary assembly, `1..20 X Y MT` | **the Methods were right**; this repository was wrong and is fixed |
| 4 | 06 | guided assembly, no parameters | `--conservative`, sometimes `-f 0.05 -m 200 -t -s 3.0` (rn7-era only) | plain guided; `STRINGTIE_EXTRA` to add | the GRCr8 invocation was never recorded |
| 5 | 09 | `--window=200 --maxwindow=100000` | `--window=1000 --maxwindow=100000` (`:300`) | 1 kb | the Methods are wrong; fix the text |
| 6 | 09 | three modules, `--monoex=1` | agrees | as recorded | OK |
| 7 | 10 | decoy/gentrome index | agrees (`:232-235`) | gentrome, `--decoys`, `-k 31` | **the Methods were right**; this repository was wrong and is fixed |
| 8 | 11 | "(`-lib` and `-rat`)" | `-lib … -on rat -db mirbase` | the real flags | minor; fix the flag names |
| 9 | 13 | "CIRCexplorer3 v1.0.0" | CLEAR (= CIRCexplorer3) driving `CIRCexplorer2 parse`/`annotate` | the same thing | **the Methods are right**; only "v1.0.0" is invented and the CLEAR citation is missing |
| 10 | 13-15 | circRNA reference "Ensembl rat **rn7**" | every path is rn8/GRCr8 | GRCr8 | the Methods are wrong; fix the text |
| 11 | 15 | reconstruction implied for the analysis as a whole | `for m in {13..16}` — SQ13-SQ16 only | all samples (`--only` restricts) | decided: CIRI-AS on all samples (S. Urquiza, 2 Nov 2026) |
| 12 | 04b | "at least two BSJ counts" | `readNumber > 2` — at least three | 2, via `--bsj-min` | decided: ≥ 2 (B. Borges, 14 Oct; S. Urquiza, 2 Nov 2026) |
| 13 | 04b | ComBat_seq not mentioned | notebooks yes, final script no | not used; option removed | decided: archive only (S. Urquiza, 2 Nov 2026) |
| 14 | 16, 21 | IntaRNA `--mode=M --outMode=C`, MFE ≤ −20 | agrees | as recorded | OK |
| 15 | 21 | "no additional interaction tiers were used" | three tiers, floor at −10 | tiers kept as audit output; finals at −20 | soften the sentence |
| 16 | 16 | lncRNA: padj < 0.05 **and \|log2FC\| ≥ 0.5** | `absfc_cutoff <- 0` | padj < 0.05 and \|log2FC\| ≥ 0.5 (`--lfc-cut`) | decided (S. Urquiza, 2 Nov 2026) |
| 17 | 20 | circRNA: nominal p < 0.05, \|log2FC\| ≥ 0.5 | agrees (`:26-27`) | as recorded | OK |
| 18 | 02 | mRNA: padj < 0.05, \|log2FC\| ≥ 1 | agrees | as recorded | OK |
| 19 | 02 | Pearson, \|rho\| ≥ 0.8, p < 0.05, VST | agrees | as recorded | OK |
| 20 | all | N = 3 per condition | agrees — rep 1/2/4 everywhere | n = 3 | consistent; the excluded libraries are now named (SQ5_ln, SQ6_ln, SQ3_ln, SQ4_ln) |
| 21 | 10 | Salmon v1.10.3 | v1.10.3 (`:280`) | **2.14.0**, by decision | decided (B. Borges, 21 Dec 2026): latest release; the Methods must say 2.14.0 |

### Parameters the Methods omit

Not contradictions, but the Methods alone are not sufficient to reproduce
these. All are carried in the corresponding stage.

| Step | In the scripts, absent from the Methods |
|---|---|
| fastp | `-3`, the thread count; the CIRI2 branch adds `-b 140 -B 140 -l 140` |
| StringTie | `--conservative` and, in two early runs, `-f 0.05 -m 200 -t -s 3.0` (`:107`, `:109`) |
| FEELnc codpot | `--mode=intergenic`, `-b transcript_status=KNOWN` (`:195`, `:205`, `:217`, `:225`) |
| Salmon index | `-k 31` |
| BWA-MEM | `-t 20` alongside the documented `-T 19` |
| STAR | `--chimSegmentMin 10 --runThreadN 20` |

### Verified as matching, no action

fastp `-f 10 -F 10 -3 --cut_tail_mean_quality 28 -q 30` (`:66`); HISAT2
`--dta-cufflinks -S` (`:78-90`); Salmon quant `-l A --validateMappings`
(`:241-288`); StringTie guided then merge then gffcompare;
FEELnc maxwindow 100 000 (`:300`); miRge adapters
`AGATCGGAAGAGCACACGTCT` / `GTTCAGAGTTCTACAGTCCGACGATC`; miRWalk score ≥ 0.95
with 3'UTR/5'UTR/CDS and miRDB support; BWA-MEM `-T 19`
(`CIRI_2_run_all_seba.sh:98`); the GRN rules; all eight IntaRNA output names
against the `Interact_*.csv` glob; and every tool version in
`metadata/software_tool_inventory.tsv`.

### Manuscript-internal issues, not script-related

| # | Issue |
|---|---|
| 1 | **Figure 3B's lncRNA panel is stale** — see R10 above. Published 145/275/328; correct 148/258/336. |
| 2 | Figure 4's legend cites "Supplementary Tables 4-5" and Figure 5's "7-8", where the Results correctly cite S2/S3 and S5/S6. The Results text matches the workbook's actual sheet names; the legends need fixing. |
| 3 | "Supplementary Table 10" is cited; the workbook contains S1-S8. Should be S8 (`S8A_strict_triplets`). |
| 4 | Three Spanish editorial notes are still in the draft, plus the typo "Differential.expression" at the start of the Results. |
| 5 | `[FINAL GITHUB REPOSITORY URL]` ×2 and `[SEQUENCING ACCESSION(S)]` ×1 are unfilled. The repository URL is `https://github.com/integrativebioinformatics/suz-nrvm-hypertrophy2026`. |
| 6 | The v3 merge plan's final-validation item cites "Table 4", which does not exist in v14; assumed to mean S4 (lncRNA summary), which matches Figure 2C. **Confirm.** |

---

# Part 5 — conformance with the v3 handoff instructions

The 18 Aug 2026 `NE_NRVM_FINAL_repository_update_v3` package came with five
instruction documents, preserved under
`archive/final_package_v3_original/`. Item by item:

## `README_FIRST.md`

| Instruction | Status |
|---|---|
| Split final manuscript-aligned scripts from raw circRNA provenance | Done. `scripts/` is runnable; `archive/` is verbatim and on no runner's path. |
| "Raw circRNA provenance scripts … should be consolidated and parameterized rather than run unchanged" | Done. Bash 13-16 and R04/R04b. |
| Read the provenance audit before changing references, BSJ filters or DE logic | Done. All seven items are in `OPEN_ISSUES.md` §2, and each parameter is a CLI flag rather than an edit. |
| Do not duplicate the existing cross-reference script | Done, by a different route. The repository was rebuilt from zero, so there was nothing to preserve; it exists once, as R22. |
| Figures need not be pixel-identical | Done. See Part 6. |

## The seven audit discrepancies

All seven were independently re-verified against the code during the rebuild.
All seven hold.

| # | Discrepancy | Where it is now |
|---|---|---|
| 1 | Reference files vs the stated lock; "do not silently replace the historical paths" | Part 2 stage 00 and `OPEN_ISSUES.md` §3. Provenance paths untouched; the runnable stages take the reference as an argument. Escalated: the lock as written names a GTF that does not exist. |
| 2 | BSJ filter: prose ≥2 vs code `> 2` | Part 4 #12. **Blocking** — v14 commits to ≥2. |
| 3 | Historical DE: ComBat_seq + \|LFC\|>1 vs final nominal p + \|LFC\|≥0.5 | Part 4 #13. |
| 4 | Replicates: notebooks 4+4 vs final 3+3 | Largely resolved — see R02. Every v14 legend says N = 3 and the mRNA/lncRNA and miRNA analyses are 3v3 too; the notebooks are the outlier. Which library "rep3" was is still open. |
| 5 | CIRI-AS covers SQ13-SQ16 only | Part 2 stage 15. |
| 6 | CIRCexplorer3 in prose vs CIRCexplorer2 + CLEAR in code | **Resolved, not a discrepancy.** CLEAR IS CIRCexplorer3; CIRCexplorer2 is its dependency. Part 2 stage 13. |
| 7 | Final table lineage not explicit | R04 + R04b, labelled RECONSTRUCTED, asserting the recorded counts. |

## `handoff_summary.txt` — the five priorities

| # | Priority | Status |
|---|---|---|
| 1 | GRCr8/release-115 vs historical rn8/GRCr8.114 | Resolved as far as the evidence allows: 114 and 115 are both GRCr8, so this is an annotation-release gap, not an assembly conflict. The forward decision is 115. |
| 2 | BSJ threshold | Decided: ≥ 2 (B. Borges, 14 Oct; S. Urquiza, 2 Nov 2026). |
| 3 | circRNA DE provenance | Open. |
| 4 | 3 vs 4 replicates | Largely resolved; the manuscript says N = 3. |
| 5 | Final circRNA count/sequence table lineage | Reconstructed in R04 + R04b. |

## `repository_merge_plan.md`

**A. Compare/update rather than duplicate.** Followed in spirit. The rebuild
started from zero, so there was nothing to compare against — but the sound bash
stages 00-12 were carried over rather than rewritten, and each ported R stage
exists exactly once, diffable against its archived original.

**B. The seven recommended consolidated stages**, with the one deliberate
departure:

| v3 recommendation | This repository |
|---|---|
| `circRNA_01_circexplorer.sh` | `scripts/bash/13_circrna_circexplorer.sh` |
| `circRNA_02_ciriquant.sh` | `scripts/bash/14_circrna_ciriquant.sh` |
| `circRNA_03_ciri_as.sh` | `scripts/bash/15_circrna_ciri_as.sh` |
| `circRNA_04_annotation_merge.R` | `scripts/R/04_circRNA_annotation_merge.R` |
| `circRNA_05_final_DE_temporal.R` | `scripts/R/04b_circRNA_de_temporal.R` (temporal classification in R13) |
| `circRNA_06_intarna.sh` | `scripts/bash/16_circrna_intarna.sh` |
| the existing cross-reference script | `scripts/R/22_circRNA_cross_reference.R` |

**The departure is numbering only.** The circRNA stages are numbered into the
single global pipeline sequence rather than a separate `circRNA_0N_` series, so
`check_io_graph.R` can enforce one dependency order across all 27 R stages and
21 bash stages. The content of each follows the plan; only the filename prefix
differs, and this table is the crosswalk.

**One correction made in response to this check.** Stages 4 and 5 were
initially collapsed into a single `04_circRNA_merge_export.R`. They are now
split as the plan specifies — see R04/R04b for why the split is load-bearing
rather than cosmetic.

**C. Do not require pixel-identical figures.** Done; see Part 6.

**D. Final validation before freezing.**

| Item | Status |
|---|---|
| Reference version and checksum | Version resolved. **Checksums still `TO_FILL`** in `reference_manifest.tsv`. |
| BSJ threshold | Decided: ≥ 2. |
| circRNA sample inclusion | Largely resolved (N = 3); which library "rep3" was is open. |
| Whether ComBat_seq belongs in the final branch | Decided: no, archive only (circRNA). miRNA open, `OPEN_ISSUES.md` §5.4. |
| Final counts in Figures 2-3 and "Table 4" | Figure 2B **verified exactly**. Figure 3A/3C and S3C reconcile; **Figure 3B's lncRNA panel does not**. "Table 4" does not exist in v14 — see Part 4, manuscript issue 6. |
| IntaRNA filenames and MFE ≤ −20 filtering | Verified. One caveat: Part 4 #15. |

---

# Part 6 — what the pipeline does not reproduce

From `archive/final_package_v3_original/04_METADATA/manual_editing_provenance.tsv`.

**Affinity — multi-panel assembly.** Every multi-panel figure was composed and
cosmetically edited in Affinity. The pipeline guarantees the numerical content,
the selected features, and each source panel as its own PDF/PNG pair. It does
not guarantee the page composition, panel lettering, cropping, shared legends
or typography. The audit's own wording is the right standard: the analytical
scripts should be expected to reproduce the underlying source plots and data,
not necessarily the exact final page composition.

*To close this gap:* deposit the Affinity sources (`.afdesign`) or exported
SVG/PDF of the final compositions.

**Cytoscape v3.10.3 — network layouts.** Figures 6A-B and S5B-F are Cytoscape
renderings whose layout was adjusted by hand. The pipeline guarantees network
membership and every node and edge attribute, in import-safe tables: R24 writes
`ALL_MFE20_nodes.csv`, `ALL_MFE20_edges.csv`, the per-module tables, a
visual-style template and an export manifest; R25 writes the
`*_CYTOSCAPE_SAFE.tsv` pair and an ID-match report. It does not guarantee node
coordinates — re-importing reproduces the same graph with a different layout.

*To close this gap:* deposit the saved `.cys` session, or the final node x/y
coordinates plus the visual style.

**Not transcriptomic at all.** Figure 1A-D (workflow, immunofluorescence,
area/perimeter), Figure 2A (hand-drawn integrated workflow diagram) and Figure
S1A-E (phenotypic, qPCR and western validation). Preserve the editable source
for Figure 2A if it exists.

**One notebook's panels exist only as HTML.** The visualization notebook from
the metadata analysis contains more than forty characterization panels and
**zero `ggsave()` calls** — every one of them exists only inside the rendered
HTML. If any is wanted for the supplement it has to be re-emitted through
`save_figure()` so there is a file on disk. That notebook is not in the
repository.

---

# Part 7 — defects preserved in `archive/`, not reproduced

Real defects in the files under `archive/`. They are kept verbatim because that
directory is the historical record. The active stages do not repeat them.

| Where | Defect |
|---|---|
| `03_tool_comparation.Rmd:28-30` | `c3_cq <- length(c3_cq$chr)` overwrites the data frame with a scalar, then `c3_cq$circRNA_ID <- …` is attempted on an atomic vector. **The chunk cannot run past line 30 as committed.** |
| `03_tool_comparation.Rmd:169,173` | `circRNA_sequences_de{6,24}_2.fa` written with `write.table(sep="\t", col.names=TRUE)` — TSVs with a `.fa` extension. |
| `01_circexp3.Rmd:159` | Writes the CIRCexplorer 6 h normalised matrix into the **CIRIquant** results folder. |
| `01_circexp3.Rmd:244` | Bypasses `paste0(path, …)` with a hard-coded `D:` path. |
| `00_annotation_biomart.Rmd:12` | Carries `#NO VOLVER A EJECUTAR` — do not re-run. Honoured: the stage is not in the runnable path. |
| `00_annotation_biomart.Rmd:47,129` | `getBM(values = …)` with no `filters = …`; biomaRt ignores `values`, so these chunks never retrieved what they appear to. |
| `vis_run_ciri2_seba.sh:3` | Sample list reads `Q13 Q14 Q15 Q16` instead of `SQ13…SQ16`. |
| `vis_run_ciri2_seba.sh` | `rm ${sample}_vis/*.pdf` — deletes the PDFs it just generated. |
| `subset_merged_gtfs.sh` | No `case` arm for `CNE_24_STAR.annotated`; a correctly-named file falls through to `*)` and is skipped with a warning only. |
| `filter_out_lncRNAs.sh:26` | Requires GNU awk's three-argument `match()`. Under mawk the filter silently passes every line through. |
