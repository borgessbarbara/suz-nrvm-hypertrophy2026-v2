# Open issues

Everything unresolved, missing, or waiting on a decision. **Ordered the way the
pipeline runs**, so each item sits next to the stage it affects.

Nothing here is a guess: each item cites the file and line it comes from. What
was changed and why is in
[`CHANGES_FROM_ORIGINALS.md`](CHANGES_FROM_ORIGINALS.md); this file is only
what is *not* settled.

---

## Index by owner

A round of decisions on 14 Oct 2026 (B. Borges) closed eleven items. S.
Urquiza's email of 2 Nov 2026 and his two file packages
(`NE_NRVM_Barbara_resource_recovery_v1`, `rev2reponrvmpaper`) closed §5.3,
§6.1 and §7.2, set the release to Ensembl 115, and narrowed §5.1 and §6.2.

**Unrecoverable — nobody can supply these**
§4.1 the `exons/` split command · §4.2 which codpot run was final ·
§5.1 the 6 h miRge command and `DESmetadata_24h.csv` (both reconstructed) ·
§8.2 the notebook variant behind the frozen tables

**S. Urquiza — still open**
§3.4 StringTie flags ·
§6.3 confirm the rule R03 now uses for the four `miRNAs_*hr.txt` lists

**S. Urquiza — inputs to supply**
§5.1 the miRBase release · §5.2 small-RNA FASTQ checksums · §6.2 the three
6 h-Up miRWalk files · §12.3 the Affinity and Cytoscape sources

**B. Borges — confirm decisions taken for her**
§8.4 class "y" as a novel gene · §8.5 codes c, "=", e, s, p, r ·
§8.7 novel protein-coding genes outside the R02 mRNA groups

**Needs a run, not a decision**
§7.5 the circRNA reconstruction · §11.1 the two new panels against the
published figures · §15 loose ends · "Closes on the re-run" below

**S. Urquiza — manuscript text**
§14, now twenty-four items

### What blocks what

| Blocked | By |
|---|---|
| Figure 5B-C (6 h Up) | §6.2 |
| Confirming the two new panels (Fig 3C circRNA, S3A-B mRNA/miRNA) | §11.1 — needs a run |
| Confirming the circRNA reconstruction | §7.5 — needs a run |

**The circRNA module is no longer externally blocked.** Every resource §7.4
listed is now either built by the pipeline (STAR index, refFlat, BWA index,
`.fai`, the CIRIquant config) or installed from bioconda (`ciri2`, `ciri-as`).
It is gated only on being run.

**Not on this list: the reference release.** Release 115 with the GRCr8 primary
assembly is a settled forward decision (B. Borges, 8 Oct 2026; confirmed by S.
Urquiza, 2 Nov 2026: "use Ensembl 115 consistently"). `metadata/reference_release.tsv`
marks 115 active. Everything, including the circRNA analysis, will be re-run at
115 and the results compared against `metadata/manuscript_checkpoints.tsv`
(R26 writes `checkpoints_vs_manuscript.tsv`).

**Also not on this list: the three accepted analysis changes.** §7.1 (BSJ ≥ 2),
§7.3 (CIRI-AS on all samples) and §12.1 (lncRNA fold-change cutoff) are
decided, but they change published numbers — see each one for what has to be
re-read off the new run.

---

## Stage 00 — references

### 3.1 and 3.3 — CLOSED by decision: one assembly for every branch

Previously two items: the concatenation order behind
`rat_primary_assembly_orderr8.fa` was unrecorded (3.1), and that file was never
supplied so could not be checksum-verified (3.3).

**Decision (B. Borges, 14 Oct 2026): the circRNA branch uses the stage 00
primary assembly, the same file as the long-RNA branch.** Stages 12b, 14 and 15
all default to it, so there is nothing left to reconcile or verify.

What this costs: the original concatenation order is not reproduced, so BAM
header order may differ from the 2023 run. That affects header order and some
tools' output listings, **not alignment and not coordinates** — both are GRCr8
either way. In exchange, every branch is provably on one genome, which is what
made §3.3 a question in the first place.

### 3.2 Reference checksums — CLOSED, verified at download

Previously: every `checksum` cell in `metadata/reference_manifest.tsv` was
`TO_FILL`, to be filled by hand after a run.

Stage 00 now does both halves automatically:

- **Verifies each download against Ensembl's own `CHECKSUMS` file**, which
  every FTP directory carries in BSD `sum` format. A mismatch is fatal with the
  expected and actual values printed; a filename Ensembl does not list only
  warns, since not every file appears in every release.
- **Records the md5** of the finished FASTA and GTF into
  `reference_manifest.tsv`, matched on `final_file_name`.

So the cells populate on the first run, and a truncated download now fails
loudly instead of producing a silently short genome.

## Stage 06 — StringTie

### 3.4 The GRCr8 StringTie invocation was never recorded

Every StringTie command in `bash_scripts.txt` is rn7-era. `--conservative`
appears in five of them (`:107`, `:109`, `:152`, `:154`, `:156`) and two early
single-sample tests add `-f 0.05 -m 200 -t -s 3.0`. Which, if any, carried
into the final run is unknown.

The stage defaults to plain guided assembly, which is what the Methods
describe. `STRINGTIE_EXTRA="--conservative"` adds the flags back.

**Needed:** the flags used for the final run, from S. Urquiza.

## Stage 09 — FEELnc

### 4.2 Which `FEELnc_codpot` run was final

`bash_scripts.txt` records four successive runs on four different candidate
GTFs:

```
candidate_lncRNA_NE6_NE24.gtf
  → candidate_lncRNAs_NE6_NE24_oct.gtf
    → cand_lncRNAs_NE6_NE24_annotated.gtf
      → cand_lncRNAs_ALLPE_annotated.gtf
```

Resolved for the GRCr8 run — `:293` uses
`merged_CNE624_8_rn8_H.annotated.gtf`, which supersedes all four — but the
**Module 2 command for that run is missing entirely**: the heading `M2` at
`:295-297` has nothing under it. Only Module 1 and Module 3 were recorded.

The stage carries the parameters that were identical across all four earlier
runs. That is reasonable but unverified for the final one.

**Needed:** the final codpot command, from S. Urquiza.

## Stage 09b — the reconstructed `exons/` split

### 4.1 The original command is unrecovered — the single largest gap upstream

The metadata chain begins by reading an `exons/` directory whose generating
command is in neither the metadata folder nor `bash_scripts.txt`.

The reconstruction's evidence is strong and is set out in
`CHANGES_FROM_ORIGINALS.md` (stage 09b). `check_feelnc_split_counts.sh`
reproduces 46,030 / 42,127 / 3,822 with both invariants and **currently passes
exactly** against the historical directory. **Confidence: high** — but a
passing count check is not the command.

**Needed:** confirmation of what was actually run, before the repository is
frozen.

## Stages 09c-09e — the transcript-metadata chain

### 4.3 Two server roots in one chain — CLOSED, same data

`extract_transcript_ids.sh` and `subset_merged_gtfs.sh` carry
`/home/vmaracaja/shared-projects/SUZ_sr_2025`; `filter_out_lncRNAs.sh` carries
`/home/vmaracaja/shared-projects/sebauz_sr`. This was logged as a possible sign
that the chain had been run in pieces against different data.

**Confirmed by B. Borges, 15 Oct 2026: it is one directory that was renamed by
accident partway through. Same data generation throughout.**

So the chain did run end to end on one set of inputs, and the two paths are the
same place before and after the rename. Nothing downstream was affected: the
ported stages 09c-09e already take a single `--work-dir`.

### 4.4 `isBest == 1` is a no-op — CLOSED, it is a Methods fix

Every row of `lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt` has
`isBest == 1` — 42,040 of 42,040. The filter in R08/R14 is harmless but is
**not** evidence that filtering occurred.

This was never an open question; it has a definite answer and only needed
writing down. Tracked as §14.7: do not describe it as a filtering step. The
filter stays in the code, because on a different FEELnc run it would do
something.

## Stage 11 — miRge3.0

### 5.1 Only the 24 h command survives, and its metadata file is missing

`archive/raw_scripts_original/miRge_scripts/miRge_3.txt` has three variants of
one 24 h invocation and **no 6 h command**, although
`miR.Counts_C6_NE6_3v3_new.csv` is a required input to R03.

`DESmetadata_24h.csv`, referenced as `-mdt`, is in no package received.

The exact **miRBase release** is also unrecorded. That `-db mirbase` was used
rather than miRGeneDB is confirmed (S. Urquiza, 2 Jul 2026); the release is
not.

**Partly closed (S. Urquiza, 2 Nov 2026).** The 6 h command was not recovered;
his package carries a template reconstructed from the 24 h command
(`archive/resource_recovery_v1_original/commands/`). Stage 11 now runs both
time points with the 24 h flags and labels the 6 h run as reconstructed.
`DESmetadata_24h.csv` is unrecoverable. Stage 11 now runs without `-dex` by
default (B. Borges, 22 Dec 2026), so no `-mdt` file is needed; miRge's own DE
output is not read downstream.

`data/external/mature.fa` (md5 `c0fbc0ae2aa8241afeae4b89fea9ed0f`, 48,885
records, 764 `rno`) arrived in `rev2reponrvmpaper`. The record count is
consistent with miRBase 22.1, but the release is not recorded.

**Checked 22 Dec 2026:** the miRge3.0 rat library that stage 00 downloads
(SourceForge `miRge3_Lib/rat.tar.gz`, md5 `9c537e8c369cfcb2c33f9bed3b9af2c1`)
is annotated with **miRBase v22** (`rat/annotation.Libs/rat_miRBase.gff3`
header: `miRBase v22`, dated 2018-3-5, Rnor_6.0). Of its 752 mature names,
751 are in `data/external/mature.fa`; the one missing is `rno-miR-3084d`
(MIMAT0035745), which this `mature.fa` lacks. That fits `mature.fa` being a
later release (22.1). R14 keeps `mature.fa` as the sequence source and stops if
a listed miRNA has none. This does not show which release the authors' own
miRge run used.

**Still needed from S. Urquiza:** the miRBase release, or a check of the md5
above against the official 22.1 `mature.fa`.

### 5.2 Small-RNA FASTQ checksums

16 rows in `metadata/fastq_manifest.tsv` are still `TO_FILL` — paths, sizes
and MD5s. The 32 long-RNA rows are complete.

### 5.3 Which four small-RNA libraries were dropped — CLOSED

**Decided by S. Urquiza (2 Nov 2026):** "For small RNA the same biological
samples were excluded: SQ5_mi, SQ6_mi, SQ3_mi, and SQ4_mi." These are now
`no_excluded_from_final_DE` in `metadata/smallRNA_samples.tsv`, and his
`final_sample_inclusion.tsv` is committed verbatim in `metadata/`. Stage 11
runs all 16 libraries; R03 selects the 12 included ones by `sample_id`, so no
sample ID is hard-coded.

Provenance note: the comments at `miRNAs_6_24.R:45-50` name different 24 h
columns. They are superseded by this decision and were removed from R03 with
the positional column code.

### 5.4 ComBat_seq in the miRNA DE — CLOSED

**Decided by B. Borges, 22 Dec 2026: ComBat_seq and the `+1` pseudocount are
removed from R03.** The pairing goes into the DESeq2 design instead:
`~ pair + condition` per time point, and pairs nested in time for the LRT
(`~ time + time:pair + time:treatment` vs `~ time + time:pair + treatment`).
`pair` is the matched Control/NE pair of a replicate at one time point; both
batch definitions that were in play (replicate index; sequencing run
H1-4 / SQ1-4 / SQ13-16) give the same three pairs within a time point, so the
24 h disagreement no longer matters. The miRNA DE results change; see
`CHANGES_FROM_ORIGINALS.md`, R03.

## Stages 13-16 — the circRNA branch

### 7.1 BSJ read-support threshold — BLOCKING

| | |
|---|---|
| Methods v14 | "only circRNAs with **at least two** BSJ counts were carried forward" |
| Code | `count_matrix[count_matrix$readNumber > 2,]` — `01_circexp3.Rmd:91`, `02_ciriquant.Rmd:85` |

`> 2` means **at least 3**. These are not the same rule and they give different
inventories, so Figure 2B's 8,736 loci and every circRNA count in Figures 3
and S3 move with the choice.

**CLOSED by decision (B. Borges, 14 Oct 2026): use >= 2, the Methods rule.**
`--bsj-min` now defaults to 2 and logs the choice on every run; `--bsj-min 3`
reproduces the historical notebook code for comparison.

Reasoning: the published text commits to "at least two", that is the number a
reader will check, >= 2 is the common convention, and `readNumber > 2` reads
like an off-by-one against the author's own stated intent rather than a
deliberate choice.

**Consequence to track:** this changes the circRNA inventory, so Figure 2B's
8,736 locus count and every circRNA count in Figures 3 and S3 must be re-read
off the new run, not carried over. No Methods text changes.

### 7.2 Was ComBat_seq used in the final circRNA DE?

| | |
|---|---|
| Historical notebooks | `ComBat_seq`, then `pvalue < 0.05 & abs(log2FoldChange) > 1` (`01_circexp3.Rmd:169-170, 253-254`; `02_ciriquant.Rmd:158-159, 273-274`) |
| Final figure script | nominal `p < 0.05` and `abs(log2FC) >= 0.5`, **no ComBat_seq** (`25_recreate_circRNA_volcanoes_with_all_NS.R:26-27`) |
| Methods | silent |

**CLOSED (S. Urquiza, 2 Nov 2026): ComBat_seq is not part of the final circRNA
DE.** The `--use-combat` option and the `sva` branch were removed from R04b; the
historical route stays in the archived notebooks only. For miRNA see §5.4.

### 7.3 CIRI-AS covers SQ13-SQ16 only

`CIRI_2_run_all_seba.sh:2` is `for m in {13..16}`. There is no CIRI2/CIRI-AS
loop for H1-H4 or SQ1-SQ8 anywhere in any package.

**CLOSED by decision (B. Borges, 14 Oct 2026): run every sample.** Stage 15
now defaults to the whole sample sheet, and `--only
SQ13_ln,SQ14_ln,SQ15_ln,SQ16_ln` reproduces the original four-sample loop.
`--yes-widen` is gone.

Reasoning: restricting sequence reconstruction to four of sixteen libraries has
no methodological justification. The loop reads like it was written for one
batch and never extended, and the Methods describe reconstruction for the
analysis as a whole.

Since the 2 Nov 2026 sample decision, "every sample" means the 12 kept
libraries; stage 15 never processes SQ3_ln, SQ4_ln, SQ5_ln or SQ6_ln
(B. Borges, 22 Dec 2026).

**Consequence to track:** the four circRNA IntaRNA target FASTAs, and through
them bash 16 and the circRNA ceRNA triplets, are now built from all samples.
The Methods sentence on CIRI-AS becomes true as written.

### 7.4 External resources the circRNA module needs

None of these was in any package received. Two are now built rather than
supplied; four are still outstanding.

| Resource | Needed by | Status |
|---|---|---|
| STAR index `STAR_rn8/` | bash 13 | **Resolved.** Stage 12b runs `STAR --runMode genomeGenerate` on the stage 00 primary assembly. No build command was ever recorded, so this is new code, not a recovery |
| `rn8.refflat.nochr.txt` | bash 13 | **Resolved.** Stage 12b derives the refFlat from the Ensembl GTF with `gtfToGenePred`. Ensembl names carry no `chr` prefix, which is what "nochr" recorded |
| `rn8.yml` — CIRIquant config | bash 14 | **Resolved.** With no `--config`, stage 14 generates an equivalent one from the active reference plus the BWA index (12b) and HISAT2 index (04), and prints it. Schema per the CIRIquant cookbook: `bwa_index` and `hisat_index` are prefixes, and the FASTA needs a `.fai` beside it, which 12b writes |
| `rat_primary_assembly_orderr8.fa` | bash 13, 15 | **Resolved by decision** — every branch uses the stage 00 primary assembly. See §3.1/§3.3 |
| `CIRI2.pl` v2.0.6 | bash 15 | **Resolved.** bioconda ships `ciri2`, whose current release is 2.0.6 — the exact version the Methods state. Pinned in `envs/environment_circrna.yml`; stage 15 finds it on `PATH` |
| `CIRI_AS_v1.2.pl` | bash 15 | **Resolved.** bioconda ships `ciri-as`, current release 1.2, again the exact Methods version |

So **nothing external is outstanding for the circRNA module.** It is now gated
only on running it — see §7.5.

`ciri-full` also bundles CIRI2 and CIRI-AS, but at its own versions and with a
Java dependency, and CIRI-full itself is commented out in the original script
(`CIRI_2_run_all_seba.sh:93,95-97`), as is CIRI-vis (`:105`). The two
standalone packages are both more faithful and smaller.

### 7.5 The circRNA reconstruction is unconfirmed

R04 + R04b rebuild the count-matrix assembly, tool merge and export from
`03_tool_comparation.Rmd`. R04 reports the recorded locus counts —
intersection 46,302, CIRCexplorer-only 3,419, CIRIquant-only 23,739 — next to
the observed ones. Since 22 Dec 2026 R04 reads the 12 kept libraries only,
and the historical run's sample set is not documented, so a match is not
expected; the comparison is informative only.

**Fixed 22 Dec 2026 (B. Borges): the callers' counts are no longer mixed.**
The reconstruction had kept, per locus and sample, the larger of the
CIRCexplorer2 and CIRIquant counts — recovered from no script, and unsound,
because the two callers count back-splice reads differently. The historical
analysis ran DESeq2 per caller and merged the results, preferring the
CIRCexplorer2 result where both exist (`03_tool_comparation.Rmd:91-98`). R04
now writes one matrix per caller; R04b follows the historical structure.

**Decisions (B. Borges, 22 Dec 2026):**

- **R04b design `~ condition`, unpaired.** The circRNAs come from the same 12
  libraries R02 analyses unpaired, so the two stay comparable. miRNA (R03)
  stays paired: separate libraries.
- **IntaRNA target sequences from exon structure, never the genomic span.**
  CIRI-AS writes exon structure, not sequences (its `<prefix>.list`, checked
  against the bioconda 1.2 source). The sequence is spliced from the genome:
  CIRI-AS cirexons where CIRI-AS reconstructed the whole circle, otherwise the
  CIRCexplorer2 annotation; a circRNA with neither is left out and listed.
  The span would include introns and create false miRNA sites.

Not done, and worth knowing: a miRNA site spanning the back-splice junction
itself is not represented, because each sequence is written linearly from the
circle's start. Nothing in the received material says whether the historical
FASTAs handled this.

**Confidence: medium.** The structure now follows the documented historical
analysis (per-caller DESeq2, CIRCexplorer2 result first), but the historical
FASTAs' exact construction is unknown.

**Needed:** confirmation that the reconstruction matches what was actually run.
R20 no longer reruns DESeq2 on `raw_count_matrix_all_<tp>.txt` (rows from two
callers): since 22 Dec 2026 it plots R04b's combined tables. In those tables
`padj` comes from two per-caller BH corrections, so R20's FDR plots are an
audit only.

### 13.1 "CIRCexplorer3" — CLOSED, the Methods were right

Previously listed here as a naming discrepancy. It is not one.

**CLEAR and CIRCexplorer3 are the same tool.** The YangLab repository is
titled "CLEAR/CIRCexplorer3". There is no separate CIRCexplorer3 binary:
CLEAR declares CIRCexplorer2 >= 2.3.6 as a dependency and calls its `parse`
and `annotate` subcommands itself, adding `circ_quant` for FPBcirc, FPBlinear
and CIRCscore. The original script shows it directly — `CLEAR/src/run3.py` and
`CLEAR/src/circ_quant.py` wrapped around the two CIRCexplorer2 calls, under a
directory named `CIRCexp3`.

Two smaller points survive, folded into §14:

- **"v1.0.0" is invented.** CLEAR carries no version number. Cite the paper and
  the installed commit instead (§14.14).
- **The CLEAR paper is not cited** (§14.15): Ma XK, Wang MR, Liu CX, Dong R,
  Carmichael GG, Chen LL, Yang L. *A CLEAR pipeline for direct comparison of
  circular and linear RNA expression.* doi:10.1101/668657.

Worth knowing, though not a defect: `circ_quant` runs, so FPBcirc, FPBlinear
and CIRCscore are produced, but differential expression uses the raw
`readNumber` back-splice counts from `annotate`. CLEAR's distinguishing output
is computed and then not used.

**`run3.py` was never supplied (found 22 Dec 2026).** Upstream CLEAR has no
`run3.py`, only `src/run.py`, so the original called a lab-local variant.
**Decision (B. Borges, 22 Dec 2026):** stage 13 replaces it with an explicit
HISAT2 step using `run.py`'s own HISAT2 arguments and outputs, with known
splice sites taken from the GTF (the original passed the refFlat, from which
none are extracted). What `run3.py` changed is unknown, so the stage 13 calls
may differ from the historical ones; this is part of §7.5. Details:
`CHANGES_FROM_ORIGINALS.md`, Stage 13.

### 13.2 The circRNA branch ran at GRCr8.114

`CIRI_2_run_all_seba.sh:6` and `vis_run_ciri2_seba.sh:2` use
`Rattus_norvegicus.GRCr8.114.gtf` — same assembly as the project lock, one
annotation release earlier.

**Not a decision — closes on the re-run.** Release 115 is settled (S. Urquiza,
2 Nov 2026), and the circRNA branch is re-run with everything else, at which
point this gap simply does not exist. Listed under "Closes on the re-run" below.

Nothing to do but note it in the Methods: the published numbers came from 114.

## R01 — transcriptome metadata

### 8.2 The committed notebook is not quite the code that produced the shipped tables

The `.Rhistory` of the original analysis shows `run_full_analysis()` called
with four arguments (`config, ensembl, tx_attributes, exon_attributes`); the
committed notebook defines it with three. Exon coordinates came from a second
biomaRt round-trip in the earlier version and from the GTF in the committed
one. An intermediate variant produced the shipped files, and that variant was
not preserved.

This is one of the three reasons `data/frozen/` exists. See
`data/frozen/README.md`.

### 8.3 The frozen tables are Ensembl 114; the pipeline is pinned to 115

Both releases are GRCr8, so coordinates are unaffected — but gene names and
biotypes move between releases, and those feed Figure 2B's class counts and the
annotated-versus-novel lncRNA split.

**Not a decision — closes on the re-run.** Regenerate with R01, diff against
the frozen copies, and re-read Figure 2B's counts, Figure 2C and the Figure S2
lncRNA inventory off the new tables. Report the delta to S. Urquiza before
replacing `data/frozen/`. Listed under "Closes on the re-run" below.

### 8.4 Class "y" is a novel gene, not a novel isoform — Decided by Claude for B. Borges, 22 Dec 2026 — confirm

The classification diagram put "y" with the same-strand overlaps (Branch B).
In GffCompare "y" means the query holds a reference transcript inside one of
its introns, with no exon overlap (gclib `getOvlData`: "all reference exons
are within transfrag introns"). The reference named in `ref_gene_id` is then a
gene nested in the novel transcript's intron, not a gene the transcript is an
isoform of. Assigning the transcript to it would add reads from different
exons to that gene's counts. R01 therefore treats "y" as a novel gene, with
lncRNA subtype `intron_host`.

### 8.5 Codes outside the diagram — Decided by Claude for B. Borges, 22 Dec 2026 — confirm

- **c** (contained in a reference, intron chain compatible) with a novel ID:
  a fragment of a known transcript, assigned to the reference gene like the
  other novel isoforms.
- **"="** with a novel ID: same intron chain as a reference transcript;
  assigned to the reference gene (`reference_match`).
- **e** (single-exon fragment partly over a reference intron, possible
  pre-mRNA), **s** (intron match on the opposite strand, usually a strand
  error), **p** (polymerase run), **r** (repeat): excluded. They keep their
  StringTie gene in `_tx2gene.csv` with `gene_source = excluded`; R02 must
  drop them from gene-level counts.
- **"."** is never written to `.tmap` (GffCompare turns codes below "/" into
  "u").
- An "i" whose reference transcript is missing from the reference GTF is
  excluded (`i_unknown_ref_strand`): its strand cannot be compared.

Counts per code are in `SUMMARY_06_novel_class_codes.csv`.

### 8.6 Strandedness — CLOSED by decision: analysed as unstranded

**Decision (B. Borges and S. Urquiza, 22 Dec 2026):** the long-RNA data are
analysed as unstranded for now.

The Methods describe "directional libraries" after rRNA depletion, so the
libraries are stranded, but the library kit (and with it the orientation,
RF or FR) is not named anywhere in the material received. The authors' own
paired-end HISAT2 and StringTie commands for this dataset carry no strand
option (`bash_scripts.txt:78-90`, `:107`, `:109`; the `--rna-strandness R`
at `:95` is a single-end run of another dataset), and Salmon ran with
`-l A` (auto-detect, `:241-265`). The pipeline matches that.

Consequence, kept in mind when reading R01: StringTie takes strand from
splice sites only, so single-exon transcripts get strand "." and R01 drops
them (`excluded / unstranded`); `i_antisense` and `x` calls are multi-exon
only. To revisit: the kit name from the provider's report, or any Salmon
`lib_format_counts.json`, gives the orientation; the flags would then go into
stages 04 (`--rna-strandness`) and 06 (`--rf`/`--fr`). Manuscript wording:
§14.23.

### 8.7 Novel protein-coding genes stay out of the R02 mRNA groups — Decided by Claude for B. Borges, 22 Dec 2026 — confirm

R02 reads R01's `_novel_genes.csv` and labels novel protein-coding genes
`gene_biotype = source = "novel_protein_coding"`. They appear annotated in the
DE tables, but R02's groups (mRNA: `gene_biotype == "protein_coding"`;
lncRNA: `grepl("lnc")`; novel lncRNA: `source == "novel"`) do not take them,
as before when they had no label. Reasons: the coding call is a FEELnc
prediction, not an annotated ORF; these genes have no Entrez or KEGG mapping,
so they would add nothing to the KEGG/TF steps that consume the mRNA lists;
and the published mRNA counts are not inflated by unannotated loci. Putting
them into the mRNA group is a one-line change if wanted.

Sources: GffCompare v0.12.10 `gffcompare.cpp` (`reclass_XStrand`) and gclib
`gff.cpp` (`getOvlData`, master branch), https://github.com/gpertea/gffcompare,
https://github.com/gpertea/gclib; FEELnc `FEELnc_filter.pl`,
https://github.com/tderrien/FEELnc; Pertea G, Pertea M, F1000Research
2020;9:304; Wucher V et al., Nucleic Acids Res 2017;45:e57.

## R02 — mRNA/lncRNA DESeq2

### 8.0 Two sets of phase lists — CLOSED (found 22 Dec 2026)

R02 writes `early_mRNA.csv`, `sustained_mRNA.csv` and `late_mRNA.csv` twice:
into `DESeq2_Multifactorial_Results_fixed/` (lines ~788-796, DE = padj < 0.05)
and `DESeq2_Multifactorial_Results_fixed2/` (lines ~2510-2523, DE = padj < 0.05
and |log2FC| >= 1). The two sections are near-copies from the original script.
Stages that searched by file name took the newest copy, `_fixed2`. Its rule
matches the mRNA DE tables (`NE_vs_Ctrl_*_mRNA_DE.txt`, |log2FC| >= 1).
**Decision (B. Borges, 22 Dec 2026): use `_fixed2` everywhere** (R05, R11
and R14 read these lists). Worth confirming with S. Urquiza that the
published phase sets used the same rule.

### 8.1 Which physical library is "rep3" — CLOSED

`Integrated_Bulk_v3_6_24h.R` reads Salmon output from directories named
`Ctrl6_rep1_quant` … `NE24_rep4_quant`, and no file in any package received
maps those aliases to `H1_ln`, `SQ13_ln`, … The `condition` and `replicate`
columns of the sample sheets are that mapping, but two incompatible numberings
were in the repository at once:

| Source | Ctrl6 order | Ctrl24 order |
|---|---|---|
| `fastq_manifest.tsv`, long-RNA rows | H1, SQ1, SQ5, SQ13 | SQ15, H3, SQ3, SQ7 |
| `fastq_manifest.tsv`, small-RNA rows | H1, SQ13, SQ1, SQ5 | SQ3, SQ15, H3, SQ7 |
| `longRNA_samples.tsv` and Seba's 7 Jul starter sheet | H1, SQ13, SQ1, SQ5 | SQ3, SQ15, H3, SQ7 |

The manifest disagreed with itself: its long-RNA half used one scheme and its
small-RNA half the other. "Drop rep3" therefore resolved to two **disjoint**
sets of libraries.

**Resolved by B. Borges, 19 Oct 2026: the long-RNA block of
`fastq_manifest.tsv` is authoritative.** Every other sheet has been renumbered
to it, so all three now agree 16 of 16.

The deciding evidence is that this scheme pairs each control with its
norepinephrine partner by consecutive sample ID at **both** time points, which
is what a matched pair from one NRVM isolation looks like:

| | rep1 | rep2 | rep3 | rep4 |
|---|---|---|---|---|
| 6 h | H1 / H2 | SQ1 / SQ2 | **SQ5 / SQ6** | SQ13 / SQ14 |
| 24 h | SQ15 / SQ16 | H3 / H4 | **SQ3 / SQ4** | SQ7 / SQ8 |

The other scheme holds that pattern at 6 h but breaks it at 24 h, pairing SQ15
with SQ8 and H3 with SQ16.

**The four libraries excluded from the final DE are therefore `SQ5_ln`,
`SQ6_ln`, `SQ3_ln` and `SQ4_ln`** — not the set the repository previously
marked. `longRNA_samples.tsv` now carries
`include_final_analysis = no_excluded_from_final_DE` on exactly those rows.

Two consequences to carry forward:

- **The Methods can now name the excluded libraries** (§14.5), which was the
  point of this item.
- **R04/R04b key on `replicate`.** `04_circRNA_annotation_merge.R:181` builds
  its sample labels from `condition + time + replicate`, and R04b filters with
  `--replicates 1,2,4`. Under the old numbering that kept a different set of
  circRNA samples, so **any circRNA output produced before 19 Oct 2026 used the
  wrong libraries** and must be regenerated.

Still unverified, and not worth holding the item open for: nothing records
whether whoever created the Salmon quant directories used this numbering. The
pairing argument is strong but it is an inference, not a document.

## R05 — TF and KEGG integration

### 6.1 Four inputs missing — CLOSED

All four arrived from S. Urquiza (`rev2reponrvmpaper`, 2 Nov 2026) and are in
`data/external/` with md5s in its README:

- `TFLink_Rattus_norvegicus_interactions_All_simpleFormat_v1.0.tsv` (TFLink
  v1.0, "All" set). No stage reads it; the GRN exports already carry the
  TFLink columns. Committed as provenance.
- `GRN_NE06_NORA_only_6h_GO_default_edge.csv`,
  `GRN_NE24_NORA_only_24h_go_default_edge.csv`,
  `Merged_Network_6_24_default_edge.csv`: manual Cytoscape exports, not
  reproducible from the pipeline. R05 finds them through `find_input()`.

## R13, R17 — the two new panels

### 11.1 Neither has been compared against the manuscript figure

Neither panel had a standalone script in any package; both were flagged `OPEN`
in the v3 audit and were written for this repository:

- Figure 3C circRNA → `scripts/R/13_figure3C_circRNA_heatmap.R` (`FIG3C_CIRC`)
- Figure S3A-B mRNA/miRNA → `scripts/R/17_volcanoes_mRNA_miRNA.R`
  (`S3_MRNA_MIRNA`)

They follow the conventions of their sibling panels, but they are new code and
their output has never been checked against the published figures.

**Needed:** visual confirmation against the current drafts.

## R14 — miRNA/mRNA integration

### 6.2 miRWalk inputs: 9 of 12 supplied

`data/external/` now holds 9 `miRWalk_miRNA_Targets_*.csv` files (all six
24 h files and the three 6 h DOWN files) and `mature.fa` (release: §5.1).

| Still missing | Note |
|---|---|
| `miRWalk_miRNA_Targets_3UTR_UP6.csv`, `..._5UTR_UP6.csv`, `..._CDS_UP6.csv` | in neither package; IntaRNA used `miRNAs_UP_6hr.fa`, so they existed. R14 skips the 6 h-Up combination; R21/R22 read what is present |
| `miRDB target prediction data_4miRNAs_correlation.xls.xlsx` | optional, historical only |

Blocks the 6 h-Up part of Figures 5B-C.

### 6.3 `miRNAs_{UP,DOWN}_{6,24}hr.txt` — now generated by R03; rule to confirm

R14 reads four miRNA lists (`miRNAs_UP_24hr.txt`, `miRNAs_DOWN_24hr.txt`,
`miRNAs_UP_6hr.txt`, `miRNAs_DOWN_6hr.txt`) to write the FASTA files IntaRNA
uses. No script in any package wrote them; they were made by hand.

**R03 now writes them** to `<out>/miRNA_lists_for_IntaRNA/`, one miRBase ID per
line, from one of its two DE definitions (`--mirna-list-source`):

- `per_timepoint` (default): `DE_miRNA_Up/Down_NE{6,24}.txt`, padj < 0.05 and
  |log2FC| ≥ 0.5 per time point. R14, R21 and R24 take miRNA direction from
  these tables, so with this rule the IntaRNA queries and the triplet filter
  use the same miRNAs.
- `mirwalk_export`: `miRNA_DE_NE_vs_Ctrl_{6h,24h}_for_miRWalk.txt`, same cut-offs
  on the multifactorial model, the lists R03 prepares for miRWalk.

Which rule produced the historical lists is not recorded. R03 compares both
with the miRNAs present in the supplied miRWalk outputs (UP24: 36, DOWN24: 26,
DOWN6: 5 miRNAs) in `miRNA_lists_vs_miRWalk_history.tsv`. Those sets are a
lower bound: a miRNA with no target passing the miRWalk score cut-off is
absent. All 65 IDs are present in `data/external/mature.fa`.

**After the first run:** read the comparison table. If neither rule contains
the historical sets, ask S. Urquiza how the lists were made.

### 6.4 Merged miRge3 IDs were split into bare suffixes — CLOSED (fixed 22 Dec 2026)

miRge3.0 joins miRNAs that share a mature sequence with `/`, keeping the prefix
only on the first name: the rat library's `rat_merges_miRBase.csv` lists e.g.
`rno-miR-103-1-5p/103-2-5p/107-5p` and `rno-let-7a-1-3p/7c-2-3p`. R03's
`split_mirna_ids()` split on `/` without restoring the prefix, so it wrote
`103-2-5p` and `107-5p` to the IntaRNA lists, and R14 (which now stops on an
ID with no `mature.fa` sequence) would have stopped.

**Fixed (B. Borges, 22 Dec 2026):** each bare suffix gets the first name's
`<species>-miR-` / `<species>-let-` prefix back; an ID that cannot be expanded
stops R03. The rule reproduces all 15 `/` rows of `rat_merges_miRBase.csv`
exactly, and all 31 expanded IDs are in `data/external/mature.fa`.

**Not changed:** R03's DE tables (`DE_miRNA_*_NE*.txt`) keep the merged name as
one `miRNA_id`. R14 joins those tables to the miRWalk tables by ID, so a merged
DE miRNA matches no miRWalk row there (R21/R24 likely the same, unchecked).

## R16 — lncRNA volcanoes

### 12.1 padj alone, or padj plus |log2FC| ≥ 0.5?

| | |
|---|---|
| Methods v14 | lncRNAs: adjusted p < 0.05 **and \|log2FC\| ≥ 0.5** |
| Code | `07_Figure4_clean_volcanoes.R` sets `absfc_cutoff <- 0` — padj alone |

**CLOSED by decision (B. Borges, 14 Oct 2026): apply the Methods rule.**
R16's `absfc_cutoff` now defaults to 0.5 and is exposed as `--lfc-cut`;
`--lfc-cut 0` reproduces the original padj-only behaviour.

Reasoning: R17 already applies class-specific thresholds for mRNA and miRNA, so
leaving R16 on padj alone meant Figure S3's three panels were classified by two
different rules, and the legend's claim about "the thresholds used for
classification" was false for one of them.

**A second defect surfaced while making the change.** R16 drew its dashed
vertical lines at a hard-coded **±1** while the cutoff was 0 — so the lines
never marked the classification rule at all, under either threshold. They now
track `absfc_cutoff`, and are omitted entirely when it is 0.

**Consequence to track:** the Figure S3A-B lncRNA panels must be regenerated,
and their significant-lncRNA counts will drop, since a fold-change requirement
now applies where none did.

## R19 — lncRNA targets for IntaRNA

### 6.5 Which isoform of a DE lncRNA goes to IntaRNA — CLOSED by decision

DE is gene-level; IntaRNA needs one sequence per target. The original took
whichever transcript R02's de-duplication of the annotation kept
(`distinct(gene_id, .keep_all = TRUE)`), so the isoform was arbitrary. In the
frozen R01 tables 163 of 835 novel lncRNA genes have more than one transcript,
as do many annotated lncRNA genes.

**Decision (B. Borges, 22 Dec 2026):** the dominant isoform, per gene and time
point: the transcript with the highest mean Salmon TPM over that time point's
six kept libraries (ties: the longer one). Chosen over all isoforms because R21
keys lncRNA nodes by transcript ID (a multi-isoform gene would appear several
times) and because the merged GTF carries unexpressed reference isoforms. No
ceRNA study found tests an isoform rule; the choice rests on indirect evidence
(one major transcript per gene in most conditions; ceRNA effects depend on
target abundance; isoform-specific sponging of PVT1):
Gonzàlez-Porta et al. 2013, doi:10.1186/gb-2013-14-7-r70; Denzler et al. 2014,
doi:10.1016/j.molcel.2014.03.045; Denzler et al. 2016,
doi:10.1016/j.molcel.2016.09.027; Conte et al. 2017,
doi:10.1371/journal.pone.0171661; Boros et al. 2025,
doi:10.1038/s41598-025-95787-0. Isoform-level TPM from short reads is
uncertain for similar isoforms; `isoform_TPM_share` in the candidate table
shows how dominant each choice is. Changes the IntaRNA targets relative to the
published run (§14.22).

## R21-R25 — ceRNA networks and export

### 12.2 "No additional interaction tiers were used"

The Methods say "Only interactions with MFE ≤ −83.7 kJ/mol (−20 kcal/mol) were
retained; no additional interaction tiers were used." The ceRNA script defines
three tiers and sets the floor at −10, so intermediate outputs retain weaker
pairs.

The **final** networks do use −20, so the figures match the Methods; the
sentence is just not literally true of the script.

**CLOSED by decision (B. Borges, 14 Oct 2026): keep the tiers, fix the
sentence.** The tiers produce audit output that is worth having, and nothing
published depends on the −10 floor. It is a wording fix, now §14.16 — state
that intermediate audit outputs retain weaker pairs and only the −20 tier
reaches the figures. No code changes.

### 12.3 Figures are not pixel-reproducible

Multi-panel assembly happened in Affinity and the Cytoscape v3.10.3 layouts
were adjusted by hand. The pipeline reproduces the analytical content, not the
page composition or the node coordinates. Full detail in
`CHANGES_FROM_ORIGINALS.md` Part 6.

**Needed, if exact reproduction is wanted:** the Affinity sources
(`.afdesign` or exported SVG/PDF) and the Cytoscape `.cys` session or the final
node x/y coordinates plus the visual style.

---

## 14. Manuscript fixes needed

| # | Fix | From |
|---|---|---|
| 14.1 | `Rattus_norvegicus.mRatBN7.2.115.gtf` → **`Rattus_norvegicus.GRCr8.115.chr.gtf`** (×2), the chromosome-only annotation matching the chromosome-only genome. The name in the draft has never existed: release 115 has no mRatBN7.2 build. The release is right (S. Urquiza, 2 Nov 2026); the assembly is not | stage 00 |
| 14.2 | circRNA reference "Ensembl rat rn7 genome" → GRCr8 | stages 13-15 |
| 14.3 | FEELnc window "200 bp to 100 kb" → "1 kb to 100 kb" | stage 09 |
| 14.4 | miRge flags "(`-lib` and `-rat`)" → `-lib`, `-on rat`, `-db mirbase` | stage 11 |
| 14.5 | Say n = 3 per group, and name the excluded libraries: **SQ5_ln, SQ6_ln (6 h) and SQ3_ln, SQ4_ln (24 h)** | §8.1 |
| 14.6 | Describe circRNA DE as exploratory — nominal p, not FDR | R20 |
| 14.7 | Do not describe the FEELnc `isBest` filter as a filtering step | §4.4 |
| 14.8 | **Regenerate Figure 3B's lncRNA panel** — published 145/275/328, correct 148/258/336 | R10 |
| 14.9 | Figure 4 and 5 legends cite the wrong supplementary tables | — |
| 14.10 | "Supplementary Table 10" → S8 | — |
| 14.11 | Remove the three Spanish editorial notes; fix "Differential.expression" | — |
| 14.12 | Fill `[FINAL GITHUB REPOSITORY URL]` ×2 and `[SEQUENCING ACCESSION(S)]` | — |
| 14.13 | Soften "no additional interaction tiers were used" | §12.2 |
| 14.14 | **"CIRCexplorer3 v1.0.0" -> drop the version.** CLEAR publishes none; give the installed commit instead | §13.1 |
| 14.15 | **Cite the CLEAR paper**: Ma XK et al., doi:10.1101/668657 | §13.1 |
| 14.16 | Rewrite "no additional interaction tiers were used" — say intermediate audit outputs retain weaker pairs and only the −20 tier reaches the figures | §12.2 |
| 14.17 | **Add CIRI2 to the Methods.** The text names CIRI-AS but not CIRI2, and CIRI-AS cannot run without it: `CIRI_2_run_all_seba.sh:90` passes CIRI2's `.ciri` call set via `-C`. Cite Gao et al. 2018 for CIRI2 alongside the existing CIRI-AS citation | new |
| 14.18 | **`bwa mem -T 19` is attributed to the wrong tool.** The text puts it under CIRIquant; the only recorded `-T 19` is `CIRI_2_run_all_seba.sh:84`, feeding CIRI2/CIRI-AS. CIRIquant runs BWA internally with its own settings | new |
| 14.19 | Say that circRNA DE uses the raw `readNumber` BSJ counts from CIRCexplorer2 `annotate`. `circ_quant` runs, so CIRCscore is computed, but nothing downstream uses it — a reader told the pipeline is CLEAR will look for it | §13.1 |
| 14.20 | The circRNA reference was GRCr8.114 in 2023 and is GRCr8.115 on the re-run. One sentence, since both are GRCr8 | §13.2 |
| 14.21 | **Figure 2A raw-input box**: long RNA paired-end, small RNA single-end; genome "GRCr8 / Ensembl release 115" (S. Urquiza, 2 Nov 2026) | new |
| 14.22 | **IntaRNA lncRNA targets**: state that one transcript per DE lncRNA gene was used, the dominant isoform by mean Salmon TPM in the kept libraries of each time point. The published run used an arbitrary transcript per gene, so lncRNA-miRNA interactions and the ceRNA figures change on the re-run | §6.5 |
| 14.23 | **Strand.** The text says "directional libraries"; the analysis ignores strand (§8.6). Add one sentence, e.g. "Reads were aligned and assembled without strand information." | §8.6 |
| 14.24 | **Name the library preparation kit** (rRNA depletion and directional kit) from the provider's report; the reagent list stops at RNA isolation | §8.6 |

---

## Closes on the re-run

Not decisions and not blockers — they resolve themselves once the pipeline is
executed at release 115, and are listed only so nobody re-opens them as
questions. R26's `checkpoints_vs_manuscript.tsv` puts the rerun values next to
the manuscript values recorded in `metadata/manuscript_checkpoints.tsv`.

| # | Item |
|---|---|
| §8.3 | The frozen Ensembl-114 metadata tables get regenerated at 115; diff them and re-read Figure 2B / 2C / S2 off the new output |
| §13.2 | The circRNA branch moves from GRCr8.114 to GRCr8.115 with everything else |
| §3.2 | `reference_manifest.tsv` checksums populate automatically on the first stage 00 run |
| §7.1, §7.3, §12.1 | The three accepted analysis changes take effect; the affected figures and counts must be re-read, not carried over |
| §8.1 | The replicate renumbering changes which libraries R04/R04b keep. Any circRNA output made before 19 Oct 2026 used the wrong four and must be regenerated |
| §15.2 | `/opt/suz-env/envs/*.lock.yml` are written by the Docker build, fixing the tool versions for the Methods |

---

## 15. Repository loose ends

| # | Item |
|---|---|
| 15.1 | All `checksum` cells in `metadata/reference_manifest.tsv` are `TO_FILL` (§3.2) |
| 15.2 | **CLOSED 21 Dec 2026 (B. Borges): Docker only, latest versions.** The environments are built only in the Docker image and pin the newest release of each tool that solves with the rest of its environment (exceptions in each `envs/environment_*.yml` header). `metadata/software_tool_inventory.tsv` lists the pinned versions for the Methods; the image's `/opt/suz-env/envs/*.lock.yml` record every resolved dependency. The Methods' tool versions must be rewritten from the inventory |
| 15.3 | `sessionInfo()` from the machine that produces the deposited figures is not recorded |
| 15.4 | **No full pipeline run has been executed.** The repository is verified structurally by the eight self-checks, and numerically only for Figure 2B |
| 15.5 | 16 small-RNA rows in `metadata/fastq_manifest.tsv` are `TO_FILL` (§5.2) |
| 15.6 | **CLEAR has no conda package** and installs from source into `env_circrna` (`git clone` + `python ./setup.py install`). Nothing pins or checksums it, so the version used is whatever `master` is on the day it is installed. Record the commit hash |
| 15.7 | **CLOSED.** All five environments solve as pinned (`mamba env create --dry-run`, 21 Dec 2026, after the version bump); the image build (15.8) is the full test |
| 15.8 | **CLOSED 21 Dec 2026: the image builds.** First full build of the rocker-based `Dockerfile` (`linux/amd64`, 11.4 GB): R 4.6.2, Bioconductor 3.24, five conda environments, CLEAR, and every check in the build passes. The build found and fixed four problems: unsolvable environment files (Python RC pin; FEELnc; circrna perl/BioPerl/coreutils), missing setuptools for CLEAR, missing libuv/Tcl-Tk for R packages, and `set -u` aborting `conda activate`. See `CHANGES_FROM_ORIGINALS.md`, The container |
| 15.9 | Base images are now pinned by tag (`rocker/r-ver:4.6.2`, `condaforge/miniforge3:26.9.4-2`), CRAN by date (`CRAN_DATE=2026-12-18`) and Bioconductor by release (3.24). CLEAR still follows `master`; the first build installed commit `64bc22d52d99466a044848992fd0d775a983d60c`. To freeze it, pass `--build-arg CLEAR_REF=64bc22d52d99466a044848992fd0d775a983d60c` or make it the default |
| 15.10 | R08 finds the FEELnc table only under its historical name (`lncRNA_classes_CNE624_rn8_8_annotated_1kb_100kb.txt`) and only directly in `--in-dir` (`08_feelnc_panels.R:45-53`). Stage 09 writes `lncRNA_classes_CNE_6_24_HISAT2_1kb_100kb.txt`, so on a fresh run R08 stops. R14's duplicate FEELnc block was removed in step 8, so R08 is now the only reader. Not changed in R08 (step 10) |
| 15.11 | `metadata/external_inputs.tsv` rows `rn8.yml` (NOT SUPPLIED) and `rat_primary_assembly_orderr8.fa` (VERIFY) are stale: stage 12b writes the CIRIquant config, and §3.1/3.3 moved the circRNA branch to the stage 00 assembly. Not changed |
| 15.12 | R26 calls `is_valid_gene_label()`, which is defined neither in R26 nor in the original `MASTER_results_report_builder_v3_8_1.R`. R26 stops at `report_cross_layer()`. The checkpoint table is written before that point, so it is unaffected. Not changed |
| 15.13 | **The image must be rebuilt and pushed** after the 21 Dec 2026 version bump (Salmon 2.14.0, gawk 5.4.2, ucsc-gtfToGenePred 502, samtools 1.25 and r-base 4.6.2 in `env_mirge`; host conda route removed). The environments solve; the full build and its checks have not yet run on the new pins |

---

## 16. Explicitly out of scope

| Item | Why |
|---|---|
| The STAR branch of the metadata analysis | HISAT2 only, confirmed by S. Urquiza |
| The Quarto notebooks of the metadata analysis | Logic ported to R01; the originals stay outside the repository by decision. `archive/ARCHIVE_NOTES.md` records where |
| Pixel-identical figures | Affinity assembly and manual Cytoscape layout sit between pipeline output and the manuscript (§12.3) |
| Multi-GB intermediates | Merged GTFs, `*_exon_lengths.csv` (64 MB), `*_feelnc_validated.csv` (26 MB) and `lncRNA_classes_*.txt` (27 MB) are regenerable by stages 06, 07, 09 and R01, and are manifest-only |
| Figure content validation against the drafts | Needs the final figures; only Figure 2B has been numerically verified |

---

## 17. Resolved during the rebuild

Kept so the same ground is not re-covered.

| Was | Now |
|---|---|
| `12_STRICT_DE_coherent_circRNA_triplets.csv` listed as an orphan external input | It is output `12_` of the cross-reference stage; R22 now runs before R23/R24 |
| Browser-download duplicates `name(1).csv` as first-preference inputs in 7 scripts | Removed; `find_input()` rejects the pattern outright |
| `base_dir` hard-coded in 17 scripts, three times in one of them | optparse `--in-dir` / `--out-dir` everywhere, enforced by `check_hardcoded_paths.sh` |
| Unpinned biomaRt in 4 call sites | One pinned `connect_ensembl()`, enforced by `check_biomart_pinning.sh` |
| Raw `12_*` and three `Figure8_*` writing identical filenames into one directory | Every stage writes to its own `results/R<NN>_*/` |
| The curated KEGG allowlist duplicated between an inline tribble and a CSV | `metadata/curated_kegg_allowlist.tsv`, read by both stages |
| 4 orphan input families | `check_io_graph.R` reports 0 orphans and 0 ordering violations |
| 16 stages rebinding `out_dir` after the CLI set it, writing to the working directory | All nest under `.suz_out_root` |
| Salmon building a transcriptome-only index | Decoy-aware gentrome index, matching the recorded command |
| Stage 00 downloading `dna.toplevel.fa` | Primary assembly, concatenated from the per-chromosome parts |
| `REPO_ROOT` used but never defined in stage 10 | Defined; the stage would have aborted under `set -u` |
| R07 naming all three Figure S2 panels `SuppFig2A_*` | Panel letters follow the published figure |
| R23 naming its output `Figure6A_*` | It is Figure S5A; renamed |
| Replicates framed as a circRNA-only inconsistency (4v4 vs 3v3) | n = 3 throughout; the historical notebooks are the outlier |
| `Rattus_norvegicus.mRatBN7.2.115.gtf` in the manifests | Corrected to `GRCr8.115.gtf` |
