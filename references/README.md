# references/

Filled by `scripts/bash/00_download_references.sh`. Nothing here is committed.

| File | Source |
|---|---|
| `Rattus_norvegicus.GRCr8.dna.primary_assembly.fa` | Ensembl, per-chromosome primary-assembly files `1..20 X Y MT`, joined in that order |
| `Rattus_norvegicus.GRCr8.<release>.chr.gtf` | Ensembl chromosome-only annotation of the active release (`metadata/reference_release.tsv`), matching the genome |
| `miRge3_Lib/rat/` | miRge3.0 rat library, `rat.tar.gz` from SourceForge |
| `reference_checksums.tsv` | md5, source URL and date of each file above, written by stage 00 |

Each download is verified against the checksums its source publishes: Ensembl's
`CHECKSUMS` file and miRge3's `md5sum.txt`. Existing files are not downloaded
again; delete a file to fetch it anew.

Ensembl release 115 publishes the rat primary assembly only as per-chromosome
files. Unplaced scaffolds are not included.

To use other files, set `GENOME_FASTA`, `GTF_FILE` or `MIRGE_LIB`, or pass
`--genome-fasta` / `--gtf` to `suz_pipeline.bash`.
