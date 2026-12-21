# NE-NRVM resource recovery report

This package contains files recovered from prior ChatGPT uploads/library records to help finalize the reproducibility repository.

## Confirmed sample exclusions

The final N=3 analysis excludes the same biological sample IDs from long- and small-RNA data:

- 6 h Control: SQ5
- 6 h NE: SQ6
- 24 h Control: SQ3
- 24 h NE: SQ4

The corresponding long-RNA files use `_ln` and small-RNA files use `_mi`.

## miRge

The original 24 h command was recovered from the initial raw-script archive. It explicitly uses:

- `-lib`
- `-on rat`
- `-db mirbase`
- adapters `AGATCGGAAGAGCACACGTCT` and `GTTCAGAGTTCTACAGTCCGACGATC`
- `DESmetadata_24h.csv`
- an 8-library raw input set.

The exact 6 h command was not recovered. A reconstructed template is supplied only to help search/compare against server history; it must not be represented as the original command until verified.

## TF/GRN

The final TF/KEGG script explicitly expects:

- `GRN_NE06_NORA_only_6h_GO_default_edge.csv`
- `GRN_NE24_NORA_only_24h_go_default_edge.csv`
- `Merged_Network_6_24_default_edge.csv`

The actual three files and `TFLink_All.tsv` were not found in the accessible Library. The included Supplementary Table 5 workbook is a downstream final product and audit resource; it does not replace the raw TFLink/GRN inputs.

## miRWalk

Three raw files were recovered:
- 3UTR_DOWN6
- 5UTR_DOWN6
- CDS_DOWN6

The other nine raw files were not found as standalone Library files, although their filenames occur in final scripts/network tables.

## miRBase

The original miRge command uses `-db mirbase`, and scripts refer to `mature.fa`. The actual mature.fa file and its exact release/checksum were not recovered. Do not infer the exact release from the generic miRBase citation alone.

## ComBat_seq

Historical circRNA notebooks contain ComBat_seq, but no evidence recovered here demonstrates that it generated the final circRNA DE tables. The current manuscript/repository workflow should therefore omit it unless an executable provenance chain proves otherwise.
