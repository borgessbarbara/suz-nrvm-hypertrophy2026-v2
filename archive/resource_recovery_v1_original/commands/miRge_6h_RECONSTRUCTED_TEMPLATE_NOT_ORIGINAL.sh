# RECONSTRUCTED TEMPLATE — not recovered as the original command.
# It mirrors the surviving 24 h miRge3.0 command and the known 6 h sample names.
# For raw miRge quantification all eight 6 h FASTQs are listed; final DE excludes SQ5_mi and SQ6_mi.
# Bárbara should compare this against server shell history/run.log before treating it as exact provenance.

miRge3.0 \
  -s H1_mi.fastq.gz,SQ13_mi.fastq.gz,SQ1_mi.fastq.gz,SQ5_mi.fastq.gz,H2_mi.fastq.gz,SQ14_mi.fastq.gz,SQ2_mi.fastq.gz,SQ6_mi.fastq.gz \
  -lib /PATH/TO/miRge3_Lib \
  -on rat \
  -db mirbase \
  -o /PATH/TO/output_6NE \
  -a AGATCGGAAGAGCACACGTCT \
  -g GTTCAGAGTTCTACAGTCCGACGATC \
  -cpu 8 \
  -dex \
  -mdt DESmetadata_6h.csv \
  -mEC
