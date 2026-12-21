# Reference paths shared by every bash stage and suz_pipeline.bash.
# Sourced, not executed. Each value can be set in the environment first.
#
#   ENSEMBL_RELEASE  default: the active row of metadata/reference_release.tsv
#   REF_DIR          default: references/
#   GENOME_FASTA     GRCr8 primary assembly, chromosomes only
#   GTF_FILE         Ensembl chromosome-only annotation (.chr.gtf)
#   MIRGE_LIB        miRge3.0 library directory (holds rat/)

_SUZ_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

if [ -z "${ENSEMBL_RELEASE:-}" ]; then
  ENSEMBL_RELEASE="$(awk -F'\t' 'NR>1 && tolower($2) ~ /^(yes|true|1)$/ {print $1; exit}' \
                     "$_SUZ_REPO/metadata/reference_release.tsv")"
fi
if [ -z "$ENSEMBL_RELEASE" ]; then
  echo "[ERROR] no active release in metadata/reference_release.tsv" >&2
  exit 1
fi

RELEASE="$ENSEMBL_RELEASE"
REF_DIR="${REF_DIR:-$_SUZ_REPO/references}"
GENOME_FASTA="${GENOME_FASTA:-$REF_DIR/Rattus_norvegicus.GRCr8.dna.primary_assembly.fa}"
GTF_FILE="${GTF_FILE:-$REF_DIR/Rattus_norvegicus.GRCr8.${RELEASE}.chr.gtf}"
MIRGE_LIB="${MIRGE_LIB:-$REF_DIR/miRge3_Lib}"

export ENSEMBL_RELEASE RELEASE REF_DIR GENOME_FASTA GTF_FILE MIRGE_LIB
