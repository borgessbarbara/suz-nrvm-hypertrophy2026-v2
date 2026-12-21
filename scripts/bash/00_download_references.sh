#!/usr/bin/env bash
# Stage 00 - download and verify the references.
#
#   Genome   Ensembl GRCr8 primary assembly, chromosomes 1-20, X, Y, MT,
#            joined from Ensembl's per-chromosome files.
#   GTF      Ensembl GRCr8 annotation of the active release.
#   miRge3   miRge3.0 rat library (SourceForge), unpacked to <lib>/rat/.
#
# Every download is checked against the checksums its source publishes
# (Ensembl CHECKSUMS, miRge3 md5sum.txt). The md5 and source URL of each
# finished file are written to references/reference_checksums.tsv.
#
# Files that already exist are not downloaded again.
#
# Usage:  bash scripts/bash/00_download_references.sh
# Env:    ENSEMBL_RELEASE  release to use (default: active row of
#                          metadata/reference_release.tsv)
#         REF_DIR          reference directory (default: references/)
#         GENOME_FASTA, GTF_FILE, MIRGE_LIB   override single paths
#         CHROMOSOMES      chromosome list (default: 1-20 X Y MT)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

if [ "${1:-}" = "--help" ] || [ "${1:-}" = "-h" ]; then
  sed -n '2,20p' "$0"; exit 0
fi

REL_FILE="$REPO_ROOT/metadata/reference_release.tsv"
if [ -n "${ENSEMBL_RELEASE:-}" ]; then
  RELEASE="$ENSEMBL_RELEASE"
else
  RELEASE="$(awk -F'\t' 'NR>1 && tolower($2) ~ /^(yes|true|1)$/ {print $1; exit}' "$REL_FILE")"
fi
[ -n "$RELEASE" ] || { echo "[ERROR] no active release in $REL_FILE" >&2; exit 1; }

REF_DIR="${REF_DIR:-$REPO_ROOT/references}"
GENOME_FASTA="${GENOME_FASTA:-$REF_DIR/Rattus_norvegicus.GRCr8.dna.primary_assembly.fa}"
GTF_FILE="${GTF_FILE:-$REF_DIR/Rattus_norvegicus.GRCr8.${RELEASE}.gtf}"
MIRGE_LIB="${MIRGE_LIB:-$REF_DIR/miRge3_Lib}"
CHROMOSOMES="${CHROMOSOMES:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 X Y MT}"
CHECKSUM_TABLE="$REF_DIR/reference_checksums.tsv"

ENSEMBL="https://ftp.ensembl.org/pub/release-${RELEASE}"
DNA_URL="$ENSEMBL/fasta/rattus_norvegicus/dna"
GTF_URL="$ENSEMBL/gtf/rattus_norvegicus"
GTF_NAME="Rattus_norvegicus.GRCr8.${RELEASE}.gtf.gz"
MIRGE_URL="https://sourceforge.net/projects/mirge3/files/miRge3_Lib"

mkdir -p "$REF_DIR" "$(dirname "$GENOME_FASTA")" "$(dirname "$GTF_FILE")" "$MIRGE_LIB"
WORK="$(mktemp -d "$REF_DIR/.download.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

echo "[INFO] Ensembl release : $RELEASE"
echo "[INFO] genome          : $GENOME_FASTA"
echo "[INFO] GTF             : $GTF_FILE"
echo "[INFO] miRge3 library  : $MIRGE_LIB"

download() {
  local url="$1" out="$2"
  echo "[INFO] downloading $url"
  if command -v curl >/dev/null 2>&1; then
    curl --fail --location --retry 3 --silent --show-error -o "$out" "$url"
  else
    wget --tries=3 -O "$out" "$url"
  fi
}

ensembl_check() {
  local checksums="$1" file="$2" name="$3"
  local expected actual
  expected="$(awk -v f="$name" '$3 == f {print $1" "$2}' "$checksums")"
  [ -n "$expected" ] || { echo "[ERROR] $name is not listed in Ensembl CHECKSUMS" >&2; return 1; }
  actual="$(sum "$file" | awk '{print $1" "$2}')"
  if [ "$actual" != "$expected" ]; then
    echo "[ERROR] checksum mismatch for $name (Ensembl $expected, downloaded $actual)" >&2
    return 1
  fi
  echo "[INFO]   checksum ok: $name"
}

record() {
  local file="$1" source="$2" verified="$3"
  [ -f "$CHECKSUM_TABLE" ] || printf 'file\tmd5\tsource\tverified_against\tdate\n' > "$CHECKSUM_TABLE"
  awk -F'\t' -v f="$(basename "$file")" 'NR == 1 || $1 != f' "$CHECKSUM_TABLE" > "$WORK/table"
  printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "$file")" "$(md5sum "$file" | awk '{print $1}')" \
    "$source" "$verified" "$(date +%F)" >> "$WORK/table"
  mv "$WORK/table" "$CHECKSUM_TABLE"
}

# Genome
if [ -s "$GENOME_FASTA" ]; then
  echo "[INFO] genome present, not downloaded"
else
  download "$DNA_URL/CHECKSUMS" "$WORK/CHECKSUMS_dna"
  : > "$WORK/genome.fa"
  for chr in $CHROMOSOMES; do
    name="Rattus_norvegicus.GRCr8.dna.primary_assembly.${chr}.fa.gz"
    download "$DNA_URL/$name" "$WORK/$name"
    ensembl_check "$WORK/CHECKSUMS_dna" "$WORK/$name" "$name"
    gunzip -c "$WORK/$name" >> "$WORK/genome.fa"
    rm -f "$WORK/$name"
  done
  mv "$WORK/genome.fa" "$GENOME_FASTA"
  record "$GENOME_FASTA" "$DNA_URL/Rattus_norvegicus.GRCr8.dna.primary_assembly.{$(echo $CHROMOSOMES | tr ' ' ',')}.fa.gz" \
    "Ensembl CHECKSUMS (each chromosome)"
  echo "[INFO] genome ready: $(grep -c '^>' "$GENOME_FASTA") sequences"
fi

# GTF
if [ -s "$GTF_FILE" ]; then
  echo "[INFO] GTF present, not downloaded"
else
  download "$GTF_URL/CHECKSUMS" "$WORK/CHECKSUMS_gtf"
  download "$GTF_URL/$GTF_NAME" "$WORK/$GTF_NAME"
  ensembl_check "$WORK/CHECKSUMS_gtf" "$WORK/$GTF_NAME" "$GTF_NAME"
  gunzip -c "$WORK/$GTF_NAME" > "$GTF_FILE"
  record "$GTF_FILE" "$GTF_URL/$GTF_NAME" "Ensembl CHECKSUMS"
  echo "[INFO] GTF ready"
fi

# miRge3.0 rat library
if [ -d "$MIRGE_LIB/rat" ]; then
  echo "[INFO] miRge3 rat library present, not downloaded"
else
  download "$MIRGE_URL/md5sum.txt/download" "$WORK/md5sum.txt"
  download "$MIRGE_URL/rat.tar.gz/download" "$WORK/rat.tar.gz"
  expected="$(awk '$2 == "rat.tar.gz" {print $1}' "$WORK/md5sum.txt")"
  actual="$(md5sum "$WORK/rat.tar.gz" | awk '{print $1}')"
  if [ -z "$expected" ] || [ "$actual" != "$expected" ]; then
    echo "[ERROR] miRge3 rat library md5 mismatch (published '$expected', downloaded $actual)" >&2
    exit 1
  fi
  echo "[INFO]   checksum ok: rat.tar.gz"
  record "$WORK/rat.tar.gz" "$MIRGE_URL/rat.tar.gz/download" "miRge3 md5sum.txt"
  tar -xzf "$WORK/rat.tar.gz" -C "$MIRGE_LIB"
  [ -d "$MIRGE_LIB/rat" ] || { echo "[ERROR] rat.tar.gz did not unpack to rat/" >&2; exit 1; }
  echo "[INFO] miRge3 rat library ready: $MIRGE_LIB/rat"
fi

echo "[INFO] references complete; checksums in $CHECKSUM_TABLE"
