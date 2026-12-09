#!/bin/bash
# Streams GTDB's all-genome marker gene archives once and keeps the candidates' records
# (candidates.tsv and, if present, cpr/candidates.tsv of the bench dir).
# Usage: extract_truth.sh <bench dir> <GTDB release dir>
set -euo pipefail
S=$(dirname "$(readlink -f "$0")")
B=${1:?bench dir}
G=${2:?GTDB release dir}
mkdir -p "$B/truth"
cat "$B/candidates.tsv" $( [ -e "$B/cpr/candidates.tsv" ] && echo "$B/cpr/candidates.tsv" ) \
  | cut -f2 | grep -v '^gtdb_accession$' | sort -u > "$B/truth/wanted.txt"
for a in "$G"/genomic_files_all/ar53_marker_genes_all_r*.tar.gz "$G"/genomic_files_all/bac120_marker_genes_all_r*.tar.gz; do
  echo "$(date +%T) $a"
  tar -I 'pigz -p 2' -xf "$a" --to-command="perl $S/truth_filter.pl $B/truth/wanted.txt $B/truth"
done
echo "$(date +%T) done"
