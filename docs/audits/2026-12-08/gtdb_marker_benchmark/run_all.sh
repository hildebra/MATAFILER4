#!/bin/bash
# Hold-out benchmark of secScripts/assemblies/gtdbMarkers.pl against GTDB's own marker gene
# calls (see ../gtdb_marker_benchmark.md for the design and the 2026-12-08 results).
#
# Usage: run_all.sh <work dir> <GTDB release dir> <bin dir with prodigal and hmmsearch>
# Optional environment:
#   LOCK=<file>         hold this flock lock around every CPU-heavy step (shared build lock)
#   STRAINS=<tsv>       extra local genomes: a table with columns accession and file
#   STRAIN_DIR=<dir>    folder of the STRAINS files
#   JOBS=6              parallel genome runs
# The GTDB release dir needs <set>_metadata_r*.tsv.gz and genomic_files_all/<set>_marker_genes_all_r*.tar.gz
# (set = bac120, ar53). Downloads: Pfam 33.1 and TIGRFAMs 15.0 (~370 MB), ~450 genomes (~420 MB).
# Needs wget, pigz, GNU tar, prodigal 2.6.3, HMMER 3; about 1.5 h on 6 cores.
set -euo pipefail
S=$(dirname "$(readlink -f "$0")")
R=$(readlink -f "$S/../../../..")
B=${1:?work dir}; G=${2:?GTDB release dir}; BIN=${3:?bin dir}
LOCK=${LOCK:-}
locked() { if [ -n "$LOCK" ]; then flock "$LOCK" "$@"; else "$@"; fi; }
mkdir -p "$B"

# 1. marker HMMs: libraries, then the 168 models with MATAFILER4's own installer
bash "$S/get_hmms.sh" "$B"
bash "$S/setup_cfg.sh" "$B" "$R" "$BIN"

# 2. held-out genomes: 2 representatives per bacterial phylum, 4 per archaeal phylum,
#    20 more Patescibacteriota (CPR), and the optional local strains
STR=(); [ -n "${STRAINS:-}" ] && STR=(-strains "$STRAINS" -strainDir "$STRAIN_DIR")
[ -s "$B/candidates.tsv" ] || perl "$S/select_genomes.pl" -gtdb "$G" "${STR[@]}" > "$B/candidates.tsv"
[ -s "$B/selected.tsv" ] || perl "$S/download_genomes.pl" -in "$B/candidates.tsv" -out "$B" -perBac 2 -perAr 4
if [ ! -s "$B/cpr/selected.tsv" ]; then
  mkdir -p "$B/cpr"
  perl "$S/select_genomes.pl" -gtdb "$G" -candidates 40 -seed 43 -phylum Patescibacteriota -set cpr \
    -exclude "$B/selected.tsv" > "$B/cpr/candidates.tsv"
  perl "$S/download_genomes.pl" -in "$B/cpr/candidates.tsv" -out "$B/cpr" -perBac 20
  for f in "$B"/cpr/genomes/*.fna.gz; do ln -sf "$f" "$B/genomes/"; done
  tail -n +2 "$B/cpr/selected.tsv" >> "$B/selected.tsv"
fi

# 3. truth: GTDB's marker genes of these genomes
if [ ! -d "$B/truth/by_genome" ]; then
  locked bash "$S/extract_truth.sh" "$B" "$G"
  perl "$S/split_truth.pl" "$B/truth"
fi

# 4. gene calling + gtdbMarkers.pl, two scenarios
bash "$S/run_locked.sh" "$B" "$R" "$BIN/prodigal" genome,frag 60 "$LOCK"

# 5. scores and diagnostics
perl "$S/score.pl" -bench "$B" -repo "$R"
for x in genome frag; do
  perl "$S/diag_fn.pl" -bench "$B" -scen $x -hmmsearch "$BIN/hmmsearch" > "$B/score/diag_fn_$x.tsv"
done
perl "$S/fp_margin.pl" "$B" genome > "$B/score/fp_margin_genome.txt"
# The competition variant applies GTDB-Tk's competition to the tables of extractor version 1
# (MATAF4 <= 4.2.24, which had none; version 2 competes itself): V1_VARIANT=1 with such a checkout.
if [ -n "${V1_VARIANT:-}" ]; then
  locked perl "$S/compete.pl" -bench "$B" -scenarios genome -hmmsearch "$BIN/hmmsearch" -cpu "${JOBS:-6}"
  perl "$S/score.pl" -bench "$B" -repo "$R" -scenarios genome -table GTDBmg_compete -tag _compete
  perl "$S/winners.pl" "$B" genome > "$B/score/competition_winners_genome.tsv"
fi
echo "Results in $B/score/"
