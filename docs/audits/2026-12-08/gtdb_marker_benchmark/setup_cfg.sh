#!/bin/bash
# Writes the benchmark's MATAFILER config and builds the 168 marker HMMs with the
# repository's own installer from the downloaded libraries.
set -euo pipefail
B=${1:?bench dir}
R=${2:?MATAFILER4 repo}
HMMBIN=${3:?dir with hmmsearch}
cat > "$B/bench.cfg" <<EOF
MFLRDir	$R
BINDir	$R/bin
DBDir	$B/db
Rpath	R
CONDcmd	true
CONDA	shell hook
CONDAbaseEnv	base
Rscript	Rscript
hmmsearch	$HMMBIN/hmmsearch
GTDBmarkerHMMs	$B/markerHMMs
EOF
perl "$R/helpers/install/gtdbMarkerHMMs.pl" -config "$B/bench.cfg" -o "$B/markerHMMs" \
  --pfam "$B/libs/Pfam-A.hmm.gz" --tigrfam "$B/libs/TIGRFAMs_15.0_HMM.LIB.gz" --force
cat "$B/markerHMMs/VERSION"
ls "$B/markerHMMs/pfam" | wc -l; ls "$B/markerHMMs/tigrfam" | wc -l
