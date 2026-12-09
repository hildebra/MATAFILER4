#!/bin/bash
# Downloads the Pfam 33.1 and TIGRFAMs 15.0 libraries (the releases of GTDB's marker HMMs),
# Pfam 33.1's Pfam-A.hmm.dat (clans and nesting, read by gtdbMarkerHMMs.pl from MATAF4 4.2.25)
# and the Pfam 33.1 clan table (read by compete.pl) into $1/libs.
set -euo pipefail
B=${1:?bench dir}
mkdir -p "$B/libs"
cd "$B/libs"
for u in \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.gz \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.dat.gz \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.clans.tsv.gz \
  https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.LIB.gz ; do
  f=$(basename "$u")
  if [ -s "$f" ] && gzip -t "$f" 2>/dev/null; then echo "have $f"; continue; fi
  wget -q -c "$u" -O "$f"
  gzip -t "$f"
  echo "got $f $(du -h "$f" | cut -f1)"
done
