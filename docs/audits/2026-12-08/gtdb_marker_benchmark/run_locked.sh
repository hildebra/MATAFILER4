#!/bin/bash
# Runs the benchmark in batches; with a lock file, each batch holds that lock (flock), so other
# CPU-heavy jobs on the machine can take turns between batches.
# Usage: run_locked.sh <bench dir> <repo> <prodigal> <scenarios> <batch size> [lock file]
S=$(dirname "$(readlink -f "$0")")
B=$1; R=$2; P=$3; SC=$4; N=$5; LOCK=${6:-}
locked() { if [ -n "$LOCK" ]; then flock "$LOCK" "$@"; else "$@"; fi; }
while true; do
  todo=$(perl "$S/run_bench.pl" -bench "$B" -repo "$R" -prodigal "$P" -scenarios "$SC" -dry 2>/dev/null | grep -o '^[0-9]*')
  echo "$(date +%T) ${todo:-0} runs left" >> "$B/run.log"
  [ "${todo:-0}" -eq 0 ] && break
  [ "${todo}" = "${prev:-}" ] && { echo "no progress, stopping" >> "$B/run.log"; break; }
  prev=$todo
  locked perl "$S/run_bench.pl" -bench "$B" -repo "$R" -prodigal "$P" -jobs "${JOBS:-6}" \
    -scenarios "$SC" -limit "$N" >> "$B/run.log" 2>&1
done
echo "$(date +%T) all runs done" >> "$B/run.log"
