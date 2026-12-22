#!/bin/bash
# S2.16b measurement script (rows B5a, B11), outside src/ and apps/: the eight reference runs of reference_hashes_s2.tsv (dna and genome-like, Core and Full, 10^8 and 5 x 10^8) made with the package's OWN steps (s2.sh chain, scale500, libsais, refs, check)
# on the new build, one at a time, containers deleted when their hashes are recorded; then `s2.sh refs` writes the table into a scratch file and `cmp` says whether it is the committed one byte for byte; the checker's gate I3 is read from `s2.sh check`.
# The programs are those of the environment: S1B_BENCH, S1B_EMPROTO, S2_ENGINE (the three published builds of the change), S2_SA_CHECK (the libsais comparison program of the maintainer step, built from analysis/s2/gate_s215/g2_sa_check.c).
#   usage: run_refs.sh DATA_DIR [LOG]        rerun: the same command (a chain that is in the data directory is rerun with --rebuild by deleting its runs/ directory first)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PK=$(cd "$HERE/../../s1b-handoff" && pwd)
D=${1:?data dir}; LOG=${2:-/dev/stdout}
S2=$PK/s2.sh
log() { echo "$(date -u +%H:%M:%S) $*" >> "$LOG"; }
log "start: the eight reference runs"
log "dna 5x10^8 Full (chain with the reader, Resume on, as the reference table was made)"
$S2 chain --n 500m --kind dna --profile full --reader yes --resume on --data "$D" >> "$LOG" 2>&1
$S2 libsais --n 500m --kind dna --data "$D" >> "$LOG" 2>&1
$S2 clean --n 500m --kind dna --data "$D" --keep-text >> "$LOG" 2>&1
log "scale500: dna Core, genome Full and Core"
$S2 scale500 --kinds dna --profiles core --data "$D" >> "$LOG" 2>&1
$S2 scale500 --kinds genome --profiles full,core --data "$D" >> "$LOG" 2>&1
log "10^8: dna and genome, Full and Core"
for k in dna genome; do for p in full core; do
  $S2 chain --n 100m --kind $k --profile $p --data "$D" >> "$LOG" 2>&1
  [ $k = dna ] && $S2 libsais --n 100m --kind dna --profile $p --data "$D" >> "$LOG" 2>&1
  $S2 clean --n 100m --kind $k --profile $p --data "$D" --keep-text >> "$LOG" 2>&1
done; done
log "refs"
$S2 refs --data "$D" --out "$D/reference_hashes_s2.new.tsv" >> "$LOG" 2>&1
if cmp "$D/reference_hashes_s2.new.tsv" "$PK/reference_hashes_s2.tsv" >> "$LOG" 2>&1; then log "B5a: the table written from these runs equals the committed reference_hashes_s2.tsv byte for byte"; else log "B5a: the table DIFFERS from the committed one"; fi
$S2 form --data "$D" >> "$LOG" 2>&1
$S2 check --data "$D" > "$D/check_all.txt" 2>&1
log "check exit code $?"
grep -E 'I3|RESULT|SUMMARY' "$D/check_all.txt" >> "$LOG"
log "ALLDONE"
