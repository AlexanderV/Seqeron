#!/usr/bin/env bash
# Work item D1 of S2.5c: one abapp cell, many processes per arm, the arms interleaved in chunks (ab, null, ab, null, ...) so that a slow period of the machine falls on both; the libsais drift control brackets the session.
#   usage: run_s25c_d1.sh <rows dir> <cell input:kind:threads> <chunks> <processes per chunk> <label>
#   environment: BASE (the S1 head build), NEW (the code under test), ABAPP, CONT, PAT as for run_s24_ab.sh; PASSES (4) and SECS (0.6) as in the sessions of S2.4 - S2.5b.
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
rows=${1:?rows dir}; cell=${2:?cell}; chunks=${3:?chunks}; per=${4:?processes per chunk}; label=${5:?label}
export PROCS=$per PASSES=${PASSES:-4} SECS=${SECS:-0.6} ROWS=$rows
mkdir -p "$rows"
DRIFT_OUT=${DRIFT_OUT:-$rows/drift.tsv} "$HERE/drift_s25b.sh" "${label}_start"
for c in $(seq 1 "$chunks"); do
  if [ $((c % 2)) -eq 1 ]; then order="ab null"; else order="null ab"; fi
  for mode in $order; do
    "$HERE/run_s24_ab.sh" "$mode" "$cell"
  done
done
DRIFT_OUT=${DRIFT_OUT:-$rows/drift.tsv} "$HERE/drift_s25b.sh" "${label}_end"
echo "done $label"
