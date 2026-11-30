#!/usr/bin/env bash
# The machine drift control of the sessions of S2.5b (the libsais single-thread SA build of dna_10m, 5 fresh processes; the S1 reference is 0.328 s; a median more than 10 % away is "drift"). It brackets every timing session: run it before and after.
#   usage: drift_s25b.sh <label>     environment: LIBSAIS_BIN (default /tmp/stbench/b9/sa_bench_libsais), D (bench dir, default /tmp/stbench), DRIFT_OUT (default analysis/bench/results_s25b_drift.tsv next to this script)
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
D=${D:-/tmp/stbench}; LIBSAIS_BIN=${LIBSAIS_BIN:-/tmp/stbench/b9/sa_bench_libsais}; OUT=${DRIFT_OUT:-$HERE/results_s25b_drift.tsv}
label=${1:?label}
echo "load $(cut -d' ' -f1-3 /proc/loadavg) at $(date -u +%H:%M:%SZ)"
vals=()
for i in 1 2 3 4 5; do
  v=$("$LIBSAIS_BIN" "$D/data/dna_10m.txt" "$D/queries/dna_10m" | awk -F'\t' '$1=="R" && $2=="build" && $3=="time" {print $4; exit}')
  vals+=("$v")
done
printf '%s\n' "${vals[@]}" | sort -g | awk -v l="$label" -v ref=0.328 '{a[NR]=$1} END {m=a[int((NR+1)/2)]; r=m/ref; d=(r<0.9||r>1.1)?"drift":"ok"; printf "%s\t%s\tlibsais_dna_10m_build_s\t%.4f\t%.4f\t%.4f\t%.3f\t%s\n", strftime("%Y-%m-%dT%H:%M:%SZ", systime(), 1), l, m, a[1], a[NR], r, d}' | tee -a "$OUT"
