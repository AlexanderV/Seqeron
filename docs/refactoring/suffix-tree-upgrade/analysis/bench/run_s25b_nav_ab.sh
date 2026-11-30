#!/bin/bash
# the navigator rows of work package S2.5b (the rule of the orchestrator's verification of S2.3 and the lessons of S2.5: arms base (the S1 head 56456a72), base2 (a second copy of base: the null), s24 (the S2.4 head 854a7226) and new (the code under test),
# the order rotated every round, one process per arm and round; the figure is the per-process minimum of the warm calls (summarize_s25b_nav.py reads the rows).
# Builds (apps/SuffixTree.Esa.Bench of each head with the one --container patch of s25b_base_container.patch; the working tree has the option): $W/bin_base_c, $W/bin_base2_c (a copy of bin_base_c), $W/bin_s24_c, $W/bin_new.
# EXTRA = "name=dir ..." adds arms (the variants of a lever screening), ARMS lists the arms that run.
# usage: run_s25b_nav_ab.sh <op: anchors|mem|mum> <rounds> <out.tsv> <backing: mem|container> <input name: dna_10m|rep_10m|...> [container path]   (CALLS = calls per process, default 40; ARMS = a subset of "base base2 s24 new", default all)
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
unset DOTNET_GCHeapHardLimit
D=${SEQERON_BENCH_DIR:-/tmp/stbench}; W=${S25_DIR:-/tmp/stbench/s25}
op=$1; rounds=$2; out=$3; backing=$4; name=$5; cont=$6
declare -A dir=([base]=bin_base_c [base2]=bin_base2_c [s24]=bin_s24_c [new]=${NEW_DIR:-bin_new})
for kv in ${EXTRA:-}; do dir[${kv%%=*}]=${kv#*=}; done   # EXTRA="v1=bin_v1 v2=bin_v2": more arms (variants of the code under test), named in ARMS as well
arms=(${ARMS:-base base2 s24 new})
n=${#arms[@]}
extra=""
if [ "$backing" = "container" ]; then extra="--container $cont"; fi
: > $out
for r in $(seq 1 $rounds); do
  for k in $(seq 0 $((n - 1))); do
    a=${arms[$(( (k + r - 1) % n ))]}
    # the order of the round is a rotation of the arms (the rotation moves by one each round, the direction flips every n rounds)
    [ $(( ((r - 1) / n) % 2 )) -eq 1 ] && a=${arms[$(( (n - 1 - k + r - 1) % n ))]}
    txt=$(dotnet $W/${dir[$a]}/SuffixTree.Esa.Bench.dll nav --input $D/data/$name.txt $extra --name $name --queries $D --op $op --min-length 20 --calls ${CALLS:-40} --ukkonen false 2>&1)
    v=$(echo "$txt" | grep -E "${op}_(warm|steady)_median_s|${op}_results|${op}_checksum" | tr "\n" "|")
    echo -e "$r\t$a\t$v" >> $out
  done
done
echo done >> $out
