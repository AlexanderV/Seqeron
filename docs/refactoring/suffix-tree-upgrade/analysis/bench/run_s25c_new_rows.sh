#!/usr/bin/env bash
# The new rows of the ADR-005 S2.5 gate (work package S2.5c; the method of results_s25_new_rows.txt): fresh processes of the Bench app (nav --op mem | link), arms alternated, page cache warm (the containers were written or read just before).
#   mem <rounds>      MEM of the 100 kbp query on dna_10m, in memory, min length 20, 40 calls per process: the S1 head (base, $W/bin_base_c) and the code (new, $W/bin_new); gate: within 1.0x of the S1 row (0.109 s cold, 0.066 s steady)
#   open <rounds>     the container of dna_10m without RMQ (the S1 builder: $W/work_dna_10m/out.sesa) and with RMQ ($W/work_rmq_dna_10m/out.sesa, built by the code with --rmq true) read through nav --container --op mem: Open, the pyramid build, the first pack
#   link <rounds>     RssAnon of the first suffix-link call over a file-backed container of dna_100m ($W/work_dna_100m/out.sesa without RMQ, $W/work_rmq_dna_100m/out.sesa with); gate: at most 120 MB
#   usage: run_s25c_new_rows.sh <mem|open|link> <rounds> <out file>      environment: W (default /tmp/stbench/s25), D (default /tmp/stbench)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
unset DOTNET_GCHeapHardLimit
D=${D:-/tmp/stbench}; W=${W:-/tmp/stbench/s25}
what=$1; rounds=$2; out=$3
: > "$out"
bench() { dotnet "$W/$1/SuffixTree.Esa.Bench.dll" "${@:2}" 2>&1; }
for r in $(seq 1 "$rounds"); do
  case $what in
    mem)
      arms=(base new); [ $((r % 2)) -eq 0 ] && arms=(new base)
      for arm in "${arms[@]}"; do
        dir=bin_new; [ $arm = base ] && dir=bin_base_c
        bench $dir nav --input "$D/data/dna_10m.txt" --name dna_10m --queries "$D" --op mem --min-length 20 --calls 40 --ukkonen false | grep -E "mem_(first_call|steady_median|warm_median)_s|mem_results|mem_checksum" | sed "s/^/$arm\t/" >> "$out"
      done ;;
    open)
      arms=(plain rmq); [ $((r % 2)) -eq 0 ] && arms=(rmq plain)
      for arm in "${arms[@]}"; do
        c=$W/work_dna_10m/out.sesa; [ $arm = rmq ] && c=$W/work_rmq_dna_10m/out.sesa
        bench bin_new nav --input "$D/data/dna_10m.txt" --container "$c" --name dna_10m --queries "$D" --op mem --min-length 20 --calls 10 --ukkonen false | grep -E "build_esa_s|pack_build_s|pack_bytes_per_char|peak_rss_hwm|pyramid_build_s" | sed "s/^/$arm\t/" >> "$out"
      done ;;
    link)
      arms=(plain rmq); [ $((r % 2)) -eq 0 ] && arms=(rmq plain)
      for arm in "${arms[@]}"; do
        c=$W/work_dna_100m/out.sesa; [ $arm = rmq ] && c=$W/work_rmq_dna_100m/out.sesa
        bench bin_new nav --op link --container "$c" --name dna_100m | sed "s/^/$arm\t/" >> "$out"
      done ;;
    *) echo "unknown $what" >&2; exit 2 ;;
  esac
done
echo "done $what $rounds" >> "$out"
