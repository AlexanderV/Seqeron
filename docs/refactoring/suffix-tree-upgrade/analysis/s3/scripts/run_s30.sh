#!/usr/bin/env bash
# ST-S3 work package S3-0: runs the registered measurements, one job at a time, on the idle machine. A job whose result file ends with "# done" is skipped, so the script can be
# started again after the machine restarted (it kills background jobs now and then): `nohup scripts/run_s30.sh <work dir> &`.
#
#   <work dir>  the directory that scripts/build_probe.sh built into (it holds bin/S3Probe.dll); the inputs are the generated texts under $SEQERON_BENCH_DIR/data
#   results     analysis/s3/results/<job>.tsv (small files; a "# command" line, the rows, "# done")
#
# Environment: export PATH="$PATH:$DOTNET_ROOT" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=<bench directory>. The build server is shut down before every job.
set -u
WORK=${1:?usage: run_s30.sh <work dir> [job-prefix]}
ONLY=${2:-}
HERE=$(cd "$(dirname "$0")/.." && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
OUT="$HERE/results"
BIN="$WORK/bin"
CORPUS="$REPO/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/mummer_suite_mgaps_real_oracle.jsonl.gz"
mkdir -p "$OUT" "$WORK/work"
export DOTNET_gcServer=0
for v in $(env | grep -o '^DOTNET_[A-Za-z_]*' | grep -v -e DOTNET_ROOT -e DOTNET_CLI_TELEMETRY_OPTOUT -e DOTNET_NOLOGO -e DOTNET_gcServer); do unset "$v"; done

job() {
  local name=$1; shift
  if [ -n "$ONLY" ] && [[ "$name" != "$ONLY"* ]]; then return; fi
  if [ -s "$OUT/$name.tsv" ] && tail -n 1 "$OUT/$name.tsv" | grep -q '^# done'; then echo "skip $name"; return; fi
  dotnet build-server shutdown >/dev/null 2>&1
  sleep 3
  echo "== $name: $*  (load $(cut -d' ' -f1 /proc/loadavg))"
  {
    echo "# probe built from the head $(cat "$BIN/HEAD.txt")"
    echo "# load average before the job $(cut -d' ' -f1-3 /proc/loadavg)"
    dotnet "$BIN/S3Probe.dll" "$@" 2>&1
    echo "# exit code $?"
    echo "# load average after the job $(cut -d' ' -f1-3 /proc/loadavg)"
    echo "# done"
  } > "$OUT/$name.tmp"
  mv "$OUT/$name.tmp" "$OUT/$name.tsv"
}

job ms_self ms-self --cases 2000
job smem smem --cases 100000
job corpus corpus --file "$CORPUS"
for p in 1 2 3; do job strand_1e7_p$p strand --text dna_10m.txt --reps 7; done
for p in 1 2 3; do job ms_1e7_mem_p$p ms --text dna_10m.txt --reps 5; done
for p in 1 2 3; do job ms_1e8_mem_p$p ms --text dna_100m.txt --reps 5 --dm 400000 --m-desc01 50000; done
for p in 1 2 3; do job forms_1e7_p$p forms --text dna_10m.txt --reps 7; done
for p in 1 2 3; do job reads_1e8_p$p reads --text dna_100m.txt --reads 20000 --reps 5; done
for p in 1 2 3; do job docs_1e7_p$p docs --text dna_10m.txt --r 24,1000,100000 --what da,docof,list,dc; done
for p in 1 2 3; do job docs_1e8_p$p docs --text dna_100m.txt --r 24,1000,100000 --what da,docof,list,dc; done
job docs_prot docs --text prot_1m.txt --r 50000 --what da,docof,list,dc
job docs_cross_1e7 docs --text dna_10m.txt --r 1000 --what cross,build --reps 3
job docs_cross_prot docs --text prot_1m.txt --r 50000 --what cross
job docs_build_1e8 docs --text dna_100m.txt --r 1000 --what build --reps 3
for p in 1 2 3; do job batch_1e7_mem_p$p batch --text dna_10m.txt --backing mem --work "$WORK/work"; done
for p in 1 2 3; do job batch_1e7_file_p$p batch --text dna_10m.txt --backing file --work "$WORK/work"; done
for p in 1 2 3; do job batch_1e8_mem_p$p batch --text dna_100m.txt --backing mem --work "$WORK/work"; done
for p in 1 2 3; do job batch_1e8_file_p$p batch --text dna_100m.txt --backing file --work "$WORK/work"; done
for p in 1 2 3; do job batch_1e7_mem_sorted_p$p batch --text dna_10m.txt --backing mem --sorted --work "$WORK/work"; done
for p in 1 2 3; do job strand_1e8_p$p strand --text dna_100m.txt --reps 7; done
# added after the run (rows of the container-backed index; see PROGRESS-S3.md "rows added after the run")
for p in 1 2 3; do job ms_1e8_file_p$p ms --text dna_100m.txt --backing file --reps 5 --dm 400000 --m-desc01 50000 --work "$WORK/work"; done
# the extra run of row M1 (the registered 10^7 query symbols in all per size, each query 3.4 x 10^6 symbols, the three algorithms on every start; no timing): started with the program of a second build
for sz in 10m 100m; do job m1x_$sz ms --text dna_$sz.txt --reps 0 --m 3400000 --dm 3400000 --m-desc01 3400000; done
echo "all jobs done"
