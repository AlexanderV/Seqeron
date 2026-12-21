#!/bin/bash
# Entry point of the S2 hand-off package (work package S2.16): the S1 hand-off (s1b.sh) plus what S2 adds, for texts of 3x10^9 symbols and more. It runs INSIDE the Docker image (s1b-docker.sh --entry s2 starts it there) and natively on Linux.
# Nothing is sent anywhere: the results are files in the data directory; the person who runs it returns form.json by hand.
#
#   s2.sh preflight [--n N] [--profile full|core]     the pre-flight of stage s2: the limits of S2 (4-byte container up to 2^32 - 4 symbols, the Structure level up to 2^36, the 32-bit surface up to 2,147,483,590), the disk with the scratch of the
#                                                    Structure level in --work, the memory of the bitmap; REFUSES with numbers
#   s2.sh plan [--n N]                               the disk, RAM and time tables for 5x10^8, 10^9, 3x10^9 and N (estimates are marked)
#   s2.sh gen | build | hash | verify --n N [--kind K]     the S1 steps (s1b.sh): the text, the production build (sesa resume build, Resume on from 10^9), the SHA-256 of the container, the eleven checks of e8-verify --container
#   s2.sh sections --n N [--kind K]                  the SHA-256 and length of every section of the container (s2_sections.py), the Sections level of the reader (the CRC-32C of every section)
#   s2.sh structure --n N [--kind K]                 the Structure level of the reader with its scratch in --work on the data volume (12 bytes a symbol: 36 GB at 3x10^9), under the independent sampler
#   s2.sh queries --n N [--kind K]                   the S1 oracle: a binary search over the container's suffix array and one rolling-hash pass over the text, 1,500 queries (sesa handoff queries --engine false)
#   s2.sh engine --n N [--kind K]                    the production engine over the long surface (EngineGate: count, exists, locate with paging, Traverse, LRS, navigation, SuffixAt / LcpAt / Lcp / Lca) against the same oracle
#   s2.sh chain --n N [--kind K] [--profile full|core] [--reader yes|no]     gen, build, hash, sections, verify, Structure level and engine (--reader yes, the default), queries, form, checker
#   s2.sh fasta --input-fasta FILE [--kind K] [--profile P] [--no-record-table] [--twin auto|yes|no] [--resume auto|on|off]   a real FASTA through the S2.11 ingest (sesa resume build --format fasta): the cleaned text for the oracle, the record table decoded
#                                                    and compared, the same steps as chain; the twin (the container of the cleaned text) when the text is small. With Resume (auto = on from 10^9 letters) a build that was killed is called again with the same command and
#                                                    continues at the stage in flight; the same FASTA and the same --no-record-table are required (another file or option is refused, exit code 5)
#   s2.sh scale500 [--kinds dna,genome] [--profiles full,core]      the local twin of the 3x10^9 run: the chains at 5x10^8, one at a time, containers deleted when their hashes are recorded
#   s2.sh refs [--out FILE] [--source TEXT] [--tag T] [--merge]   writes reference_hashes_s2.tsv from the verified runs of this data directory with the tag T (default: no tag) (container, every section, the libsais row when the maintainer step ran); --merge keeps the rows of other keys
#   s2.sh libsais --n N [--kind dna]                 maintainer, not in the image: the suffix array and the LCP of the container against libsais (S2_SA_CHECK = the program of analysis/s2/gate_s215/g2_sa_check.c)
#   s2.sh perf-cell [--procs 60]                     the 60-process locate-only probe of the cell prot_1m in memory, 4 threads, this head against the S1 head 56456a72 (needs a checkout with the git history and the SDK image), with its null and the host line
#   s2.sh filelist                                   the offline check of the image's file list with the static closure of the published projects, as the wrapper's filelist does (needs the repository checkout)
#   s2.sh tests <set>... | form | check | status | clean   as s1b.sh (form and check read the S2 runs)
# options (anywhere): --data DIR  --kind K (genome)  --n N (decimal suffixes k m g)  --profile full|core (full)  --tag T  --resume auto|on|off (auto: on from 10^9)  --threads T (4)  --fsync true|false (true)  --reader yes|no (yes)
#   --queries yes|no (yes)  --walk auto|full|sample|none (auto)  --walk-limit NODES (10^9)  --traverse64 yes|no (yes: the 64-bit traversal of the whole tree in the engine step)  --rebuild  --kill-after SECONDS  --dry-run  --force-disk  --interval-ms MS (sampler, 100)  --keep-text  --input-fasta FILE  --twin auto|yes|no  --procs N
# exit codes: 0 ok, 2 usage, 3 refused (pre-flight, disk), 4 a step failed, 5 (s2.sh fasta) the state of an interrupted build is not of this FASTA with these options: refused, nothing touched. The chain always ends with the form and the checker, also after a failure.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=s1blib.sh
. "$HERE/s1blib.sh"
# shellcheck source=s2lib.sh
. "$HERE/s2lib.sh"
DATA=${S1B_DATA:-/data}
BENCH=${S1B_BENCH:-/opt/s1b/bin/bench/SuffixTree.Esa.Bench.dll}
EMPROTO=${S1B_EMPROTO:-/opt/s1b/bin/emproto/SuffixTree.EmProto.dll}
ENGINE=${S2_ENGINE:-/opt/s1b/bin/enginegate/EngineGate.dll}
SRC=${S1B_SRC:-/src}
KIND=genome; N=; TAG=; PROFILE=full; RESUME=auto; THREADS=4; FSYNC=true; READER=yes; QUERIES=yes; WALK=auto; WALK_LIMIT=1000000000; TRAVERSE64=yes; REBUILD=0; KILL_AFTER=; DRY=0; FORCE_DISK=0; KEEP_TEXT=0
INTERVAL=${S1B_INTERVAL_MS:-100}; HEARTBEAT=${S1B_HEARTBEAT:-30}; FASTA=; RECORD_TABLE=true; TWIN=auto; PROCS=60; KINDS=dna,genome; PROFILES=full,core; OUT=; SOURCE=; FILTER=; POS=(); ALL=0; MERGE=0; CHECK_RUNS=()
CMD=${1:-help}; [ $# -gt 0 ] && shift
while [ $# -gt 0 ]; do
  case $1 in
    --data) DATA=$2; shift 2 ;;
    --kind) KIND=$2; shift 2 ;;
    --n) N=$(size_n "$2"); shift 2 ;;
    --profile) PROFILE=$2; shift 2 ;;
    --tag) TAG=$2; shift 2 ;;
    --resume) RESUME=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --fsync) FSYNC=$2; shift 2 ;;
    --reader) READER=$2; shift 2 ;;
    --queries) QUERIES=$2; shift 2 ;;
    --walk) WALK=$2; shift 2 ;;
    --walk-limit) WALK_LIMIT=$2; shift 2 ;;
    --traverse64) TRAVERSE64=$2; shift 2 ;;
    --interval-ms) INTERVAL=$2; shift 2 ;;
    --kill-after) KILL_AFTER=$2; shift 2 ;;
    --input-fasta) FASTA=$2; shift 2 ;;
    --no-record-table) RECORD_TABLE=false; shift ;;
    --twin) TWIN=$2; shift 2 ;;
    --procs) PROCS=$2; shift 2 ;;
    --kinds) KINDS=$2; shift 2 ;;
    --profiles) PROFILES=$2; shift 2 ;;
    --out) OUT=$2; shift 2 ;;
    --source) SOURCE=$2; shift 2 ;;
    --filter) FILTER=$2; shift 2 ;;
    --run) CHECK_RUNS+=(--run "$2"); shift 2 ;;
    --rebuild) REBUILD=1; shift ;;
    --dry-run) DRY=1; shift ;;
    --force-disk) FORCE_DISK=1; shift ;;
    --keep-text) KEEP_TEXT=1; shift ;;
    --merge) MERGE=1; shift ;;
    --all) ALL=1; shift ;;
    -h|--help) CMD=help; shift ;;
    --*) die "unknown option $1 (s2.sh help)" ;;
    *) POS+=("$1"); shift ;;
  esac
done
case $KIND in genome|dna|rep|prot) ;; *) die "--kind must be genome, dna, rep or prot" ;; esac
case $PROFILE in full|core) ;; *) die "--profile must be full or core" ;; esac
case $READER in yes|no|auto) ;; *) die "--reader must be yes, no or auto" ;; esac
[ "$READER" = auto ] && READER=yes
PSI=true; [ "$PROFILE" = core ] && PSI=false
export S1B_DATA=$DATA S1B_BENCH=$BENCH S1B_EMPROTO=$EMPROTO S1B_SRC=$SRC S2_ENGINE=$ENGINE

step() { echo; echo "==== $* ($(date -u +%H:%M:%SZ))"; }
usage() { sed -n '2,/^set -u$/p' "$0" | sed '$d; s/^# \{0,1\}//'; }
# the tag that s1b.sh sees: the profile first (a Core run is labelled <kind>-n<N>-core), then the user's tag
s1b_tag() { local t=; [ "$PROFILE" = core ] && t=core; [ -n "$TAG" ] && t=${t:+$t-}$TAG; echo "$t"; }
S1B_ARGS=()
setup_run() { # sets LBL RUN WORK TEXT (and the arguments that s1b.sh needs)
  [ -n "$N" ] || die "--n is required for this command"
  local t; t=$(s1b_tag)
  LBL=$(run_label "$KIND" "$N" "$t"); RUN=$DATA/runs/$LBL; WORK=$DATA/work/$LBL; TEXT=$DATA/text/${KIND}_n$N.txt
  S1B_ARGS=(--data "$DATA" --n "$N" --kind "$KIND" --psi "$PSI" --resume "$RESUME" --threads "$THREADS" --fsync "$FSYNC" --interval-ms "$INTERVAL")
  [ -n "$t" ] && S1B_ARGS+=(--tag "$t")
  [ "$FORCE_DISK" = 1 ] && S1B_ARGS+=(--force-disk)
  [ "$DRY" = 1 ] && S1B_ARGS+=(--dry-run)
  return 0
}
s1b_call() { "$HERE/s1b.sh" "$@"; }

write_s2_json() { # the S2 part of the run's description: the form reads it with run.json
  mkdir -p "$RUN"
  local fa="null"
  [ -n "$FASTA" ] && fa=$(printf '{"name": "%s", "bytes": %s, "record_table": %s}' "$(json_escape "$(basename "$FASTA")")" "$(fsize "$FASTA")" "$RECORD_TABLE")
  printf '{"stage": "s2", "profile": "%s", "reader": "%s", "queries": "%s", "walk": "%s", "traverse64": "%s", "input_kind": "%s", "fasta": %s}\n' "$PROFILE" "$READER" "$QUERIES" "$WALK" "$TRAVERSE64" "$([ -n "$FASTA" ] && echo fasta || echo text)" "$fa" > "$RUN/run.s2.json"
}

# run_sampled NAME -- COMMAND...   runs a command under the independent sampler (RssAnon of the process and the disk of the work directory: the container and the scratch); the files are $RUN/NAME.{out,err,rc,series.tsv,sampler.json}
run_sampled() {
  local name=$1; shift; [ "${1:-}" = -- ] && shift
  mkdir -p "$RUN"
  "$@" > "$RUN/$name.out" 2> "$RUN/$name.err" &
  local pid=$! spid killer=
  python3 -I "$HERE/s1b_sampler.py" --pid "$pid" --out "$RUN/$name.series.tsv" --summary "$RUN/$name.sampler.json" --interval-ms "$INTERVAL" --disk-interval-ms "${S1B_DISK_INTERVAL_MS:-1000}" --dir "$WORK" &
  spid=$!
  # S2.17: RS_KILL_AFTER (set by the FASTA step from --kill-after, as s1b.sh does for a text) rehearses a kill of the build
  if [ -n "${RS_KILL_AFTER:-}" ]; then ( sleep "$RS_KILL_AFTER"; kill -9 "$pid" 2> /dev/null && echo "  (--kill-after: SIGKILL sent to $name after $RS_KILL_AFTER s)" ) & killer=$!; fi
  trap 'kill -9 "$pid" 2>/dev/null; kill "$spid" 2>/dev/null; echo "interrupted: run the same command again" >&2; exit 130' INT TERM
  local start last=0 el; start=$(now_s)
  while kill -0 "$pid" 2> /dev/null; do
    sleep 1
    el=$(( $(now_s) - start ))
    if [ "$HEARTBEAT" -gt 0 ] && [ $((el - last)) -ge "$HEARTBEAT" ]; then
      last=$el
      printf '  [%5d s] %s: RssAnon %s MB, work directory %s GB\n' "$el" "$name" "$(tail -1 "$RUN/$name.series.tsv" 2> /dev/null | cut -f2 | awk '{ printf "%.0f", $1 * 1024 / 1e6 }')" "$(tail -1 "$RUN/$name.series.tsv" 2> /dev/null | awk -F'\t' '{ printf "%.1f", ($6 + $7 + $8) / 1e9 }')"
    fi
  done
  wait "$pid"; local rc=$?
  wait "$spid" 2> /dev/null
  [ -n "$killer" ] && { kill "$killer" 2> /dev/null; wait "$killer" 2> /dev/null; }
  trap - INT TERM
  echo "$rc" > "$RUN/$name.rc"
  return "$rc"
}

# ------------------------------------------------------------------------------------------------- plan, preflight
cmd_plan() {
  local n
  echo "S2 plan. MEASURED = taken on the 4-vCPU x86-64 Linux box of the package's author at 10^8 and 5x10^8 (S2.15, S2.16); ESTIMATE = scaled from it, not measured."
  echo
  echo "DISK at the peak of one run (the text + the container, reserved from the start + the larger of the two scratches: the build's, 12 bytes a symbol, removed when the build ends, and the Structure level's in --work, 12 bytes a symbol, 14 above 2^32 - 4):"
  printf '  %-14s %-8s %-8s %-12s %-12s %-12s %-12s %-12s\n' "n" "kind" "profile" "text" "container" "build scratch" "Struct scratch" "total peak"
  local kinds profile
  for n in 100000000 500000000 3000000000 ${N:+$N}; do
    for kinds in genome dna; do
      for profile in full core; do
        printf '  %-14s %-8s %-8s %-12s %-12s %-12s %-12s %-12s\n' "$n" "$kinds" "$profile" "$(human "$n")" "$(human "$(awk -v n="$n" -v c="$(s2_container_bpc "$kinds" "$profile")" 'BEGIN { printf "%.0f", n * c }')")" "$(human $((n * S1B_SCRATCH_BPC)))" "$(human "$(s2_struct_scratch "$n")")" "$(human "$(s2_need_bytes "$n" "$kinds" "$profile")")"
      done
    done
  done
  echo "  (container bytes per symbol: Full dna 13.25, genome-like 13.50, MEASURED at 10^8 and 5x10^8 (13.25); Core = Full - 4 (9.25 MEASURED 5x10^8); peak total = (n x (1 + container) + the larger scratch) x 1.02 + 2 GB: ESTIMATE above 5x10^8)"
  echo
  echo "RAM: the gate of the BUILD is RssAnon <= $S1B_GATE_MB MB at every n (default parameters, four threads); MEASURED (S2.16b): dna 152-168 MB at every size from 10^8 to 10^9; genome-like text 147 MB at 10^8, 284-286 MB at 5x10^8, up to 296.9 MB at 5.2x10^8 (the live memory of PH1's in-RAM sort of the reduced string: the top of the curve), then 154-165 MB from 5.21x10^8 to 10^9; 3x10^9 NOT measured (S2.14b: 140 MB of margin by extrapolation)."
  echo "     The Structure level is the READER's cost, reported and never gated: a bitmap of n / 8 bytes + about 0.3 bytes a symbol of garbage of its readers (MEASURED 80 MB at 10^8, 140 MB at 5x10^8; the S2.8 note: about 1.3 GB at 3x10^9). The engine step: reported."
  echo
  echo "TIME (four threads, PSI on, fsync on, warm cache; the x86-64 box; MEASURED at 5x10^8, ESTIMATE at 3x10^9 = x6 linear plus the geometry that has never run):"
  printf '  %-34s %-18s %-18s %-18s\n' "" "5x10^8" "10^9" "3x10^9"
  printf '  %-34s %-18s %-18s %-18s\n' "build Full" "124 s MEASURED" "4-6 min ESTIMATE" "12-30 min ESTIMATE"
  printf '  %-34s %-18s %-18s %-18s\n' "Structure level" "170 s MEASURED" "6-10 min ESTIMATE" "20-60 min ESTIMATE"
  printf '  %-34s %-18s %-18s %-18s\n' "e8-verify, engine, queries, hash" "see the runbook" "ESTIMATE" "ESTIMATE"
  echo "STEP RULES: --resume auto = on from 10^9 symbols; --reader yes (default) runs the Structure level and the engine at every size up to 2^36 symbols."
}

cmd_preflight() {
  setup_run_quiet
  exec "$HERE/preflight.sh" --stage s2 ${N:+--n "$N"} --kind "$KIND" --profile "$PROFILE" --reader "$READER" ${FASTA:+--fasta-bytes "$(fsize "$FASTA")"}
}
setup_run_quiet() { :; }

# ------------------------------------------------------------------------------------------------- the S1 steps, through s1b.sh
cmd_gen() { setup_run; s1b_call gen "${S1B_ARGS[@]}"; }
cmd_build() {
  setup_run
  [ "$DRY" = 1 ] || write_s2_json
  local extra=(); [ "$REBUILD" = 1 ] && extra+=(--rebuild); [ -n "$KILL_AFTER" ] && extra+=(--kill-after "$KILL_AFTER")
  s1b_call build "${S1B_ARGS[@]}" "${extra[@]}"
}
cmd_hash() {
  setup_run
  step "SHA-256 of the container"
  if [ "$DRY" = 1 ]; then echo "+ sha256sum $WORK/out.sesa > $RUN/container.sha256"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  local t0 sha; t0=$(now_s); sha=$(sha256_of "$WORK/out.sesa")
  printf '%s  %s\n' "$sha" "$(fsize "$WORK/out.sesa")" > "$RUN/container.sha256"
  echo "  $sha  ($(human "$(fsize "$WORK/out.sesa")") in $(( $(now_s) - t0 )) s)"
}

# e8-verify --container, with the scratch of the verifier counted on the disk (the sampler)
cmd_verify() {
  setup_run
  step "e8-verify --container (eleven checks; no in-RAM reference; reads the sections in place)"
  if [ "$DRY" = 1 ]; then echo "+ dotnet $EMPROTO e8-verify --container $WORK/out.sesa --input $TEXT --threads $THREADS --scratch $WORK/vscratch --case $LBL"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  mkdir -p "$WORK/vscratch" "$RUN"
  local t0 rc; t0=$(now_s)
  run_sampled verify.run -- dotnet "$EMPROTO" e8-verify --container "$WORK/out.sesa" --input "$TEXT" --threads "$THREADS" --scratch "$WORK/vscratch" --case "$LBL"; rc=$?
  cp "$RUN/verify.run.out" "$RUN/verify.out"; cp "$RUN/verify.run.err" "$RUN/verify.err"; echo "$rc" > "$RUN/verify.rc"; rm -rf "$WORK/vscratch"
  grep -E "verify_all|verify_wall_s" "$RUN/verify.out" | cut -f4,5,7 | sed 's/^/  /'
  echo "  exit code $rc in $(( $(now_s) - t0 )) s"
  [ "$rc" = 0 ] || { tail -5 "$RUN/verify.err" >&2; return 4; }
}

# ------------------------------------------------------------------------------------------------- the S2 steps
cmd_sections() {
  setup_run
  step "sections: the SHA-256 and length of every section, the CRC-32C of every section by the Sections level of the reader"
  if [ "$DRY" = 1 ]; then echo "+ python3 s2_sections.py hash $WORK/out.sesa > $RUN/sections.tsv"; echo "+ dotnet $BENCH sesa handoff open --container $WORK/out.sesa --level sections --sha true --label $LBL"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  local t0; t0=$(now_s)
  python3 -I "$HERE/s2_sections.py" hash "$WORK/out.sesa" ${S2_CRC_C:+--crc-c "$S2_CRC_C"} > "$RUN/sections.tsv"; local rc=$?
  echo "$rc" > "$RUN/sections.rc"
  awk '$1 != "header" { printf "  %-3s %-13s %14s bytes  %s\n", $1, $2, $4, substr($5, 1, 16) "..." }' "$RUN/sections.tsv"
  dotnet "$BENCH" sesa handoff open --container "$WORK/out.sesa" --level sections --sha true --label "$LBL" > "$RUN/sections_level.out" 2> "$RUN/sections_level.err"; local src=$?; echo "$src" > "$RUN/sections_level.rc"
  awk -F'\t' '$1 == "R" && $3 ~ /^open_(result|sections_s)$/ { printf "  %-22s %s %s\n", $3, $4, $6 }' "$RUN/sections_level.out" | cut -c1-200
  echo "  exit codes: sections $rc, Sections level $src, in $(( $(now_s) - t0 )) s"
  [ "$rc" = 0 ] && [ "$src" = 0 ]
}

cmd_structure() {
  setup_run
  local scratch=$WORK/structure.tmp.d
  step "Structure level of the reader (stage S2: up to $S2_LIMIT_STRUCTURE symbols; scratch in --work on the data volume: $(human "$(s2_struct_scratch "$N")") expected at this size; a bitmap of $(human "$(s2_bitmap "$N")"))"
  if [ "$DRY" = 1 ]; then echo "+ dotnet $BENCH sesa handoff open --container $WORK/out.sesa --level structure --access checked --sha true --work $scratch --label $LBL   (under s1b_sampler.py)"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  local avail need; avail=$(free_bytes_of "$DATA"); need=$(s2_struct_scratch "$N")
  if [ "$FORCE_DISK" = 0 ] && [ "$avail" -lt "$need" ]; then
    echo "REFUSED: the Structure level writes $(human "$need") of scratch (12 bytes a symbol, 14 above 2^32 - 4) into $scratch and $(human "$avail") are free ($(human "$(fsize "$WORK/out.sesa")") of container stay): s2.sh preflight --n $N shows the table; --force-disk goes on at your risk (an IOException, nothing is corrupted)" >&2; return 3
  fi
  rm -rf "$scratch"; mkdir -p "$scratch"
  local t0 rc; t0=$(now_s)
  run_sampled structure -- dotnet "$BENCH" sesa handoff open --container "$WORK/out.sesa" --level structure --access checked --sha true --work "$scratch" --label "$LBL"; rc=$?
  rm -rf "$scratch"
  awk -F'\t' '$1 == "R" && $3 ~ /^open_(result|seconds|structure_s|sections_s|rssanon_peak_mb|structure_scratch_peak_bytes)$/ { printf "  %-34s %s %s\n", $3, $4, $6 }' "$RUN/structure.out" | cut -c1-200
  echo "  exit code $rc in $(( $(now_s) - t0 )) s (0 pass, 3 refused as corrupt, 4 not applicable, 5 an exception the reader does not document); independent sampler: RssAnon peak $(python3 -I -c "import json;print('%.1f MB' % json.load(open('$RUN/structure.sampler.json'))['rssanon_peak_mb'])") (REPORTED for the reader, not the gate of the build)"
  [ "$rc" = 0 ]
}

cmd_queries() {
  setup_run
  step "query set against the S1 oracle (count, exists, locate): a binary search over the container's suffix array and one rolling-hash pass over the text; the engine answers in the next step"
  if [ "$DRY" = 1 ]; then echo "+ dotnet $BENCH sesa handoff queries --container $WORK/out.sesa --input $TEXT --engine false --label $LBL"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  local t0; t0=$(now_s)
  dotnet "$BENCH" sesa handoff queries --container "$WORK/out.sesa" --input "$TEXT" --engine false --label "$LBL" > "$RUN/queries.out" 2> "$RUN/queries.err"
  local rc=$?; echo "$rc" > "$RUN/queries.rc"
  awk -F'\t' '$1 == "R" && $3 ~ /^q_(total|set_sha256|oracle_scan_s|oracle_hits_total|sa_s|sa_mismatches|result|mismatch)$/ { printf "  %-22s %s %s\n", $3, $4, substr($6, 1, 110) }' "$RUN/queries.out"
  echo "  exit code $rc in $(( $(now_s) - t0 )) s"
  [ "$rc" = 0 ] || { tail -3 "$RUN/queries.err" >&2; return 4; }
}

cmd_engine() {
  setup_run
  step "the production engine over the long surface (OpenIndex): count, exists, locate with paging, Traverse, TraverseLong (the whole tree at 64 bits), LRS, navigation, SuffixAt / LcpAt / Lcp / Lca against the oracle (walk $WALK, traverse64 $TRAVERSE64)"
  if [ "$DRY" = 1 ]; then echo "+ dotnet $ENGINE $WORK/out.sesa $TEXT --walk $WALK --walk-limit $WALK_LIMIT --traverse64 $TRAVERSE64 --label $LBL   (under s1b_sampler.py)"; return 0; fi
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  [ -f "$ENGINE" ] || { echo "the engine program $ENGINE is not here" >&2; return 4; }
  local t0 rc; t0=$(now_s)
  run_sampled engine -- dotnet "$ENGINE" "$WORK/out.sesa" "$TEXT" --walk "$WALK" --walk-limit "$WALK_LIMIT" --traverse64 "$TRAVERSE64" --label "$LBL"; rc=$?
  awk -F'\t' '$1 == "R" && $3 ~ /^e_(total|set_sha256|oracle_hits_total|open_s|lrs_length|lrs_header_depth|traverse_status|traverse64_status|traverse64_nodes|traverse64_depth|traverse64_s|walk_mode|walk_nodes|walk_s|checks_total|mismatches_total|rssanon_peak_mb|seconds|result|mismatch)$/ { printf "  %-22s %s %s\n", $3, $4, substr($6, 1, 140) }' "$RUN/engine.out"
  echo "  exit code $rc in $(( $(now_s) - t0 )) s"
  [ "$rc" = 0 ] || { tail -3 "$RUN/engine.err" >&2; return 4; }
}

cmd_libsais() {
  setup_run
  step "maintainer step: the suffix array and the LCP of the container against libsais, in full (not in the image; S2_SA_CHECK = the program of analysis/s2/gate_s215/g2_sa_check.c)"
  [ -n "${S2_SA_CHECK:-}" ] && [ -x "${S2_SA_CHECK:-}" ] || { echo "S2_SA_CHECK does not name the program: build it as the header of g2_sa_check.c says" >&2; return 4; }
  [ -f "$WORK/out.sesa" ] || die "no container for $LBL"
  "$S2_SA_CHECK" "$TEXT" "$WORK/out.sesa" > "$RUN/libsais.out" 2> "$RUN/libsais.err"; local rc=$?; echo "$rc" > "$RUN/libsais.rc"
  grep -E '^G2\.[45] (sa_entries|lcp_entries|sa_hashes_equal|lcp_hashes_equal)|^RESULT' "$RUN/libsais.out" | cut -c1-200 | sed 's/^/  /'
  [ "$rc" = 0 ]
}

# ------------------------------------------------------------------------------------------------- form, check, tests, status, clean
cmd_form() { python3 -I "$HERE/s1b_form.py" "$DATA" --stage s2 --commit "${S1B_COMMIT:-unknown}"; }
cmd_check() { python3 -I "$HERE/s1b_check.py" "$DATA/form.json" ${CHECK_RUNS[@]+"${CHECK_RUNS[@]}"} "$@"; }

cmd_status() {
  echo "data directory: $DATA"
  local d
  for d in "$DATA"/runs/*/; do
    [ -f "$d/run.json" ] || continue
    printf '  %-36s attempts %s, container %s, sections %s, verify %s, structure %s, queries %s, engine %s\n' "$(basename "$d")" "$(ls "$d"/build.*.out 2> /dev/null | wc -l)" "$([ -f "$d/container.sha256" ] && echo done || echo -)" "$([ -f "$d/sections.rc" ] && echo "rc $(cat "$d/sections.rc")" || echo -)" "$([ -f "$d/verify.rc" ] && echo "rc $(cat "$d/verify.rc")" || echo -)" "$([ -f "$d/structure.rc" ] && echo "rc $(cat "$d/structure.rc")" || echo -)" "$([ -f "$d/queries.rc" ] && echo "rc $(cat "$d/queries.rc")" || echo -)" "$([ -f "$d/engine.rc" ] && echo "rc $(cat "$d/engine.rc")" || echo -)"
  done
  echo "free: $(human "$(free_bytes_of "$DATA")")"
}

cmd_clean() {
  if [ "$ALL" = 1 ]; then rm -rf "$DATA/work" "$DATA/text"; echo "removed all texts and containers (runs/ and form.json stay)"; return 0; fi
  setup_run
  rm -rf "$WORK"; [ "$KEEP_TEXT" = 1 ] || rm -f "$TEXT" "$TEXT.sums"
  echo "removed the container and scratch of $LBL$([ "$KEEP_TEXT" = 1 ] || echo ", and the text") (the rows, logs and hashes in runs/$LBL stay)"
}

# ------------------------------------------------------------------------------------------------- chain
cmd_chain() {
  setup_run
  step "S2 chain $LBL: n = $N, kind $KIND, profile $PROFILE, reader $READER, Resume $RESUME"
  if [ "$DRY" = 1 ]; then
    echo "DRY RUN: nothing heavy runs; the pre-flight below is real, the steps are listed."
    "$HERE/preflight.sh" --stage s2 --n "$N" --kind "$KIND" --profile "$PROFILE" --reader "$READER" --quick --no-form || true
    local s; for s in gen build hash sections verify structure queries engine; do "cmd_$s" || true; done
    return 0
  fi
  mkdir -p "$DATA" "$RUN"; write_s2_json
  local have=0 wk
  wk=$(du -sk "$WORK" 2> /dev/null | cut -f1); have=$(( ${wk:-0} * 1024 ))
  [ -f "$TEXT" ] && have=$((have + $(fsize "$TEXT")))
  "$HERE/preflight.sh" --stage s2 --n "$N" --kind "$KIND" --profile "$PROFILE" --reader "$READER" --quick --have "$have" > "$DATA/preflight.last.txt" 2>&1; local prc=$?
  grep -E '^plan_' "$DATA/env/env.tsv" > "$RUN/plan.tsv" 2> /dev/null
  sed -n '/^RESULT/p;/\[REFUSE\]/p;/\[warn\]/p' "$DATA/preflight.last.txt"
  if [ "$prc" != 0 ] && [ "$FORCE_DISK" = 0 ]; then cat "$DATA/preflight.last.txt"; echo "chain refused: fix the [REFUSE] lines (s2.sh preflight --n $N shows everything)" >&2; return 3; fi
  local rc=0
  cmd_gen || rc=$?
  [ $rc = 0 ] && { cmd_build || rc=$?; }
  [ $rc = 0 ] && { cmd_hash || rc=$?; }
  [ $rc = 0 ] && { cmd_sections || rc=$?; }
  [ $rc = 0 ] && { cmd_verify || rc=$?; }
  if [ $rc = 0 ] && [ "$READER" = yes ]; then cmd_structure || rc=$?; fi
  if [ $rc = 0 ] && [ "$QUERIES" = yes ]; then cmd_queries || rc=$?; fi
  if [ $rc = 0 ] && [ "$READER" = yes ] && [ "$QUERIES" = yes ]; then cmd_engine || rc=$?; fi
  step "form and checker"
  cmd_form
  CHECK_RUNS=(--run "$LBL"); cmd_check || { local crc=$?; [ $rc = 0 ] && rc=$crc; }
  return $rc
}

# ------------------------------------------------------------------------------------------------- scale500: the local twin of the 3x10^9 run
cmd_scale500() {
  local k p rc=0 kinds profiles
  IFS=, read -r -a kinds <<< "$KINDS"; IFS=, read -r -a profiles <<< "$PROFILES"
  for k in "${kinds[@]}"; do
    for p in "${profiles[@]}"; do
      echo; echo "######## scale500: $k, $p, n = 500000000"
      local args=(chain --n 500000000 --kind "$k" --profile "$p" --data "$DATA" --reader "$READER" --walk "$WALK" --traverse64 "$TRAVERSE64")
      [ -n "$TAG" ] && args+=(--tag "$TAG")
      [ "$p" = full ] && [ "$k" = dna ] && args+=(--resume on)
      [ "$DRY" = 1 ] && args+=(--dry-run)
      "$0" "${args[@]}" || rc=4
      if [ "$DRY" = 0 ]; then "$0" clean --n 500000000 --kind "$k" --profile "$p" ${TAG:+--tag "$TAG"} --data "$DATA" --keep-text > /dev/null; fi
    done
  done
  [ "$DRY" = 1 ] || { "$0" form --data "$DATA"; }
  return $rc
}

# ------------------------------------------------------------------------------------------------- refs, filelist
cmd_refs() {
  python3 -I "$HERE/s1b_refs.py" "$DATA" --stage s2 --table "${OUT:-$HERE/reference_hashes_s2.tsv}" --source "${SOURCE:-the reference machine}" --tag-filter "$TAG" --fresh "$([ "$MERGE" = 1 ] && echo false || echo true)"
}

cmd_filelist() { python3 -I "$HERE/s2_filelist.py" --closure ${S2_REPO:+--root "$S2_REPO"}; }

case $CMD in
  preflight) cmd_preflight ;;
  plan) cmd_plan ;;
  gen) cmd_gen ;;
  build) cmd_build ;;
  hash) cmd_hash ;;
  sections) cmd_sections ;;
  verify) cmd_verify ;;
  structure) cmd_structure ;;
  queries) cmd_queries ;;
  engine) cmd_engine ;;
  libsais) cmd_libsais ;;
  chain) cmd_chain ;;
  scale500) cmd_scale500 ;;
  refs) cmd_refs ;;
  filelist) cmd_filelist ;;
  fasta) source "$HERE/s2_fasta_step.sh"; cmd_fasta ;;
  perf-cell) source "$HERE/s2_perf_cell.sh"; cmd_perf_cell ;;
  tests) s1b_call tests --data "$DATA" ${FILTER:+--filter "$FILTER"} ${POS[@]+"${POS[@]}"} ;;
  form) cmd_form ;;
  check) cmd_check ${POS[@]+"${POS[@]}"} ;;
  status) cmd_status ;;
  clean) cmd_clean ;;
  shell) exec /bin/bash ;;
  help|-h|--help) usage ;;
  *) echo "unknown command '$CMD'" >&2; usage >&2; exit 2 ;;
esac
