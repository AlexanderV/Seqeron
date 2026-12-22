#!/bin/bash
# S2.16b measurement script (rows B3, B4, B5c): runs the lines of a spec file through grid.sh, one build at a time, and appends a row per build to the table. A line of the spec:
#   <kind> <n> <profile> <resume> <tag> <hash yes|no> [env as one word, NAME=VALUE,NAME=VALUE]      (# starts a comment)
# usage: run_grid.sh --bench BENCH_DLL --head LABEL --data DIR --table FILE --spec FILE [--log FILE]
# a build that fails is logged with its exit code and the next line goes on; rerun the spec line to repeat it (the table keeps every row, a failed one has rc != 0)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BENCH=; HEAD=; DATA=; TABLE=; SPEC=; LOG=/dev/stdout
while [ $# -gt 0 ]; do
  case $1 in
    --bench) BENCH=$2; shift 2 ;; --head) HEAD=$2; shift 2 ;; --data) DATA=$2; shift 2 ;; --table) TABLE=$2; shift 2 ;; --spec) SPEC=$2; shift 2 ;; --log) LOG=$2; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
log() { echo "$(date -u +%H:%M:%S) $*" >> "$LOG"; }
while read -r kind n profile resume tag hash envs; do
  case $kind in ''|'#'*) continue ;; esac
  log "run $HEAD $kind $n $profile resume=$resume tag=$tag hash=$hash ${envs:+env=$envs}"
  "$HERE/grid.sh" --bench "$BENCH" --data "$DATA" --kind "$kind" --n "$n" --profile "$profile" --resume "$resume" --tag "$tag" --hash "$hash" --head "$HEAD" --table "$TABLE" ${envs:+--env "${envs//,/ }"} >> "$LOG" 2>&1
  log "rc=$? $kind $n $tag"
done < "$SPEC"
log "ALLDONE"
