#!/usr/bin/env bash
# Build and run the RepeatMasker oracle image (see README.md). Needs Docker and internet access at build time only.
#
#   ./run.sh build                                   build the 'compare' image (RepeatMasker + RMBlast + TRF + HMMER + .NET 10 SDK)
#   ./run.sh compare <Dfam-RepeatMasker.lib> <query.fa> <workdir> [extra compare.py args]
#   ./run.sh compare <Dfam-RepeatMasker.lib> --planted-seed <N> <workdir>      F69 planted-copy benchmark (seed 1 or 2)
#   ./run.sh rm      <Dfam-RepeatMasker.lib> <query.fa> <workdir> [RM args]    RepeatMasker only (writes <workdir>/query.fa.out; extra args e.g. -nolow -s)
# Env: SEQERON_RM_IMAGE (image tag), SEQERON_RM_DOCKER_ARGS (extra `docker run` args, e.g. --network=host for proxies).
set -euo pipefail

IMAGE="${SEQERON_RM_IMAGE:-seqeron-repeatmasker-oracle:4.1.9}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

# Extra `docker run` arguments, e.g. SEQERON_RM_DOCKER_ARGS="--network=host -e HTTPS_PROXY=... " (proxy / offline hosts).
read -r -a EXTRA <<< "${SEQERON_RM_DOCKER_ARGS:-}"

die() { echo "run.sh: $*" >&2; exit 2; }
abspath() { (cd "$(dirname "$1")" && printf '%s/%s\n' "$PWD" "$(basename "$1")"); }

cmd="${1:-}"; [ -n "$cmd" ] || die "usage: run.sh build | compare ... | rm ... (see header)"
shift || true

case "$cmd" in
  build)
    docker build --target compare -t "$IMAGE" "$@" "$HERE"
    ;;
  compare)
    [ $# -ge 3 ] || die "usage: run.sh compare <lib> <query.fa | --planted-seed N> <workdir> [compare.py args]"
    lib="$(abspath "$1")"; [ -f "$lib" ] || die "library not found: $1"; shift
    if [ "$1" = "--planted-seed" ]; then
      seed="$2"; work="$3"; shift 3
      mkdir -p "$work"; work="$(cd "$work" && pwd)"
      docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$REPO:/repo" -v "$lib:/data/lib.fa:ro" -v "$work:/work" "$IMAGE" \
        --lib /data/lib.fa --planted-seed "$seed" --workdir /work "$@"
    else
      fa="$(abspath "$1")"; [ -f "$fa" ] || die "query not found: $1"; work="$2"; shift 2
      mkdir -p "$work"; work="$(cd "$work" && pwd)"
      docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$REPO:/repo" -v "$lib:/data/lib.fa:ro" -v "$fa:/data/query.fa:ro" -v "$work:/work" "$IMAGE" \
        --lib /data/lib.fa --fasta /data/query.fa --workdir /work "$@"
    fi
    ;;
  rm)
    [ $# -ge 3 ] || die "usage: run.sh rm <lib> <query.fa> <workdir> [extra RepeatMasker args, e.g. -s -nolow]"
    lib="$(abspath "$1")"; fa="$(abspath "$2")"; mkdir -p "$3"; work="$(cd "$3" && pwd)"; shift 3
    [ -f "$lib" ] && [ -f "$fa" ] || die "library or query not found"
    docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp --entrypoint RepeatMasker -v "$lib:/data/lib.fa:ro" -v "$fa:/data/query.fa:ro" -v "$work:/work" "$IMAGE" \
      -engine rmblast -lib /data/lib.fa -pa 4 -no_is "$@" -dir /work /data/query.fa
    ;;
  *) die "unknown command '$cmd'" ;;
esac
