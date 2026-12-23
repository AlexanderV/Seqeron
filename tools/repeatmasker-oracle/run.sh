#!/usr/bin/env bash
# Build and run the RepeatMasker oracle image (see README.md). Needs Docker and internet access at build time only.
#
#   ./run.sh build                                   build the 'compare' image (RepeatMasker + RMBlast + TRF + HMMER + .NET 10 SDK)
#   ./run.sh compare <Dfam-RepeatMasker.lib> <query.fa> <workdir> [extra compare.py args]
#   ./run.sh compare <Dfam-RepeatMasker.lib> --planted-seed <N> <workdir>      F69 planted-copy benchmark (seed 1 or 2)
#   ./run.sh rm      <Dfam-RepeatMasker.lib> <query.fa> <workdir> [RM args]    RepeatMasker only (writes <workdir>/query.fa.out; extra args e.g. -nolow -s)
#   ./run.sh fetch-dfam <partition-number|taxon> <cache-dir> [--yes] [--dry-run] [--release Dfam_3.9] [--ignore-space]
#                                                  download Dfam FamDB partition(s) on demand into <cache-dir> (NOT into the image)
#   ./run.sh compare <lib> <query.fa|--planted-seed N> <workdir> --famdb <cache-dir> --species <name> [...]
#                                                  RepeatMasker -species <name> (FamDB from <cache-dir>) vs Seqeron with <lib>
#   ./run.sh rm-species <species> <cache-dir> <query.fa> <workdir> [RM args]   RepeatMasker -species only (writes <workdir>/query.fa.out)
# Env: SEQERON_RM_IMAGE (image tag), SEQERON_RM_DOCKER_ARGS (extra `docker run` args, e.g. --network=host for proxies),
#      SEQERON_RM_HOME (fetch-dfam only: use the famdb.py of a local RepeatMasker install instead of the image).
# <cache-dir> is mounted read-write over /opt/RepeatMasker/Libraries/famdb of the container (it replaces the image's root-only directory,
# so fetch-dfam always puts the root partition there too). The image itself never contains a partition besides the root one.
set -euo pipefail

IMAGE="${SEQERON_RM_IMAGE:-seqeron-repeatmasker-oracle:4.1.9}"
FAMDB_IN_IMAGE=/opt/RepeatMasker/Libraries/famdb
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
    [ $# -ge 3 ] || die "usage: run.sh compare <lib> <query.fa | --planted-seed N> <workdir> [--famdb <cache-dir>] [compare.py args]"
    lib="$(abspath "$1")"; [ -f "$lib" ] || die "library not found: $1"; shift
    # split off --famdb <dir> (host side, mounted over the image's famdb dir); everything else goes to compare.py
    famdb_mount=(); rest=(); positional=("$@"); i=0
    while [ $i -lt ${#positional[@]} ]; do
      a="${positional[$i]}"
      if [ "$a" = "--famdb" ]; then
        d="${positional[$((i+1))]:-}"; [ -d "$d" ] || die "--famdb: directory not found: $d (create it with: run.sh fetch-dfam <taxon> <dir>)"
        famdb_mount=(-v "$(cd "$d" && pwd):$FAMDB_IN_IMAGE"); i=$((i+2)); continue
      fi
      rest+=("$a"); i=$((i+1))
    done
    set -- "${rest[@]}"
    if [ "$1" = "--planted-seed" ]; then
      seed="$2"; work="$3"; shift 3
      mkdir -p "$work"; work="$(cd "$work" && pwd)"
      docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} ${famdb_mount[@]+"${famdb_mount[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$REPO:/repo" -v "$lib:/data/lib.fa:ro" -v "$work:/work" "$IMAGE" \
        --lib /data/lib.fa --planted-seed "$seed" --workdir /work "$@"
    else
      fa="$(abspath "$1")"; [ -f "$fa" ] || die "query not found: $1"; work="$2"; shift 2
      mkdir -p "$work"; work="$(cd "$work" && pwd)"
      docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} ${famdb_mount[@]+"${famdb_mount[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$REPO:/repo" -v "$lib:/data/lib.fa:ro" -v "$fa:/data/query.fa:ro" -v "$work:/work" "$IMAGE" \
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
  rm-species)
    [ $# -ge 4 ] || die "usage: run.sh rm-species <species> <cache-dir> <query.fa> <workdir> [extra RepeatMasker args, e.g. -s]"
    sp="$1"; cache="$2"; [ -d "$cache" ] || die "cache dir not found: $cache"; cache="$(cd "$cache" && pwd)"
    fa="$(abspath "$3")"; mkdir -p "$4"; work="$(cd "$4" && pwd)"; shift 4
    [ -f "$fa" ] || die "query not found"
    # RepeatMasker refuses -lib together with -species, so no library is passed.
    docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --user "$(id -u):$(id -g)" -e HOME=/tmp --entrypoint RepeatMasker -v "$cache:$FAMDB_IN_IMAGE" -v "$fa:/data/query.fa:ro" -v "$work:/work" "$IMAGE" \
      -engine rmblast -species "$sp" -pa 4 -no_is "$@" -dir /work /data/query.fa
    ;;
  fetch-dfam)
    # Download Dfam FamDB partition(s) on demand: resumable, md5-verified, explicit confirmation (--yes) above 1 GB.
    yes=0; dry=0; ignore_space=0; release=""; args=()
    while [ $# -gt 0 ]; do
      case "$1" in
        --yes) yes=1 ;; --dry-run) dry=1 ;; --ignore-space) ignore_space=1 ;;
        --release) release="${2:-}"; shift ;;
        *) args+=("$1") ;;
      esac; shift
    done
    [ ${#args[@]} -eq 2 ] || die "usage: run.sh fetch-dfam <partition-number|taxon> <cache-dir> [--yes] [--dry-run] [--release Dfam_3.9] [--ignore-space]"
    target="${args[0]}"; mkdir -p "${args[1]}"; cache="$(cd "${args[1]}" && pwd)"
    UA="Seqeron-review/1.0"
    # The root partition shipped with the installed RepeatMasker decides the Dfam release (partitions of different releases do not mix).
    if [ -n "${SEQERON_RM_HOME:-}" ]; then
      rootfile="$(ls "$SEQERON_RM_HOME/Libraries/famdb" | grep -E '^dfam[0-9]+_full\.0\.h5$' | head -1 || true)"
    else
      rootfile="$(docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --entrypoint ls "$IMAGE" "$FAMDB_IN_IMAGE" | grep -E '^dfam[0-9]+_full\.0\.h5$' | head -1 || true)"
    fi
    [ -n "$rootfile" ] || die "cannot find the root partition (dfamNN_full.0.h5) of the installed RepeatMasker (image $IMAGE built? or set SEQERON_RM_HOME)"
    prefix="${rootfile%.0.h5}"                                     # dfam39_full
    digits="${prefix#dfam}"; digits="${digits%%_*}"                # 39
    [ -n "$release" ] || release="Dfam_${digits:0:1}.${digits:1}"  # Dfam_3.9
    base="https://www.dfam.org/releases/$release/families/FamDB"
    echo "fetch-dfam: release $release (root partition of the installed RepeatMasker: $rootfile), cache $cache"

    famdb_py() {  # famdb_py <famdb-dir> <args...>
      local d="$1"; shift
      if [ -n "${SEQERON_RM_HOME:-}" ]; then python3 "$SEQERON_RM_HOME/famdb.py" -i "$d" "$@"
      else docker run --rm ${EXTRA[@]+"${EXTRA[@]}"} --user "$(id -u):$(id -g)" --entrypoint python3 -v "$d:$FAMDB_IN_IMAGE:ro" "$IMAGE" /opt/RepeatMasker/famdb.py -i "$FAMDB_IN_IMAGE" "$@"; fi
    }
    clen() { curl -fsSIL -A "$UA" "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}'; }

    fetch_one() {  # fetch_one <N>: download + verify + decompress partition N unless it is already complete
      local n="$1" file="${prefix}.$1.h5"
      local gz="$file.gz" url="$base/${prefix}.$1.h5.gz"
      if [ -f "$cache/$file" ] && [ -f "$cache/$file.ok" ]; then echo "partition $n: $file already present and verified, skipping"; return 0; fi
      local size isz want est kl kh lo have avail got try punch msg exact
      size="$(clen "$url")"; [ -n "$size" ] || die "partition $n: HEAD $url failed (no content-length)"
      want="$(curl -fsSL -A "$UA" "$url.md5" | awk '{print $1; exit}')"; [ ${#want} -eq 32 ] || die "partition $n: cannot read the published md5 ($url.md5)"
      # gzip stores the unpacked size only mod 2^32, and the ratio varies a lot (measured: root 4.4x, partition 7 6.3x, partition 16 9.9x), so before the
      # download only a wide range is known (3x-12x of the packed size). The exact unpacked size is measured after the md5 check, before anything is written.
      isz="$(curl -fsS -A "$UA" -r "$((size-4))-$((size-1))" "$url" | od -An -tu4 | tr -d ' ')"
      kl=$(( (size*3 - isz + 4294967295) / 4294967296 )); [ $kl -ge 0 ] || kl=0; lo=$(( isz + kl*4294967296 ))
      kh=$(( (size*12 - isz) / 4294967296 )); [ $kh -ge $kl ] || kh=$kl; est=$(( isz + kh*4294967296 ))
      printf 'partition %s: %s  download %s bytes (%s GiB), unpacked somewhere in %s-%s GiB (exact size is measured after the download), published md5 %s\n' "$n" "$file" "$size" \
        "$(awk "BEGIN{printf \"%.2f\", $size/1073741824}")" "$(awk "BEGIN{printf \"%.0f\", $lo/1073741824}")" "$(awk "BEGIN{printf \"%.0f\", $est/1073741824}")" "$want"
      if [ "$size" -gt 1073741824 ] && [ $yes -ne 1 ] && [ $dry -ne 1 ]; then
        die "partition $n is larger than 1 GB: $(awk "BEGIN{printf \"%.1f\", $size/1073741824}") GiB to download and at least $(awk "BEGIN{printf \"%.0f\", $lo/1073741824}") GiB unpacked. Re-run with --yes to download it."
      fi
      [ $dry -eq 1 ] && return 0
      avail="$(df -Pk "$cache" | awk 'NR==2{print $4*1024}')"
      have=0; [ -f "$cache/$gz.part" ] && have="$(stat -c%s "$cache/$gz.part")"
      if [ $(( avail + have )) -lt $(( lo + 1073741824 )) ] && [ $ignore_space -ne 1 ]; then
        die "partition $n: needs at least about $(( lo/1073741824 )) GiB unpacked, only $(( (avail+have)/1073741824 )) GiB available in $cache (--ignore-space overrides)"
      fi
      try=0
      while :; do   # resume with curl -C - ; retry transient failures (proxy resets)
        have=0; [ -f "$cache/$gz.part" ] && have="$(stat -c%s "$cache/$gz.part")"
        [ "$have" -eq "$size" ] && break
        curl -fsSL -C - -A "$UA" --retry 5 --retry-delay 10 -o "$cache/$gz.part" "$url" && break
        try=$((try+1)); [ $try -lt 20 ] || die "partition $n: download keeps failing (run the same command again to resume)"; sleep 15
      done
      echo "partition $n: verifying md5 ..."
      got="$(md5sum "$cache/$gz.part" | awk '{print $1}')"
      if [ "$got" != "$want" ]; then rm -f "${cache:?}/$gz.part"; die "partition $n: md5 mismatch (got $got, published $want); partial file removed, run again"; fi
      echo "partition $n: md5 ok, measuring the exact unpacked size (streams through gzip, writes nothing) ..."
      exact="$(gzip -dc "$cache/$gz.part" | wc -c)"
      avail="$(df -Pk "$cache" | awk 'NR==2{print $4*1024}')"; punch=""
      echo "partition $n: unpacked size $exact bytes ($(awk "BEGIN{printf \"%.1f\", $exact/1073741824}") GiB), free now $((avail/1073741824)) GiB"
      if [ "$exact" -gt "$avail" ]; then
        if [ $(( avail + size )) -ge $(( exact + 1073741824 )) ]; then
          punch="--punch"; echo "partition $n: .gz and .h5 do not fit together; the verified .gz is released while unpacking (a failure then means downloading it again)"
        elif [ $ignore_space -ne 1 ]; then
          die "partition $n: the unpacked file needs $(( exact/1073741824 + 1 )) GiB, only $(( (avail+size)/1073741824 )) GiB can be made available in $cache; the verified .gz is kept, free space and run again (or rm the cache directory)"
        fi
      fi
      # unpack_gz.py checks the gzip CRC and size trailer itself
      if ! python3 -I "$HERE/unpack_gz.py" $punch "$cache/$gz.part" "$cache/$file.tmp"; then
        rm -f "${cache:?}/$file.tmp"; [ -z "$punch" ] && msg="the verified .gz is kept, run again" || msg="the .gz was partly released, delete $gz.part and run again"
        die "partition $n: decompression failed (disk full?); $msg"
      fi
      mv "$cache/$file.tmp" "$cache/$file" && rm -f "${cache:?}/$gz.part" && echo "$want  $gz" > "$cache/$file.ok"
      echo "partition $n: done ($(du -h "$cache/$file" | cut -f1))"
    }

    fetch_one 0   # the root partition is always needed (taxonomy; the image's own copy is hidden by the mount)
    if [[ "$target" =~ ^[0-9]+$ ]]; then parts=("$target")
    else
      if [ $dry -eq 1 ] && [ ! -f "$cache/$rootfile" ]; then die "--dry-run for a taxon needs the root partition in the cache first (run once without --dry-run; it is 17 MB)"; fi
      # `lineage -a -f semicolon` prints "<taxid>(<partition of the taxon>): root;...;<taxon>"; every ancestor above it that is not in that partition is in the root partition.
      line="$(famdb_py "$cache" lineage -a -f semicolon "$target" | grep -E '^[0-9]+\([0-9]+\):' | head -1 || true)"
      [ -n "$line" ] || die "taxon '$target' not found or ambiguous in the root partition (try: famdb.py names '$target')"
      p="$(sed -E 's/^[0-9]+\(([0-9]+)\):.*/\1/' <<< "$line")"
      echo "fetch-dfam: taxon '$target' -> ${line%%:*} (partition $p); lineage: ${line#*: }" | cut -c1-300
      parts=("$p")
    fi
    for n in "${parts[@]}"; do [ "$n" = 0 ] || fetch_one "$n"; done
    echo "fetch-dfam: $cache holds: $(ls "$cache" | grep -E '\.h5$' | tr '\n' ' ')"
    echo "use:  run.sh compare <lib> <query.fa> <workdir> --famdb $cache --species <name>    |    run.sh rm-species <name> $cache <query.fa> <workdir>"
    ;;
  *) die "unknown command '$cmd'" ;;
esac
