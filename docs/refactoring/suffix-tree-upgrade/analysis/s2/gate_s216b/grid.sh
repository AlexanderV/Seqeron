#!/bin/bash
# S2.16b measurement script (rows B3, B4, B5, B7), outside src/ and apps/: ONE build of the builder alone through the hand-off package's own steps (s2.sh gen, build, hash: the production builder `sesa resume build`, four
# threads, fsync on, PSI off for Core, Resume as asked) under the package's two samplers (the build's own 10 ms and s1b_sampler.py at 100 ms), the container's SHA-256 when asked, and a row in the result table.
#
#   usage: grid.sh --bench BENCH_DLL --data DIR --kind genome|dna --n N (decimal digits) [--profile core|full] [--resume on|off] [--tag T] [--hash yes|no] [--env "NAME=VALUE ..."] [--keep-container] [--kill-after S] [--force-disk] [--table FILE] [--head LABEL]
#   --bench      the Bench of the published build (A = the head 5649a929, B = the change): S1B_BENCH of the package
#   --tag        the run's label suffix (and its directory in DIR/runs); every row of the table says it
#   --env        the environment of the BUILD only (DOTNET_GCgen0size=0x4000000 and the like; recorded in the row)
#   --force-disk the pre-flight of s2.sh build over-counts the disk of a 1.5 x 10^9 build (40.7 GB planned, about 33 GB used by the sampler's figures of 5 x 10^8 and 10^9 scaled): go on when the free space is above the measured need
#   --kill-after SIGKILL the build after S seconds (the run is then resumed by the next call with the same tag and --resume on: B5c)
#   --table      the TSV that gets a row (head, kind, n, profile, resume, tag, build_s, own and independent peak MB, the phase peaks, forced collections is read from the GcProbe runs, not here, the container's SHA-256 and bytes)
# the text is made once (s2.sh gen reuses a text whose SHA-256 matches its sums file); the container and the scratch are removed when the row is written unless --keep-container; the text stays (rm it with s2.sh clean).
# rerun: the same command (a run that was killed is rerun from its start; --resume on continues what the kill left)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PK=$(cd "$HERE/../../s1b-handoff" && pwd)
BENCH=; DATA=; KIND=genome; N=; PROFILE=core; RESUME=off; TAG=; HASH=yes; ENVS=; KEEP=0; KILL=; TABLE=; HEAD=; FORCE=
while [ $# -gt 0 ]; do
  case $1 in
    --bench) BENCH=$2; shift 2 ;; --data) DATA=$2; shift 2 ;; --kind) KIND=$2; shift 2 ;; --n) N=$2; shift 2 ;; --profile) PROFILE=$2; shift 2 ;; --resume) RESUME=$2; shift 2 ;;
    --tag) TAG=$2; shift 2 ;; --hash) HASH=$2; shift 2 ;; --env) ENVS=$2; shift 2 ;; --keep-container) KEEP=1; shift ;; --kill-after) KILL=$2; shift 2 ;; --force-disk) FORCE=--force-disk; shift ;; --table) TABLE=$2; shift 2 ;; --head) HEAD=$2; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
for v in BENCH DATA N; do [ -n "${!v}" ] || { echo "--$(echo "$v" | tr A-Z a-z) is required" >&2; exit 2; }; done
export S1B_BENCH=$BENCH S1B_HEARTBEAT=0
COMMON=(--data "$DATA" --kind "$KIND" --n "$N" --profile "$PROFILE" ${TAG:+--tag "$TAG"})
"$PK/s2.sh" gen "${COMMON[@]}" > /dev/null 2>&1 || { echo "gen failed" >&2; exit 4; }
t0=$(date +%s)
# shellcheck disable=SC2086
env $ENVS "$PK/s2.sh" build "${COMMON[@]}" --resume "$RESUME" ${FORCE:+$FORCE} ${KILL:+--kill-after "$KILL"} > "$DATA/last_build.out" 2>&1; rc=$?
T=; [ "$PROFILE" = core ] && T=core; [ -n "$TAG" ] && T=${T:+$T-}$TAG
RUN=$DATA/runs/$KIND-n$N${T:+-$T}
if [ -n "$KILL" ]; then echo "killed after $KILL s (rc=$rc); run $RUN"; exit 0; fi
if [ "$HASH" = yes ] && [ "$rc" = 0 ]; then "$PK/s2.sh" hash "${COMMON[@]}" > /dev/null 2>&1; fi
python3 -I - "$RUN" "$TABLE" "$HEAD" "$KIND" "$N" "$PROFILE" "$RESUME" "$TAG" "$ENVS" "$rc" <<'PY'
import glob, json, os, sys
run, table, head, kind, n, profile, resume, tag, envs, rc = sys.argv[1:11]
rows = {}
outs = sorted(glob.glob(os.path.join(run, 'build.*.out')))
for line in open(outs[-1], errors='replace'):
    p = line.rstrip('\n').split('\t')
    if len(p) >= 5 and p[0] == 'R':
        rows[p[2]] = p[3]
sam = {}
js = sorted(glob.glob(os.path.join(run, 'build.*.sampler.json')))
if js:
    sam = json.load(open(js[-1]))
sha = ''
shp = os.path.join(run, 'container.sha256')
if os.path.exists(shp):
    sha = open(shp).read().split()[0]
size = rows.get('file_size', '')
def mb(key):
    return f"{float(rows[key]):.1f}" if key in rows else ''
cols = [head, kind, n, profile, resume, tag, f"{float(rows['total_s']):.1f}" if 'total_s' in rows else '', mb('rssanon_peak_mb'), f"{sam.get('rssanon_peak_mb', 0):.1f}" if sam else '',
        mb('rssanon_ph0_mb'), mb('rssanon_ph1_mb'), mb('rssanon_ph23_mb'), mb('rssanon_ph45_mb'), mb('rssanon_ph6_mb'), mb('rssanon_seal_mb'), size, sha, envs, rc]
line = '\t'.join(str(c) for c in cols)
print(line)
if table:
    new = not os.path.exists(table)
    with open(table, 'a') as fh:
        if new:
            fh.write('head\tkind\tn\tprofile\tresume\ttag\tbuild_s\town_peak_mb\tindependent_peak_mb\tph0_mb\tph1_mb\tph23_mb\tph45_mb\tph6_mb\tseal_mb\tcontainer_bytes\tcontainer_sha256\tenv\trc\n')
        fh.write(line + '\n')
PY
[ "$KEEP" = 1 ] || "$PK/s2.sh" clean "${COMMON[@]}" --keep-text > /dev/null 2>&1  # the container and the scratch go, the text stays
exit "$rc"
