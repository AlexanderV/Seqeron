#!/usr/bin/env bash
# ST-S3 work package S3.8, row R18 (second clause): a container WITHOUT the sections costs what it cost at the S3.7 head. The probes of S3.6 (DocumentOf by binary search) and S3.7 (ListDocuments by the slice) are built twice, A at the S3.7 head and B at the head of this package
# (the same source files of the probes, compiled against each product), and run alternately A, B, A (the second A is the null) in fresh processes: 3 rounds, n = 10^7, r = 1,000.
#   usage: run_r18.sh <results dir> <dir of the probes: A_s36 A_s37 B_s36 B_s37>
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
OUT=${1:?results dir}; PROBES=${2:?probe dir}
mkdir -p "$OUT"
for round in 1 2 3; do
  for side in A B A2; do
    s=${side:0:1}
    f="$OUT/docof_${side}_round${round}.txt"
    [ -s "$f" ] && grep -q "S36-DOCOF" "$f" || { dotnet build-server shutdown > /dev/null 2>&1; dotnet "$PROBES/${s}_s36/S36Probe.dll" docof --n 10000000 --r 1000 > "$f" 2>&1; }
    f="$OUT/list_${side}_round${round}.txt"
    [ -s "$f" ] && grep -q "VERDICT" "$f" || { dotnet build-server shutdown > /dev/null 2>&1; dotnet "$PROBES/${s}_s37/S37Probe.dll" list --n 10000000 --r 1000 > "$f" 2>&1; }
    echo "$(date -u +%FT%TZ) round $round $side done" >> "$OUT/progress.log"
  done
done
python3 - "$OUT" <<'PY'
import glob, os, re, statistics, sys
out = sys.argv[1]
def kv(l): return dict(re.findall(r'(\w+)=(\S+)', l))
def collect(prefix, side, field, tag, key=None):
    xs = []
    for f in sorted(glob.glob(f'{out}/{prefix}_{side}_round*.txt')):
        for l in open(f):
            if l.startswith(tag):
                d = kv(l)
                if key is None or d.get('target') == key: xs.append(float(d[field]))
    return xs
for what, prefix, field, tag, keys in [('DocumentOf by binary search (ns)', 'docof', 'median_ns', 'S36-DOCOF', [None]), ('ListDocuments by the slice, ns per occurrence', 'list', 'median_ns_per_occurrence', 'S37-LIST ', ['10', '1000', '100000'])]:
    for k in keys:
        a, b, n = (collect(prefix, s, field, tag, k) for s in ('A', 'B', 'A2'))
        if not a or not b: continue
        ma, mb, mn = statistics.median(a), statistics.median(b), statistics.median(n)
        print(f'{what}{"" if k is None else " interval~" + k}: S3.7 head {ma:.1f} (min {min(a):.1f}, max {max(a):.1f}), this head {mb:.1f} (min {min(b):.1f}, max {max(b):.1f}), ratio {mb / ma:.3f}, null (second S3.7 run) ratio {mn / ma:.3f}')
PY
