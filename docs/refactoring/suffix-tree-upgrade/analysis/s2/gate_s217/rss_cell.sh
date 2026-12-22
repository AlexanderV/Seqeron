#!/bin/bash
# S2.17, row F5: one build of `sesa resume build` (Core: --psi false, four threads, fsync on, Resume as asked) of a text or of a FASTA file under the independent sampler (s1b_sampler.py, 100 ms, /proc/<pid>/status), and the build's own figures
# (rssanon_peak_mb of its 10 ms sampler, the per-phase peaks, total_s, the container SHA-256); one TSV row is appended to OUT. The work directory is deleted at the end (the container is 13 bytes a symbol).
# usage: rss_cell.sh BENCH_DLL LABEL INPUT text|fasta WORKDIR on|off OUT.tsv [--no-record-table]
set -u
BENCH=$1; LABEL=$2; INPUT=$3; FORMAT=$4; WORK=$5; RESUME=$6; OUT=$7; shift 7
HERE=$(cd "$(dirname "$0")" && pwd)
SAMPLER=$HERE/../../s1b-handoff/s1b_sampler.py
rm -rf "$WORK"; mkdir -p "$WORK"
R=$([ "$RESUME" = on ] && echo true || echo false)
cmd=(dotnet "$BENCH" sesa resume build --input "$INPUT" --work "$WORK" --label "$LABEL" --threads 4 --psi false --fsync true --resume "$R" --keep true --hash true --markers false "$@")
[ "$FORMAT" = fasta ] && cmd+=(--format fasta)
"${cmd[@]}" > "$WORK.out" 2> "$WORK.err" &
pid=$!
python3 -I "$SAMPLER" --pid "$pid" --out "$WORK.series.tsv" --summary "$WORK.sampler.json" --interval-ms 100 --disk-interval-ms 1000 --dir "$WORK" &
spid=$!
wait "$pid"; rc=$?
wait "$spid" 2> /dev/null
python3 -I - "$LABEL" "$FORMAT" "$RESUME" "$rc" "$WORK" "$OUT" <<'PY'
import json, os, sys
label, fmt, resume, rc, work, out = sys.argv[1:7]
rows = {}
for line in open(work + '.out', errors='replace'):
    p = line.rstrip('\n').split('\t')
    if len(p) >= 5 and p[0] == 'R':
        rows[p[2]] = p[3]
sam = json.load(open(work + '.sampler.json')) if os.path.exists(work + '.sampler.json') else {}
own = float(rows['rssanon_peak_mb']) if 'rssanon_peak_mb' in rows else float('nan')
ind = float(sam.get('rssanon_peak_mb', 'nan'))
worst = max(own, ind)
phases = ' '.join(f"{p}={rows.get('rssanon_' + p + '_mb', '')}" for p in ('ph0', 'ph1', 'ph23', 'ph45', 'seal'))
new = not os.path.exists(out)
with open(out, 'a') as fh:
    if new:
        fh.write('label\tformat\tresume\trc\tn\town_peak_mb\tindependent_peak_mb\tfigure_mb\ttotal_s\tscan_s\tcontainer_sha256\tstate_bytes\tphases_mb\n')
    fh.write('\t'.join([label, fmt, resume, rc, rows.get('n', ''), f'{own:.1f}', f'{ind:.1f}', f'{worst:.1f}', rows.get('total_s', ''), rows.get('scan_s', ''), rows.get('sha256', ''), rows.get('state_bytes', ''), phases]) + '\n')
print(f'{label}: rc {rc}, own {own:.1f} MB, independent {ind:.1f} MB, figure {worst:.1f} MB, total_s {rows.get("total_s", "")}')
PY
rm -rf "$WORK" "$WORK.series.tsv"
