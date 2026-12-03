#!/usr/bin/env python3
"""The alternating-arms session of work package S2.9 (the rule is pre-registered in PROGRESS-S2.md, "S2.9 pre-registration"): one fresh process per figure of `SuffixTree.Esa.Bench build`, the arms run in
every round in an order that is rotated by one place per round, the null arm (the S1 binary again) inside every round. Rows go to <out.tsv> as they come; the summary is printed at the end.

usage: run_s29_arms.py --summarize <name> <rows.tsv>        (the summary of a finished session, from its rows)
       run_s29_arms.py <input name, e.g. dna_10m> <rounds> <out.tsv> <arm>[,<arm>...]     arms: name=<dll>[:<extra build options>] with the extra options joined by '+', e.g.
         S1=/tmp/stbench/s29/bin_s1/SuffixTree.Esa.Bench.dll  S1n=/tmp/stbench/s29/bin_s1/SuffixTree.Esa.Bench.dll  H=/tmp/stbench/s29/bin_h/SuffixTree.Esa.Bench.dll
         P1=/tmp/stbench/s29/bin_h/SuffixTree.Esa.Bench.dll:--text+packed
       the first arm is the reference (S1), the second the null (S1n).   environment: SEQERON_BENCH_DIR (default /tmp/stbench)"""
import os, re, statistics, subprocess, sys

def med(v):
    return statistics.median(v)


def summary(name, rows, labels):
    """rows: (round, arm, dict, m1); labels: the arms in the order of the session (the first is the reference, the second the null)."""
    ref, null = labels[0], labels[1] if len(labels) > 1 else None
    rounds = len({r for r, _, _, _ in rows})
    print(f'\n== {name}: {rounds} rounds ==')
    by = {label: [(r, m1, float(row.get('build_total_s', 'nan'))) for r, l, row, m1 in rows if l == label] for label in labels}
    hashes = {(label, row.get('sa_sha256'), row.get('lcp_sha256')) for r, label, row, m1 in rows}
    for label in labels:
        m1 = [x[1] for x in by[label]]
        m2 = [x[2] for x in by[label]]
        print(f'{label:5s} M1 median {med(m1):.3f} [{min(m1):.3f}-{max(m1):.3f}]   M2 median {med(m2):.3f} [{min(m2):.3f}-{max(m2):.3f}]')
    refm1 = {r: m1 for r, m1, _ in by[ref]}
    refm2 = {r: t for r, _, t in by[ref]}
    for label in labels[1:]:
        q1 = sorted(m1 / refm1[r] for r, m1, _ in by[label])
        q2 = sorted(t / refm2[r] for r, _, t in by[label])
        print(f'{label:5s} / {ref}:  M1 ratio median {med(q1):.4f} [{q1[0]:.4f}-{q1[-1]:.4f}]   M2 ratio median {med(q2):.4f} [{q2[0]:.4f}-{q2[-1]:.4f}]')
    for key in ('build_sais_s', 'build_lcp_s'):
        base = {r: float(row[key]) for r, l, row, m1 in rows if l == ref}
        for label in labels[1:]:
            q = sorted(float(row[key]) / base[r] for r, l, row, m1 in rows if l == label)
            print(f'{label:5s} / {ref}:  {key} ratio median {med(q):.4f} [{q[0]:.4f}-{q[-1]:.4f}]   median {med([float(row[key]) for r, l, row, m1 in rows if l == label]):.3f} s (reference {med(list(base.values())):.3f} s)')
    print('hashes (label, SA, LCP):')
    for h in sorted(hashes):
        print('  ', h[0], (h[1] or '')[:16], (h[2] or '')[:16])
    print('vector_match values:', sorted({row.get('vector_match', '') for _, _, row, _ in rows}))


if sys.argv[1] == '--summarize':
    name, path = sys.argv[2], sys.argv[3]
    lines = [l.rstrip('\n').split('\t') for l in open(path)]
    cols = lines[0]
    rows, labels = [], []
    for f in lines[1:]:
        d = dict(zip(cols, f))
        if d['arm'] not in labels:
            labels.append(d['arm'])
        rows.append((int(d['round']), d['arm'], d, float(d['m1_s'])))
    summary(name, rows, labels)
    sys.exit(0)


name, rounds, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
arms = []
for spec in sys.argv[4].split(','):
    label, rest = spec.split('=', 1)
    dll, _, extra = rest.partition(':')
    arms.append((label, dll, [x for x in extra.split('+') if x]))
bench = os.environ.get('SEQERON_BENCH_DIR', '/tmp/stbench')
vectors = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'sa_vectors.tsv')
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', SEQERON_BENCH_DIR=bench)
env.pop('DOTNET_GCHeapHardLimit', None)
KEYS = ['build_prepare_s', 'build_sais_s', 'build_lcp_s', 'build_total_s', 'build_pack_s', 'peak_rss_hwm_after_build', 'gc_allocated_bytes_per_char', 'sa_sha256', 'lcp_sha256', 'vector_match']


def run(label, dll, extra):
    args = ['dotnet', dll, 'build', '--input', f'{bench}/data/{name}.txt', '--name', name, '--sa-kernel', 'pointer', '--lcp-kernel', 'direct', '--verify', vectors] + extra
    txt = subprocess.run(args, env=env, capture_output=True, text=True).stdout
    row = {}
    for line in txt.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R' and f[1] == 'build' and f[2] in KEYS:
            row[f[2]] = f[3]
    return row


rows = []  # (round, arm, dict)
with open(out, 'w') as fh:
    fh.write('round\tarm\t' + '\t'.join(KEYS) + '\tm1_s\n')
    for r in range(rounds):
        order = arms[r % len(arms):] + arms[:r % len(arms)]
        for label, dll, extra in order:
            row = run(label, dll, extra)
            m1 = float(row.get('build_sais_s', 'nan')) + float(row.get('build_lcp_s', 'nan'))
            rows.append((r, label, row, m1))
            fh.write(f'{r}\t{label}\t' + '\t'.join(row.get(k, '') for k in KEYS) + f'\t{m1:.4f}\n')
            fh.flush()
            print(f'round {r} {label}: M1 {m1:.3f} s, total {row.get("build_total_s")} s, {row.get("sa_sha256", "")[:8]}', flush=True)

summary(name, rows, [a[0] for a in arms])
