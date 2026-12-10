#!/usr/bin/env python3
"""S2.15 gate rows G4.1 - G4.8 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the rows of the S1 gate re-run on this machine against the S1 head, by alternating arms with the null.
Arms (fresh processes, one per figure): S = the S1 head (56456a72), Sn = the S1 head again (the null), H = the head under test. Every round runs the three arms once; the order is rotated by one place per round
(S Sn H, Sn H S, H S Sn, ...), the method of the S2.12 / S2.14 arms. The statistic is the ratio of the medians over the rounds (the median of the per-round ratios and its range are printed too); the ratio is
"speed": S / H for a time or a size, H / S for a throughput; the null ratio is the same with Sn in the place of H. Verdict of a gate row: ratio >= 0.97 (MET) or below (NOT MET), the null beside it, never rescued.
Figures (one command each, one input):
  build10m      gate1b9 `build` on dna_10m (in-memory SA + LCP + child table, 1 thread): build_total_s (G4.1), index_bytes_core_per_char (G4.4), peak_rss_bytes_per_char (G4.5); the libsais vector check must read 1
  query10m      Bench `query` on dna_10m, --min-seconds 2: count_present_qps (G4.2), locate_findall_pps (G4.3), 1 thread
  container100m Bench `sesa build` on dna_100m, Full, 4 threads, --keep false: rssanon_peak_mb (G4.6), wall_s (G4.7); S = the S1 builder (SesaBuilder), H = the public builder (EsaIndexBuilder)
  open10m       gate1b9 `open` on the dna_10m container that the S1 builder wrote: first_open_s, first_query_s, warm_open_median_s (G4.8, reported)
usage: g4_arms.py <figure> <rounds> [<out prefix>]       default prefix <RESULTS_DIR>/results_s215_g4_<figure>  ->  <prefix>.tsv (raw rows), <prefix>.txt (summary)
environment: S215_DIR, SEQERON_BENCH_DIR, RESULTS_DIR as in common.sh. Run one figure at a time on an idle machine."""
import os, shutil, statistics, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ['PATH'] = os.environ.get('PATH', '') + ':/root/.dotnet'
os.environ.update(DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', DOTNET_gcServer='0')
os.environ.pop('DOTNET_GCHeapHardLimit', None)
S = os.environ.get('S215_DIR', '/tmp/stbench/s215')
D = os.environ.get('SEQERON_BENCH_DIR', '/tmp/stbench')
RESULTS = os.environ.get('RESULTS_DIR', os.path.normpath(os.path.join(HERE, '..', '..', 'bench')))
VEC = os.path.normpath(os.path.join(HERE, '..', '..', 'sa_vectors.tsv'))
ANALYSIS_ARMS = ['S', 'Sn', 'H']
DLL = 'SuffixTree.Esa.Bench.dll'
CONTAINER10M = os.path.join(D, 's25', 'work_dna_10m', 'out.sesa') if os.path.exists(os.path.join(D, 's25', 'work_dna_10m', 'out.sesa')) else '/tmp/stbench/s25/work_dna_10m/out.sesa'
WORK = os.path.join(S, 'g4_work')

# figure -> (command per arm, metrics: (row id, metric name, direction: 'time' | 'size' | 'rate' | 'report'), settle seconds between processes)
def build_cmd(kind):
    gate = os.path.join(S, 'gate_s1' if kind == 'S1' else 'gate_new', DLL)
    return lambda: ['dotnet', gate, 'build', os.path.join(D, 'data', 'dna_10m.txt'), 'dna_10m', VEC]

def query_cmd(kind):
    bench = os.path.join(S, 'bin_s1_bench' if kind == 'S1' else 'bin_new_bench', DLL)
    return lambda: ['dotnet', bench, 'query', '--input', os.path.join(D, 'data', 'dna_10m.txt'), '--name', 'dna_10m', '--queries', D, '--min-seconds', '2']

def container_cmd(kind):
    bench = os.path.join(S, 'bin_s1_bench' if kind == 'S1' else 'bin_new_bench', DLL)
    return lambda: ['dotnet', bench, 'sesa', 'build', '--input', os.path.join(D, 'data', 'dna_100m.txt'), '--work', WORK, '--label', 'dna_100m', '--threads', '4', '--keep', 'false']

def open_cmd(kind):
    gate = os.path.join(S, 'gate_s1' if kind == 'S1' else 'gate_new', DLL)
    return lambda: ['dotnet', gate, 'open', CONTAINER10M, os.path.join(D, 'queries', 'dna_10m.present20.txt')]

FIGURES = {
    'build10m': (build_cmd, [('G4.1', 'build_total_s', 'time'), ('G4.4', 'index_bytes_core_per_char', 'size'), ('G4.5', 'peak_rss_bytes_per_char', 'size'), ('check', 'vector_match', 'check')], 1),
    'query10m': (query_cmd, [('G4.2', 'count_present_qps', 'rate'), ('G4.3', 'locate_findall_pps', 'rate')], 1),
    'container100m': (container_cmd, [('G4.6', 'rssanon_peak_mb', 'size'), ('G4.7', 'wall_s', 'time')], 6),
    'open10m': (open_cmd, [('G4.8', 'first_open_s', 'report'), ('G4.8', 'first_query_s', 'report'), ('G4.8', 'warm_open_median_s', 'report')], 1),
}


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    rows = {}
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if len(f) >= 5 and f[0] == 'R':
            rows.setdefault(f[2], f[3])
    return p.returncode, rows


def main():
    figure, rounds = sys.argv[1], int(sys.argv[2])
    prefix = sys.argv[3] if len(sys.argv) > 3 else os.path.join(RESULTS, 'results_s215_g4_' + figure)
    mk, metrics, settle = FIGURES[figure]
    cmds = {'S': mk('S1'), 'Sn': mk('S1'), 'H': mk('H')}
    head = subprocess.run(['git', '-C', os.path.join(S, 'wt_new'), 'rev-parse', '--short=8', 'HEAD'], capture_output=True, text=True).stdout.strip()
    s1 = subprocess.run(['git', '-C', os.path.join(S, 'wt_s1'), 'rev-parse', '--short=8', 'HEAD'], capture_output=True, text=True).stdout.strip()
    if figure == 'open10m':
        sha = subprocess.run(['sha256sum', CONTAINER10M], capture_output=True, text=True).stdout.split()[0]
        assert sha == '21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026', 'the dna_10m container of the S1 builder is not the reference: ' + sha
    subprocess.run(['bash', '-c', '. "%s/common.sh"; quiet; drift g4_%s_start' % (HERE, figure)])
    raw = []
    for r in range(1, rounds + 1):
        order = ANALYSIS_ARMS[(r - 1) % 3:] + ANALYSIS_ARMS[:(r - 1) % 3]
        for pos, arm in enumerate(order):
            shutil.rmtree(WORK, ignore_errors=True); os.makedirs(WORK)
            subprocess.run(['sync']); time.sleep(settle)
            load = ' '.join(open('/proc/loadavg').read().split()[:1])
            rc, rows = run(cmds[arm]())
            shutil.rmtree(WORK, ignore_errors=True)
            for rid, metric, kind in metrics:
                raw.append((figure, r, pos + 1, arm, rid, metric, rows.get(metric, 'nan'), rc, load))
            print('round %d %s rc=%d %s' % (r, arm, rc, ' '.join('%s=%s' % (m, rows.get(m, 'nan')) for _, m, _ in metrics)), flush=True)
    subprocess.run(['bash', '-c', '. "%s/common.sh"; drift g4_%s_end' % (HERE, figure)])
    with open(prefix + '.tsv', 'w') as f:
        f.write('figure\tround\tposition\tarm\trow\tmetric\tvalue\trc\tload1\n')
        for x in raw: f.write('\t'.join(str(v) for v in x) + '\n')
    lines = ['S2.15 G4 figure %s (head %s against the S1 head %s, %d rounds, arms S / Sn (null) / H, rotated by one place per round)' % (figure, head, s1, rounds)]
    allmet = True
    for rid, metric, kind in metrics:
        v = {a: {x[1]: float(x[6]) for x in raw if x[3] == a and x[5] == metric and x[6] != 'nan'} for a in ANALYSIS_ARMS}
        if not all(v[a] for a in ANALYSIS_ARMS):
            lines.append('%s %s: no values (rc %s)' % (rid, metric, sorted({x[7] for x in raw})))
            allmet = False
            continue
        med = {a: statistics.median(v[a].values()) for a in ANALYSIS_ARMS}
        def ratio(base, other):  # "speed": base / other for a time or a size, other / base for a rate
            return (med[base] / med[other]) if kind in ('time', 'size', 'report', 'check') else (med[other] / med[base])
        def per_round(base, other):
            q = sorted(((v[base][k] / v[other][k]) if kind in ('time', 'size', 'report', 'check') else (v[other][k] / v[base][k])) for k in v[base] if k in v[other])
            return statistics.median(q), q[0], q[-1]
        rh, rn = ratio('S', 'H'), ratio('S', 'Sn')
        ph, pn = per_round('S', 'H'), per_round('S', 'Sn')
        verdict = ''
        if kind in ('time', 'size', 'rate'):
            ok = rh >= 0.97; allmet = allmet and ok
            verdict = ' -> %s' % ('MET' if ok else 'NOT MET') + ('' if ok or rn >= 0.97 else ' (the null is below 0.97 too: flagged, not rescued)')
        lines.append('%s %s (%s): medians S %.6g [%.6g - %.6g], Sn %.6g, H %.6g [%.6g - %.6g]; speed ratio S1 head vs head %.4f (per-round median %.4f [%.4f - %.4f]); null %.4f (per-round median %.4f [%.4f - %.4f])%s' % (
            rid, metric, kind, med['S'], min(v['S'].values()), max(v['S'].values()), med['Sn'], med['H'], min(v['H'].values()), max(v['H'].values()), rh, ph[0], ph[1], ph[2], rn, pn[0], pn[1], pn[2], verdict))
    open(prefix + '.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    sys.exit(0 if allmet else 1)


main()
