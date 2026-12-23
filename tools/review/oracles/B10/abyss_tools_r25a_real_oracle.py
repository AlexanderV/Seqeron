#!/usr/bin/env python3
"""Real-binary oracle for the ABySS 2.3.7 tools ported in R25a (F2300..): apt `abyss` 2.3.7 (`/usr/lib/abyss/{AdjList,abyss-todot,MergeContigs,abyss-map,Overlap,SimpleGraph,abyss-scaffold,abyss-fac}`).

Rows (kind):
  adjlist      AdjList -kK -mM [--SS] --FORMAT contigs.fa
  todot        abyss-todot [-kK] --FORMAT graph      (graph = adj / dot / gfa1 / gfa2 / asqg / sam / fasta written by the binaries)
  mergecontigs MergeContigs -kK [--merged] [-g g --FORMAT] -o out.fa contigs.fa [graph] paths
  map          abyss-map -j1 -lL [--SS] reads.fa target.fa
  overlap      Overlap -kK [-mM] [--no-scaffold] [--no-merge-repeat] [--SS] -g g.adj -o out.fa contigs.fa graph estimates(.dist or dot)
  simplegraph  SimpleGraph -kK [-nN] [-sS] [-dD] [--no-scaffold] [--extend] -j1 -o out.path graph.adj est.dist
  scaffold     abyss-scaffold -kK -sS -nN -g out.dot GRAPH est.dist.dot      (GRAPH in gfa1 / gfa2 / asqg / fasta / sam / dot / adj)
Command lines are frozen relative to the working directory (they are echoed by the SAM outputs). Aborted runs keep exit != 0 and no output.
Usage: python3 -I abyss_tools_r25a_real_oracle.py OUT.jsonl [SCALE=1]   (needs apt abyss 2.3.7). Seeds are fixed."""
import json, os, random, subprocess, sys, tempfile

L = '/usr/lib/abyss/'
rc = lambda s: s[::-1].translate(str.maketrans('ACGTRYMKSWBDHVNacgtrymkswbdhvn', 'TGCAYRKMSWVHDBNtgcayrkmswvhdbn'))
FORMATS = ['adj', 'dot', 'gfa1', 'gfa2', 'asqg', 'sam']


class Run:
    def __init__(self, td, rows):
        self.td, self.rows = td, rows

    def write(self, name, text):
        with open(os.path.join(self.td, name), 'w') as f: f.write(text)

    def read(self, name):
        p = os.path.join(self.td, name)
        return open(p).read() if os.path.exists(p) else None

    def clean(self):
        for f in os.listdir(self.td): os.unlink(os.path.join(self.td, f))

    def run(self, tool, args):
        try:
            p = subprocess.run([L + tool] + args, cwd=self.td, capture_output=True, text=True, timeout=20)
        except subprocess.TimeoutExpired:
            return None
        return p


def contig_set(rng, k, ambig=False):
    """Contigs cut from a genome with repeats so that many ends overlap by k-1 or fewer bases, plus repeats and reverse complements."""
    G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(200, 900)))
    if rng.random() < .5:
        r = rng.randint(k, 3 * k); a = rng.randrange(0, len(G) - r); b = rng.randrange(0, len(G) - r)
        G = G[:b] + G[a:a + r] + G[b + r:]
    if rng.random() < .2:
        u = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 4)))
        b = rng.randrange(0, len(G) - 60); G = G[:b] + (u * 60)[:60] + G[b + 60:]
    contigs = []
    pos = 0
    while pos < len(G) - k and len(contigs) < 14:
        ln = rng.randint(k, max(k + 1, 4 * k))
        c = G[pos:pos + ln]
        if len(c) < k: break
        contigs.append(c)
        mode = rng.random()
        if mode < .5: ov = k - 1
        elif mode < .75: ov = rng.randint(1, k - 1)
        elif mode < .85: ov = 0
        else: ov = -rng.randint(1, 30)
        pos += max(1, len(c) - ov)
    for _ in range(rng.randint(0, 3)):
        c = rng.choice(contigs)
        t = rng.random()
        if t < .4: d = rc(c)
        elif t < .7: d = c[-(k - 1):] + ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, k)))
        else: d = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, k))) + c[:k - 1]
        if len(d) >= k: contigs.append(d)
    contigs = [rc(c) if rng.random() < .3 else c for c in contigs]
    if ambig and rng.random() < .3:
        i = rng.randrange(len(contigs)); c = list(contigs[i])
        for _ in range(rng.randint(1, 3)):
            c[rng.randrange(len(c))] = rng.choice('NRYMKSWBDHVacgtn')
        contigs[i] = ''.join(c)
    return G, contigs


def fasta(rng, contigs, comments=True):
    return ''.join('>%d%s\n%s\n' % (i, ' %d %d' % (len(c), rng.randint(0, 5000)) if comments else '', c) for i, c in enumerate(contigs))


def parse_adj(text):
    lengths, edges, names = {}, {}, []
    for line in text.splitlines():
        head, a, b = line.split(';')
        n, ln, _ = head.split()
        names.append(n); lengths[n] = int(ln)
        for sense, part in enumerate((a, b)):
            toks = part.split()
            i = 0
            u = n + ('-' if sense else '+')
            edges[u] = []
            while i < len(toks):
                v = toks[i]; i += 1
                if i < len(toks) and toks[i].startswith('['): i += 1
                if sense: v = v[:-1] + ('-' if v[-1] == '+' else '+')
                edges[u].append(v)
    return names, lengths, edges


flip = lambda v: v[:-1] + ('-' if v[-1] == '+' else '+')


def walk(rng, names, edges, allow_gap=True):
    u = rng.choice(names) + rng.choice('+-')
    path = [u]
    for _ in range(rng.randint(1, 5)):
        if edges.get(u) and rng.random() < .85:
            u = rng.choice(edges[u]); path.append(u)
        elif allow_gap and rng.random() < .7:
            u = rng.choice(names) + rng.choice('+-'); path += ['%dN' % rng.randint(1, 60), u]
        else: break
    return path


def gen_adjlist(R, rng, rows):
    k = rng.choice([5, 8, 11, 15, 21, 25, 31])
    _, contigs = contig_set(rng, k, ambig=True)
    R.write('c.fa', fasta(rng, contigs, rng.random() < .9))
    m = rng.choice([None, 0, 1, 3, k // 2, k - 2, k - 1, 50]); m = None if m is not None and m < 0 else m
    ss = rng.random() < .15
    fmt = rng.choice(FORMATS)
    args = ['-k%d' % k] + (['-m%d' % m] if m is not None else []) + (['--SS'] if ss else []) + ['--' + fmt, 'c.fa']
    p = R.run('AdjList', args)
    if p is None: return
    rows.append({'kind': 'adjlist', 'k': k, 'm': m, 'ss': ss, 'format': fmt, 'fasta': R.read('c.fa'), 'cmd': ' '.join([L + 'AdjList'] + args), 'exit': p.returncode, 'out': p.stdout})


def gen_todot(R, rng, rows):
    k = rng.choice([8, 15, 21, 31])
    _, contigs = contig_set(rng, k)
    R.write('c.fa', fasta(rng, contigs, rng.random() < .85))
    src = rng.choice(FORMATS + ['fasta', 'meancov', 'gfa2', 'gfa1', 'asqg'])
    if src == 'fasta':
        R.write('g', R.read('c.fa'))
    else:
        p = R.run('AdjList', ['-k%d' % k, '-m%d' % rng.choice([0, 3]), '--' + ('dot' if src == 'meancov' else src), 'c.fa'])
        if p is None or p.returncode: return
        R.write('g', p.stdout)
    fmt = rng.choice(FORMATS + ['dot-meancov'])
    args = ['-k%d' % k, '--' + fmt, 'g']
    p = R.run('abyss-todot', args)
    if p is None: return
    rows.append({'kind': 'todot', 'k': k, 'format': fmt, 'source': src, 'graph': R.read('g'), 'cmd': ' '.join([L + 'abyss-todot'] + args), 'exit': p.returncode, 'out': p.stdout})


def gen_mergecontigs(R, rng, rows):
    k = rng.choice([8, 15, 21, 25, 31])
    _, contigs = contig_set(rng, k)
    if rng.random() < .25:                                  # disagreeing ends: overlap alignment / 'n'
        i = rng.randrange(len(contigs)); c = list(contigs[i])
        for _ in range(rng.randint(1, 3)):
            p = rng.choice([rng.randrange(min(k, len(c))), len(c) - 1 - rng.randrange(min(k, len(c)))])
            c[p] = rng.choice('ACGTNn')
        contigs[i] = ''.join(c)
    R.write('c.fa', fasta(rng, contigs))
    p = R.run('AdjList', ['-k%d' % k, '-m%d' % rng.choice([0, 0, 3, k // 2]), 'c.fa'])
    if p is None or p.returncode: return
    R.write('g.adj', p.stdout)
    names, _, edges = parse_adj(p.stdout)
    paths = []
    nid = len(names)
    for _ in range(rng.randint(1, 3)):
        paths.append('%d\t%s' % (nid, ' '.join(walk(rng, names, edges))))
        nid += 1
    if rng.random() < .15: paths.append(rng.choice(names))  # an empty path removes a contig
    R.write('p.path', ''.join(x + '\n' for x in paths))
    merged = rng.random() < .15
    graph = rng.random() < .7
    fmt = rng.choice(FORMATS[:4] + ['dot-meancov', 'sam', None])
    use_adj = rng.random() < .85
    args = ['-k%d' % k] + (['--merged'] if merged else []) + (['-g', 'o.g'] if graph and use_adj else []) + (['--' + fmt] if fmt and graph and use_adj else []) + \
        ['-o', 'o.fa', 'c.fa'] + (['g.adj'] if use_adj else []) + ['p.path']
    p = R.run('MergeContigs', args)
    if p is None: return
    rows.append({'kind': 'mergecontigs', 'k': k, 'merged': merged, 'writeGraph': graph and use_adj, 'format': fmt, 'fasta': R.read('c.fa'), 'graph': R.read('g.adj') if use_adj else None,
                 'paths': R.read('p.path'), 'cmd': ' '.join([L + 'MergeContigs'] + args), 'exit': p.returncode, 'out': R.read('o.fa') if p.returncode == 0 else None,
                 'outGraph': R.read('o.g') if p.returncode == 0 else None})


def gen_map(R, rng, rows):
    nt = rng.randint(1, 8)
    base = ''.join(rng.choice('ACGT') for _ in range(rng.randint(200, 1500)))
    targets = []
    for i in range(nt):
        a = rng.randrange(0, len(base) - 60); ln = rng.randint(20, 400)
        t = base[a:a + ln] if rng.random() < .7 else ''.join(rng.choice('ACGT') for _ in range(ln))
        if rng.random() < .15: t = t[:len(t) // 2] + 'N' * rng.randint(1, 5) + t[len(t) // 2:]
        if rng.random() < .1: t = t.lower()
        if rng.random() < .1: t = (t[:20] * 8)[:ln]
        targets.append(rc(t) if rng.random() < .4 else t)
    R.write('t.fa', ''.join('>%d %d %d\n%s\n' % (i, len(t), rng.randint(1, 999), t) for i, t in enumerate(targets)))
    reads = []
    for i in range(rng.randint(5, 60)):
        t = rng.choice(targets).upper()
        ln = rng.randint(10, 100); a = rng.randrange(0, max(1, len(t) - 5))
        r = t[a:a + ln] or 'ACGT'
        r = list(r)
        for _ in range(rng.choice([0, 0, 1, 2, 4])):
            r[rng.randrange(len(r))] = rng.choice('ACGTNacgt')
        r = ''.join(r)
        if rng.random() < .2: r = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 15))) + r
        if rng.random() < .5: r = rc(r)
        reads.append(('r%d/%d' % (i // 2, i % 2 + 1), r))
    R.write('r.fa', ''.join('>%s\n%s\n' % x for x in reads))
    l = rng.choice([None, 1, 8, 15, 20, 30, 40])
    ss = rng.random() < .2
    args = ['-j1'] + (['-l%d' % l] if l else []) + (['--SS'] if ss else []) + ['r.fa', 't.fa']
    p = R.run('abyss-map', args)
    if p is None: return
    rows.append({'kind': 'map', 'l': l, 'ss': ss, 'target': R.read('t.fa'), 'reads': reads, 'cmd': ' '.join([L + 'abyss-map'] + args), 'exit': p.returncode, 'out': p.stdout})


def estimate_problem(R, rng, k):
    """Contigs tiling a genome in order (with overlaps and gaps), the AdjList graph and noisy distance estimates between neighbours (both directions)."""
    G = ''.join(rng.choice('ACGT') for _ in range(3000))
    if rng.random() < .4:
        r = rng.randint(k, 120); a = rng.randrange(0, 2000); b = rng.randrange(0, 2000)
        G = G[:b] + G[a:a + r] + G[b + r:]
    if rng.random() < .15:
        u = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 3)))
        for _ in range(4):
            b = rng.randrange(0, 2800); G = G[:b] + (u * 80)[:80] + G[b + 80:]
    spans = []
    pos = 0
    n = rng.randint(3, 9)
    while len(spans) < n and pos < len(G) - 2 * k:
        ln = rng.randint(k, 250)
        spans.append((pos, min(len(G), pos + ln)))
        t = rng.random()
        gap = -(k - 1) if t < .25 else -rng.randint(1, k - 1) if t < .5 else rng.randint(0, 80)
        pos = max(pos + 1, pos + ln + gap)
    if rng.random() < .4:                                   # an extra branch contig
        a = rng.randrange(0, 2500); spans.append((a, a + rng.randint(k, 200)))
    orient = [rng.random() < .35 for _ in spans]
    contigs = [rc(G[a:b]) if o else G[a:b] for (a, b), o in zip(spans, orient)]
    R.write('c.fa', fasta(rng, contigs))
    p = R.run('AdjList', ['-k%d' % k, '-m%d' % rng.choice([0, 0, 0, max(1, k // 2)]), 'c.fa'])
    if p is None or p.returncode: return None
    R.write('g.adj', p.stdout)
    node = lambda i, fwd: '%d%s' % (i, '+' if fwd != orient[i] else '-')     # fwd: along the genome
    order = sorted(range(len(spans)), key=lambda i: spans[i])
    est = {}
    for x, i in enumerate(order):
        for j in order[x + 1:x + 1 + rng.randint(1, 3)]:
            if rng.random() < .15: continue
            d = spans[j][0] - spans[i][1] + rng.choice([0, 0, 0, 1, -1, 3, -4, 15, -20])
            n_pairs = rng.randint(1, 30); sd = rng.choice([0.5, 1.2, 3.0, 8.0, 20.0])
            if rng.random() < .06: j = rng.randrange(len(spans))
            if i == j: continue
            est[(node(i, True), node(j, True))] = (d, n_pairs, sd)
            est[(flip(node(j, True)), flip(node(i, True)))] = (d, n_pairs, sd)
    return contigs, est


def dist_text(rng, contigs, est):
    out = []
    for i in range(len(contigs)):
        strands = []
        for s in '+-':
            u = '%d%s' % (i, s)
            vs = [(v if s == '+' else flip(v), e) for (x, v), e in est.items() if x == u]
            strands.append(''.join(' %s,%d,%d,%.1f' % (v, *e) for v, e in vs))
        if any(strands) or rng.random() < .2:
            out.append('%d%s ;%s\n' % (i, strands[0], strands[1]))
    return ''.join(out)


def dot_text(k, est):
    return 'digraph dist {\ngraph [k=%d s=100 n=2]\n' % k + ''.join('"%s" -> "%s" [d=%d e=%.1f n=%d]\n' % (u, v, e[0], e[2], e[1]) for (u, v), e in est.items()) + '}\n'


def gen_overlap(R, rng, rows):
    k = rng.choice([15, 21, 25, 31])
    r = estimate_problem(R, rng, k)
    if r is None: return
    contigs, est = r
    dot = rng.random() < .2
    R.write('e', dot_text(k, dict(sorted(est.items()))) if dot else dist_text(rng, contigs, est))
    m = rng.choice([None, None, 1, 10, 20])
    ns = rng.random() < .15; nm = rng.random() < .15; ss = rng.random() < .1
    fmt = rng.choice(['adj', 'adj', 'dot', 'gfa1', 'sam', 'asqg'])
    args = ['-k%d' % k] + (['-m%d' % m] if m else []) + (['--no-scaffold'] if ns else []) + (['--no-merge-repeat'] if nm else []) + (['--SS'] if ss else []) + \
        ['--' + fmt, '-g', 'o.g', '-o', 'o.fa', 'c.fa', 'g.adj', 'e']
    p = R.run('Overlap', args)
    if p is None: return
    rows.append({'kind': 'overlap', 'k': k, 'm': m, 'noScaffold': ns, 'noMask': nm, 'ss': ss, 'format': fmt, 'dot': dot, 'fasta': R.read('c.fa'), 'graph': R.read('g.adj'), 'estimates': R.read('e'),
                 'cmd': ' '.join([L + 'Overlap'] + args), 'exit': p.returncode, 'out': R.read('o.fa') if p.returncode == 0 else None,
                 'outGraph': R.read('o.g') if p.returncode == 0 else None, 'stdout': p.stdout if p.returncode == 0 else None})


def gen_simplegraph(R, rng, rows):
    k = rng.choice([15, 21, 25, 31])
    r = estimate_problem(R, rng, k)
    if r is None: return
    contigs, est = r
    names, lengths, edges = parse_adj(R.read('g.adj'))
    # add scaffold edges so that paths through the graph can satisfy the estimates
    lines = R.read('g.adj').splitlines()
    extra = {}
    for (u, v), (d, _, _) in est.items():
        if d < 0 or rng.random() < .4:
            if v not in edges[u] and v not in extra.get(u, {}):
                dd = d if d != -(k - 1) else None
                extra.setdefault(u, {})[v] = dd
                if u != flip(v): extra.setdefault(flip(v), {})[flip(u)] = dd
    out = []
    for line, n in zip(lines, names):
        head, a, b = line.split(';')
        for sense, s in enumerate('+-'):
            add = ''.join(' %s%s' % (flip(v) if sense else v, '' if d is None else ' [d=%d]' % d) for v, d in extra.get(n + s, {}).items())
            if sense: b += add
            else: a = a.rstrip('\t') + add + '\t'
        out.append(head + ';' + a + ';' + b)
    R.write('g2.adj', ''.join(x + '\n' for x in out))
    R.write('e.dist', dist_text(rng, contigs, est))
    n = rng.choice([None, 2, 5, 10]); s = rng.choice([None, 30, 100, 200]); d = rng.choice([None, None, 0, 6, 40])
    ns = rng.random() < .15; ex = rng.random() < .2
    args = ['-k%d' % k] + (['-n%d' % n] if n else []) + (['-s%d' % s] if s else []) + (['-d%d' % d] if d is not None else []) + (['--no-scaffold'] if ns else []) + \
        (['--extend'] if ex else []) + ['-j1', '-o', 'o.path', 'g2.adj', 'e.dist']
    p = R.run('SimpleGraph', args)
    if p is None: return
    rows.append({'kind': 'simplegraph', 'k': k, 'n': n, 's': s, 'd': d, 'noScaffold': ns, 'extend': ex, 'graph': R.read('g2.adj'), 'estimates': R.read('e.dist'),
                 'cmd': ' '.join([L + 'SimpleGraph'] + args), 'exit': p.returncode, 'out': R.read('o.path') if p.returncode == 0 else None, 'stdout': p.stdout if p.returncode == 0 else None})


def gen_scaffold(R, rng, rows):
    k = rng.choice([15, 21, 25, 31])
    r = estimate_problem(R, rng, k)
    if r is None: return
    contigs, est = r
    src = rng.choice(['gfa1', 'gfa2', 'asqg', 'fasta', 'sam', 'dot', 'adj'])
    if src == 'fasta':
        R.write('g', R.read('c.fa'))
    else:
        p = R.run('AdjList', ['-k%d' % k, '-m0', '--' + src, 'c.fa'])
        if p is None or p.returncode: return
        R.write('g', p.stdout)
    R.write('e.dot', dot_text(k, dict(sorted(est.items()))))
    s = rng.choice([30, 100, 200]); n = rng.choice([1, 3, 10])
    args = ['-k%d' % k, '-s%d' % s, '-n%d' % n, '-g', 'o.dot', 'g', 'e.dot']
    p = R.run('abyss-scaffold', args)
    if p is None: return
    rows.append({'kind': 'scaffold', 'k': k, 's': s, 'n': n, 'source': src, 'graph': R.read('g'), 'estimates': R.read('e.dot'), 'cmd': ' '.join([L + 'abyss-scaffold'] + args),
                 'exit': p.returncode, 'out': p.stdout if p.returncode == 0 else None, 'outGraph': R.read('o.dot') if p.returncode == 0 else None})


def main():
    out = sys.argv[1]; scale = float(sys.argv[2]) if len(sys.argv) > 2 else 1
    ver = subprocess.run([L + 'AdjList', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    plan = [(gen_adjlist, 220), (gen_todot, 260), (gen_mergecontigs, 260), (gen_map, 160), (gen_overlap, 240), (gen_simplegraph, 240), (gen_scaffold, 160)]
    rows = []
    with tempfile.TemporaryDirectory() as td:
        R = Run(td, rows)
        for gi, (gen, n) in enumerate(plan):
            for ci in range(int(n * scale)):
                rng = random.Random(2300000 + 10000 * gi + ci)
                R.clean()
                gen(R, rng, rows)
    with open(out, 'w') as f:
        for r in rows:
            r['binary'] = ver
            f.write(json.dumps(r) + '\n')
    stats = {}
    for r in rows:
        s = stats.setdefault(r['kind'], [0, 0])
        s[0] += 1; s[1] += r['exit'] != 0
    print('rows/aborted', stats, file=sys.stderr)


if __name__ == '__main__':
    main()
