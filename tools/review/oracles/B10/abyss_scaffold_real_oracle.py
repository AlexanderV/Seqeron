#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `abyss-scaffold` on branching graphs (R23a, F2145): apt `abyss` 2.3.7 (`/usr/lib/abyss/abyss-scaffold`).

Rows (JSON lines):
  {"kind": "sc", "case": i, "k": k, "args": ["-n", "2", ...], "fai": "<.fai text>", "dists": ["<DistanceEst .dist text>", ...], "dot_form": bool (the edges are given as a dot file), "exit": 0,
   "out": "<-o file>", "stderr": "...", "dot": "<-g file or ''>"}

Synthetic distance-estimate graphs (the abyss-pe libraries give only linear chains): chains of oriented contigs with distance estimates (gaps and exact overlaps with standard deviation 0), plus forks, bubbles
(two branches between two contigs), repeat contigs (several in / out edges), tips, transitive edges, two-cycles, weak edges, edges that are invalid (overlap larger than a contig), missing complementary
edges; option sets over -n / -s (single values and `-n A-B:S`, `-s A-B`, `--grid`, `--line`), `--complex`, `--SS`, `--min-gap`, `--max-gap`, `-G`, `-g`.
Rows whose run aborts are not frozen (counted). Usage: python3 -I abyss_scaffold_real_oracle.py OUT.jsonl [N=600]   (needs apt abyss 2.3.7; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1)."""
import json, os, random, subprocess, sys, tempfile

SC = '/usr/lib/abyss/abyss-scaffold'


def sg(v):
    return '-' if v & 1 else '+'


def make_graph(rng, k):
    n = rng.randint(6, 40)
    lengths = [rng.choice([rng.randint(k, 120), rng.randint(100, 800), rng.randint(500, 4000)]) for _ in range(n)]
    edges = {}   # (u, v) -> (d, pairs, sd), complement-closed unless dropped later
    order = list(range(n)); rng.shuffle(order)

    def est(overlap=False):
        if overlap:
            return (-rng.randint(1, k - 1), rng.randint(1, 40), 0.0)
        return (rng.randint(-k + 2, 300), rng.randint(1, 40), round(rng.uniform(0.5, 40), 1))

    def add(u, v, e):
        if u // 2 == v // 2 and u == v: return
        edges[(u, v)] = e
        edges[(v ^ 1, u ^ 1)] = e
    i = 0
    chains = []
    while i < n:
        ln = rng.randint(2, 9)
        ch = [2 * c + rng.randint(0, 1) for c in order[i:i + ln]]
        chains.append(ch); i += ln
    for ch in chains:
        for a, b in zip(ch, ch[1:]):
            add(a, b, est(rng.random() < .2))
    allv = [2 * c + s for c in range(n) for s in (0, 1)]
    for ch in chains:  # features
        if len(ch) >= 3 and rng.random() < .5:      # transitive edge
            a, b = rng.sample(range(len(ch)), 2)
            if a < b - 1: add(ch[a], ch[b], est())
        if len(ch) >= 3 and rng.random() < .25:     # two-cycle
            a = rng.randrange(len(ch) - 1); edges[(ch[a + 1], ch[a])] = est(); edges[(ch[a] ^ 1, ch[a + 1] ^ 1)] = edges[(ch[a + 1], ch[a])]
    for _ in range(rng.choice([0, 1, 2, 3, 5])):     # forks / repeats: a vertex with several successors
        u = rng.choice(allv); v = rng.choice(allv)
        if u // 2 != v // 2: add(u, v, est(rng.random() < .15))
    for _ in range(rng.choice([0, 1, 2])):           # bubbles: u -> x1, x2 -> w
        if n >= 6:
            u, x1, x2, w = (2 * c + rng.randint(0, 1) for c in rng.sample(range(n), 4))
            for a, b in [(u, x1), (u, x2), (x1, w), (x2, w)]: add(a, b, est())
    for _ in range(rng.choice([0, 0, 1, 2])):        # tips
        u, t = rng.choice(allv), rng.choice(allv)
        if u // 2 != t // 2: add(u, t, est())
    if rng.random() < .15:                           # invalid edge: overlap larger than a contig
        u = rng.choice(allv); v = rng.choice(allv)
        if u // 2 != v // 2: add(u, v, (-max(lengths[u // 2], lengths[v // 2]) - rng.randint(0, 30), 3, 0.0))
    return n, lengths, edges


def dist_text(n, edges, rng, drop):
    out = [[] for _ in range(2 * n)]
    for (u, v), e in edges.items():
        out[u].append((v, e))
    if drop:   # remove some complementary edges from the file
        keep = set()
        for (u, v), e in sorted(edges.items()):
            comp = (v ^ 1, u ^ 1)
            if comp in keep and rng.random() < .5: continue
            keep.add((u, v))
        out = [[] for _ in range(2 * n)]
        for (u, v) in sorted(keep): out[u].append((v, edges[(u, v)]))
    lines = []
    for c in range(n):
        def fmt(w):
            s = w & 1
            items = out[w][:]
            rng.shuffle(items)
            return ' '.join(f'{t // 2}{sg(t ^ s)},{e[0]},{e[1]},{e[2]:.1f}' for t, e in items)
        a, b = fmt(2 * c), fmt(2 * c + 1)
        if not a and not b and rng.random() < .5: continue
        lines.append(f'{c} {a} ;{(" " + b) if b else ""}')
    return '\n'.join(lines) + '\n'


def dot_text(n, edges, rng, k):
    es = sorted(edges.items())
    rng.shuffle(es)
    lines = ['digraph dist {', f'graph [k={k}]', f'edge [d={-(k - 1)}]']
    for (u, v), (d, p, sd) in es:
        lines.append(f'"{u // 2}{sg(u)}" -> "{v // 2}{sg(v)}" [d={d} e={sd:.1f} n={p}]')
    lines.append('}')
    return '\n'.join(lines) + '\n'


def main():
    outp = sys.argv[1]; target = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    ver = subprocess.run([SC, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2304)
    rows = 0; aborted = 0; tries = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        while rows < target:
            tries += 1
            k = rng.choice([21, 25, 31])
            n, lengths, edges = make_graph(rng, k)
            fai = ''.join(f'{i}\t{lengths[i]}\t{i * 1000}\t60\t61\n' for i in range(n))
            dot_form = rng.random() < .2
            if dot_form:
                dists = [dot_text(n, edges, rng, k)]
            else:
                dists = [dist_text(n, edges, rng, drop=rng.random() < .2)]
                if rng.random() < .15 and len(dists[0].splitlines()) > 3:   # the same edges in two files (parallel edges: the better estimate wins)
                    dists.append(dist_text(n, {key: (e[0] + rng.choice([0, 3, -3]), e[1], e[2]) for key, e in edges.items() if rng.random() < .5}, rng, drop=False))
            args = []
            mode = rng.random()
            if mode < .55:
                args += ['-n', str(rng.choice([0, 0, 1, 2, 3, 5, 10]))]
                args += ['-s', str(rng.choice([0, 50, 100, 200, 500, 1000, 1000]))]
            elif mode < .8:
                a = rng.randint(0, 3); b = a + rng.randint(1, 6); st = rng.choice([1, 1, 2, 3])
                args += ['-n', f'{a}-{b}:{st}' if rng.random() < .7 else f'{a}-{b}', '-s', str(rng.choice([0, 100, 500, 1000]))]
            else:
                lo = rng.choice([10, 50, 100, 300]); hi = lo * rng.choice([3, 10, 30])
                args += ['-n', str(rng.choice([0, 1, 2, 5])), '-s', f'{lo}-{hi}']
                if rng.random() < .4:
                    args = ['-n', f'{rng.randint(0, 2)}-{rng.randint(3, 6)}', '-s', f'{lo}-{hi}']
            if rng.random() < .35: args.append('--line')
            if rng.random() < .35: args.append('--complex')
            if rng.random() < .15: args.append('--SS')
            if rng.random() < .3: args += ['--min-gap', str(rng.choice([0, 10, 50, 100, -(k - 2)]))]
            if rng.random() < .2: args += ['--max-gap', str(rng.choice([0, 50, 200, 1000]))]
            if rng.random() < .3: args += ['-G', str(rng.choice([500, 5000, 50000, 200000]))]
            graph = rng.random() < .5
            open(f'{w}/x.fai', 'w').write(fai)
            names = []
            for i, d in enumerate(dists):
                nm = f'd{i}.dot' if dot_form else f'd{i}.dist'
                open(f'{w}/{nm}', 'w').write(d); names.append(nm)
            for f in ('out.path', 'g.dot'):
                if os.path.exists(f'{w}/{f}'): os.remove(f'{w}/{f}')
            cmd = [SC, f'-k{k}'] + args + ['-o', 'out.path'] + (['-g', 'g.dot'] if graph else []) + ['x.fai'] + names
            r = subprocess.run(cmd, capture_output=True, text=True, cwd=w)
            if r.returncode != 0 or not os.path.exists(f'{w}/out.path'): aborted += 1; continue
            fo.write(json.dumps({'kind': 'sc', 'case': rows, 'k': k, 'args': args, 'fai': fai, 'dists': dists, 'dot_form': dot_form, 'graph': graph, 'exit': 0,
                                 'out': open(f'{w}/out.path').read(), 'stderr': r.stderr, 'dot': open(f'{w}/g.dot').read() if graph else '', 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, 'tries', tries, file=sys.stderr)


if __name__ == '__main__':
    main()
