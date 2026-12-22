#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `PathOverlap` (R20c, F1940): apt `abyss` 2.3.7 (`/usr/lib/abyss/PathOverlap`).

Rows (JSON lines):
  {"kind": "po", "case": i, "mode": "overlap"|"assemble"|"trim", "ss": bool, "adj": "<ADJ file text>", "paths": "<path file text>", "exit": 0, "stdout": "<paths written; --overlap writes none>", "repeats": ["<contig name>", ...], "graph": "<the -g ADJ file>"}

The ADJ graphs are random complement-closed contig graphs written in `AdjList --adj` format (vertex line `name length coverage`, out edges of the forward and of the reverse vertex; palindromic
edges u -> ~u occur); the path files are random valid walks, families of overlapping sub-walks (also reverse-complemented), walks with `nN` gap nodes, and single-contig removals.
Rows whose run aborts (assertion, non-zero exit) are not frozen (their count is printed).
Usage: python3 -I abyss_pathoverlap_real_oracle.py OUT.jsonl [N_PER_MODE=240]   (needs apt abyss 2.3.7). Seeds are fixed, the output is reproducible."""
import json, os, random, subprocess, sys, tempfile

PO = '/usr/lib/abyss/PathOverlap'


def make_graph(rng, n):
    """Random complement-closed edge set over 2n vertices (vertex = 2*contig + sense)."""
    edges = set()
    for _ in range(rng.randint(n, int(n * 2.2))):
        u = rng.randrange(2 * n); v = rng.randrange(2 * n)
        if u // 2 == v // 2 and rng.random() < .6: continue
        edges.add((u, v)); edges.add((v ^ 1, u ^ 1))
    out = [[] for _ in range(2 * n)]
    for (u, v) in sorted(edges): out[u].append(v)
    for l in out: rng.shuffle(l)
    return out


def name(v): return f'{v // 2}{"-" if v & 1 else "+"}'


def adj_text(out, n, rng):
    lines = []
    for i in range(n):
        l1 = ' '.join(name(v) for v in out[2 * i])
        l2 = ' '.join(name(v ^ 1) for v in out[2 * i + 1])
        lines.append(f'{i} {rng.randint(40, 900)} {rng.randint(100, 5000)}\t; {l1}\t; {l2}')
    return '\n'.join(lines) + '\n'


def walk(rng, out, n, length, gaps):
    for _ in range(50):
        u = rng.randrange(2 * n); w = [u]
        while len(w) < length:
            if gaps and rng.random() < .12:
                w.append(('N', rng.randint(1, 60)))
                w.append(rng.randrange(2 * n))
                continue
            last = w[-1] if not isinstance(w[-1], tuple) else None
            if last is None or not out[last]: break
            w.append(rng.choice(out[last]))
        if len(w) >= 2 and not isinstance(w[0], tuple) and not isinstance(w[-1], tuple): return w
    return None


def rcw(w): return [x if isinstance(x, tuple) else x ^ 1 for x in reversed(w)]


def fmt(w): return ' '.join(f'{x[1]}N' if isinstance(x, tuple) else name(x) for x in w)


def make_paths(rng, out, n, gaps):
    walks = []
    for _ in range(rng.randint(1, 4)):
        w = walk(rng, out, n, rng.randint(5, 11), gaps)
        if w is None: continue
        pieces = rng.randint(2, 4)
        for _ in range(pieces):
            a = rng.randrange(0, max(1, len(w) - 2)); b = rng.randrange(a + 2, len(w) + 1) if a + 2 <= len(w) else len(w)
            p = w[a:b]
            if len(p) < 2 or isinstance(p[0], tuple) or isinstance(p[-1], tuple): continue
            walks.append(rcw(p) if rng.random() < .35 else p)
    for _ in range(rng.randint(0, 3)):
        w = walk(rng, out, n, rng.randint(2, 6), gaps)
        if w: walks.append(w)
    rng.shuffle(walks)
    base = n + rng.randint(0, 5)
    ids = [str(base + i) for i in range(len(walks))]
    if rng.random() < .3: rng.shuffle(ids)
    return '\n'.join(f'{i}\t{fmt(w)}' for i, w in zip(ids, walks)) + '\n' if walks else None


def make_chain_graph(rng, n):
    """Linear chains of contigs (random strands, complement-closed), a few extra edges; returns (out, chains)."""
    order = list(range(n)); rng.shuffle(order)
    chains = []; i = 0
    while i < n:
        ln = rng.randint(3, 10); chains.append([2 * c + rng.randint(0, 1) for c in order[i:i + ln]]); i += ln
    edges = set()
    for ch in chains:
        for a, b in zip(ch, ch[1:]):
            edges.add((a, b)); edges.add((b ^ 1, a ^ 1))
    for _ in range(rng.choice([0, 0, 1, 2])):
        u = rng.randrange(2 * n); v = rng.randrange(2 * n); edges.add((u, v)); edges.add((v ^ 1, u ^ 1))
    out = [[] for _ in range(2 * n)]
    for (u, v) in sorted(edges): out[u].append(v)
    for l in out: rng.shuffle(l)
    return out, chains


def chain_paths(rng, chains, n, gaps):
    """Overlapping pieces that cover each chain (consecutive pieces share >= 1 contig), pieces randomly reverse-complemented."""
    pieces = []
    for ch in chains:
        if len(ch) < 3 or rng.random() < .15: continue
        a = 0
        while a < len(ch) - 1:
            b = min(len(ch), a + rng.randint(2, 5))
            p = ch[a:b]
            if len(p) >= 2: pieces.append(rcw(p) if rng.random() < .4 else p)
            if b >= len(ch): break
            a = b - rng.randint(1, 2) if b - a > 2 else b - 1
    if gaps:
        for _ in range(rng.randint(1, 2)):
            u, v = rng.randrange(2 * n), rng.randrange(2 * n)
            pieces.append([u, ('N', rng.randint(1, 60)), v])
    rng.shuffle(pieces)
    base = n + rng.randint(0, 5)
    ids = [str(base + i) for i in range(len(pieces))]
    if not pieces: return None
    return '\n'.join(f'{i}\t{fmt(w)}' for i, w in zip(ids, pieces)) + '\n'


def main():
    outp = sys.argv[1]; per = int(sys.argv[2]) if len(sys.argv) > 2 else 240
    ver = subprocess.run([PO, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2040)
    rows = 0; aborted = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        for mode, ss in [('overlap', False), ('assemble', False), ('assemble', True), ('trim', False)]:
            made = 0; case = 0
            while made < per * (1 if mode != 'assemble' else 1):
                case += 1
                n = rng.randint(6, 26)
                if mode != 'overlap' and rng.random() < .8:
                    out, chains = make_chain_graph(rng, n)
                    paths = chain_paths(rng, chains, n, gaps=rng.random() < .2)
                else:
                    out = make_graph(rng, n)
                    paths = make_paths(rng, out, n, gaps=rng.random() < .35)
                if paths is None: continue
                adj = adj_text(out, n, rng)
                open(f'{w}/g.adj', 'w').write(adj); open(f'{w}/p.path', 'w').write(paths)
                args = [PO, '-k25', f'--{mode}'] + (['--SS'] if ss else []) + ['-r', f'{w}/rep.txt', '-g', f'{w}/out.adj', f'{w}/g.adj', f'{w}/p.path']
                for f in ('rep.txt', 'out.adj'):
                    if os.path.exists(f'{w}/{f}'): os.remove(f'{w}/{f}')
                r = subprocess.run(args, capture_output=True, text=True)
                if r.returncode != 0: aborted += 1; continue
                rep = open(f'{w}/rep.txt').read().split() if os.path.exists(f'{w}/rep.txt') else []
                fo.write(json.dumps({'kind': 'po', 'case': rows, 'mode': mode, 'ss': ss, 'adj': adj, 'paths': paths, 'exit': 0, 'stdout': r.stdout, 'repeats': rep, 'graph': open(f'{w}/out.adj').read(), 'binary': ver}) + '\n')
                made += 1; rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, file=sys.stderr)


if __name__ == '__main__':
    main()
