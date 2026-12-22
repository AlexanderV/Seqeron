#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `PathConsensus` (R23a, F2143): apt `abyss` 2.3.7 (`/usr/lib/abyss/PathConsensus`; the source file is `MergePaths/PathConsensus.cpp`).

Rows (JSON lines):
  {"kind": "pc", "case": i, "k": k, "d": distanceError, "a": branches, "p": identity (string as passed), "graph": bool, "fasta": "<contigs>", "adj": "<ADJ>", "paths": "<PATH file>", "exit": 0,
   "out": "<-o file>", "cons": "<-s file>", "stderr": "<warnings and the six counters>", "graph_adj": "<-g file or ''>"}

The inputs are synthetic but sequence-consistent: a chain of flank contigs, between consecutive flanks a bubble of 1-5 alternative middle contigs (substitutions, indels, dissimilar sequence, a direct flank-flank
edge, middles split in two contigs), edges = the exact (k-1)-overlaps of the oriented contigs (both strands, palindromes) in shuffled order, coverage random; the paths hold gaps `A+ nN B+` (the gap sizes are
the real middle lengths +- a few bases, so some alternatives fall outside the constrained search), reverse-complemented paths, unambiguous paths, and gaps between unrelated contigs.
Rows whose run aborts are not frozen (counted). Usage: python3 -I abyss_pathconsensus_real_oracle.py OUT.jsonl [N=500]   (needs apt abyss 2.3.7; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1)."""
import json, os, random, subprocess, sys, tempfile

PC = '/usr/lib/abyss/PathConsensus'
COMP = str.maketrans('ACGT', 'TGCA')


def rcs(s):
    return s.translate(COMP)[::-1]


def rnd(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, x):
    kind = rng.random()
    x = list(x)
    if kind < .35 and x:  # substitutions
        for _ in range(rng.randint(1, 3)):
            i = rng.randrange(len(x)); x[i] = rng.choice([c for c in 'ACGT' if c != x[i]])
        return ''.join(x)
    if kind < .6 and x:  # deletion
        i = rng.randrange(len(x)); ln = rng.randint(1, 4)
        return ''.join(x[:i] + x[i + ln:])
    if kind < .8:  # insertion
        i = rng.randrange(len(x) + 1)
        return ''.join(x[:i]) + rnd(rng, rng.randint(1, 4)) + ''.join(x[i:])
    return rnd(rng, rng.randint(max(0, len(x) - 3), len(x) + 3))  # unrelated


def split_contigs(rng, s, o):
    """Split the middle sequence s into 1-3 contigs overlapping by o (each of length > o + 1)."""
    pieces = rng.choice([1, 1, 1, 2, 2, 3])
    cuts = []
    pos = 0
    for _ in range(pieces - 1):
        remaining = len(s) - pos
        if remaining < 2 * o + 4: break
        c = pos + rng.randint(1, remaining - o - 2)
        if c + o >= len(s) - 1 or c + o <= pos + o: break
        cuts.append(c); pos = c
    out = []; start = 0
    for c in cuts:
        out.append(s[start:c + o]); start = c
    out.append(s[start:])
    return out


def make_case(rng):
    k = rng.choice([15, 21, 25, 31]); o = k - 1
    nflank = rng.randint(2, 5)
    flanks = [rnd(rng, rng.randint(k + 1, k + 50)) for _ in range(nflank)]
    contigs = list(flanks)          # contig index = list position
    bubbles = []                    # per bubble: list of alternative middle x's, flank indices
    for j in range(nflank - 1):
        nalt = rng.choice([1, 2, 2, 2, 3, 3, 4, 5])
        base = rnd(rng, rng.randint(1, 30))
        xs = [base]
        for _ in range(nalt - 1):
            xs.append(mutate(rng, base) if rng.random() < .8 else rnd(rng, rng.randint(0, 25)))
        if rng.random() < .1:
            xs.append('')           # empty middle: the contig is the two overlaps
        direct = rng.random() < .12
        if direct:
            flanks[j + 1] = flanks[j][-o:] + flanks[j + 1][o:] if len(flanks[j + 1]) > o else flanks[j][-o:] + rnd(rng, 3)
            contigs[j + 1] = flanks[j + 1]
        A, B = flanks[j], flanks[j + 1]
        mids = []
        for x in xs:
            s = A[-o:] + x + B[:o]
            if len(s) <= o + 1: continue
            mids.append((x, split_contigs(rng, s, o)))
        bubbles.append((j, xs, mids, direct))
    # the flanks may have been rewritten for the direct edges: rebuild the mids from the final flanks
    for bi, (j, xs, mids, direct) in enumerate(bubbles):
        A, B = flanks[j], flanks[j + 1]
        mids = []
        for x in xs:
            s = A[-o:] + x + B[:o]
            if len(s) <= o + 1: continue
            mids.append((x, split_contigs(rng, s, o)))
        bubbles[bi] = (j, xs, mids, direct)
    index = {}
    seqs = list(flanks)
    for (j, xs, mids, direct) in bubbles:
        for x, parts in mids:
            for p in parts:
                if p in seqs: continue
                seqs.append(p)
    if rng.random() < .3:  # a decoy contig hanging off a flank
        seqs.append(flanks[rng.randrange(nflank)][-o:] + rnd(rng, rng.randint(2, 20)))
    # shuffle the contig order (the flanks must not always come first)
    order = list(range(len(seqs))); rng.shuffle(order)
    newidx = {old: new for new, old in enumerate(order)}
    seqs = [seqs[old] for old in order]
    flank_idx = [newidx[i] for i in range(nflank)]
    n = len(seqs)
    ov = [seqs[i] for i in range(n)]
    oriented = []
    for i in range(n):
        oriented.append(ov[i]); oriented.append(rcs(ov[i]))
    out = [[] for _ in range(2 * n)]
    for u in range(2 * n):
        for v in range(2 * n):
            if len(oriented[u]) >= o and len(oriented[v]) >= o and oriented[u][-o:] == oriented[v][:o]:
                out[u].append(v)
    for lst in out: rng.shuffle(lst)
    return k, seqs, out, flank_idx, bubbles, newidx


def name(v):
    return f'{v // 2}{"-" if v & 1 else "+"}'


def make_paths(rng, k, seqs, flank_idx, bubbles):
    n = len(seqs)
    o = k - 1
    lines = []
    # gap path along the flank chain
    gaps = []
    for (j, xs, mids, direct) in bubbles:
        lens = [len(x) for x in xs]
        g = int(round(sum(lens) / len(lens))) + rng.choice([0, 0, 0, -3, 3, 6, -8, 12, -15])
        gaps.append(max(1, g))
    chain = []
    for i, f in enumerate(flank_idx):
        chain.append(f'{f}+')
        if i < len(gaps): chain.append(f'{gaps[i]}N')
    paths = []
    paths.append(' '.join(chain))
    if rng.random() < .5:
        rev = []
        for i in range(len(flank_idx) - 1, -1, -1):
            rev.append(f'{flank_idx[i]}-')
            if i > 0: rev.append(f'{gaps[i - 1]}N')
        paths.append(' '.join(rev))
    if len(flank_idx) >= 3 and rng.random() < .5:  # a partial path with a different gap size
        i = rng.randrange(len(flank_idx) - 1)
        paths.append(f'{flank_idx[i]}+ {max(1, gaps[i] + rng.choice([-4, 0, 5]))}N {flank_idx[i + 1]}+')
    if rng.random() < .5:  # a gap between unrelated contigs
        a, b = rng.randrange(n), rng.randrange(n)
        paths.append(f'{a}+ {rng.randint(1, 40)}N {b}{rng.choice("+-")}')
    if rng.random() < .4:  # an unambiguous path
        paths.append(' '.join(f'{rng.randrange(n)}{rng.choice("+-")}' for _ in range(rng.randint(2, 4))))
    rng.shuffle(paths)
    base = n + rng.randint(0, 5)
    ids = [str(base + i) for i in range(len(paths))]
    if rng.random() < .15: ids[-1] = 'p' + ids[-1]
    return ''.join(f'{i}\t{p}\n' for i, p in zip(ids, paths))


def main():
    outp = sys.argv[1]; target = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    ver = subprocess.run([PC, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2302)
    rows = 0; aborted = 0; tries = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        while rows < target:
            tries += 1
            k, seqs, out, flank_idx, bubbles, newidx = make_case(rng)
            n = len(seqs)
            adj = ''
            fasta = ''
            dist = {}
            if rng.random() < .25:   # edges whose distance is not -(k-1): the sequences need not agree (mergeContigs warnings)
                edges = [(u, v) for u in range(2 * n) for v in out[u]]
                for (u, v) in rng.sample(edges, min(len(edges), rng.randint(1, 4))):
                    dd = -rng.randint(3, k - 1)
                    dist[(u, v)] = dd
                    if (v ^ 1) != u or True: dist[(v ^ 1, u ^ 1)] = dd

            def ent(u, v, flip):
                nm = name(v ^ flip)
                return nm + (f' [d={dist[(u, v)]}]' if (u, v) in dist else '')
            for i in range(n):
                cov = rng.randint(2, 900)
                l1 = ' '.join(ent(2 * i, v, 0) for v in out[2 * i])
                l2 = ' '.join(ent(2 * i + 1, v, 1) for v in out[2 * i + 1])
                adj += f'{i} {len(seqs[i])} {cov}\t; {l1}\t; {l2}\n'
                fasta += f'>{i} {len(seqs[i])} {cov}\n{seqs[i]}\n'
            paths = make_paths(rng, k, seqs, flank_idx, bubbles)
            p = rng.choice(['0.9', '0.9', '0.9', '0.8', '0.95', '0.5', '0', '1'])
            a = rng.choice([2, 3, 4, 4, 5, 8]); d = rng.choice([6, 6, 6, 0, 20, 100])
            graph = rng.random() < .4
            open(f'{w}/c.fa', 'w').write(fasta); open(f'{w}/g.adj', 'w').write(adj); open(f'{w}/p.path', 'w').write(paths)
            for f in ('out.path', 'cons.fa', 'og.adj'):
                if os.path.exists(f'{w}/{f}'): os.remove(f'{w}/{f}')
            args = [PC, f'-k{k}', f'-p{p}', f'-a{a}', f'-d{d}', '-s', 'cons.fa', '-o', 'out.path'] + (['-g', 'og.adj'] if graph else []) + ['c.fa', 'g.adj', 'p.path']
            r = subprocess.run(args, capture_output=True, text=True, cwd=w)
            if r.returncode != 0 or not os.path.exists(f'{w}/out.path'): aborted += 1; continue
            fo.write(json.dumps({'kind': 'pc', 'case': rows, 'k': k, 'd': d, 'a': a, 'p': p, 'graph': graph, 'fasta': fasta, 'adj': adj, 'paths': paths, 'exit': 0,
                                 'out': open(f'{w}/out.path').read(), 'cons': open(f'{w}/cons.fa').read(), 'stderr': r.stderr,
                                 'graph_adj': open(f'{w}/og.adj').read() if graph else '', 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, 'tries', tries, file=sys.stderr)


if __name__ == '__main__':
    main()
