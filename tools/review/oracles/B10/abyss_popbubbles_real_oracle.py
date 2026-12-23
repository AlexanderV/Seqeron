#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `PopBubbles` (R23a, F2144): apt `abyss` 2.3.7 (`/usr/lib/abyss/PopBubbles`).

Rows (JSON lines):
  {"kind": "pb", "case": i, "k": k, "a": maxBranches, "b": bubbleLength, "p": identity (string), "c": coverage (string), "scaffold": bool, "ss": bool, "graph": bool, "bubble_graph": bool,
   "fasta": "<contigs>", "adj": "<ADJ>", "exit": 0, "stdout": "...", "graph_adj": "<-g file or ''>", "summary": "<the `Bubbles: ...` line of -v>"}

Sequence-consistent synthetic graphs: a chain of flank contigs, between consecutive flanks a bubble of 2-5 single-contig branches (substitutions, indels, unrelated sequence, one long branch), two-contig
branches (complex bubbles), decoy dead ends, edges = the exact (k-1)-overlaps of the oriented contigs (both strands) in shuffled order, random coverage (some contigs with very low mean coverage), a few edges
with explicit distances. Rows whose run aborts are not frozen (counted). Usage: python3 -I abyss_popbubbles_real_oracle.py OUT.jsonl [N=600]
`many OUT.jsonl [N=80]` freezes the bubbles with more than 16 branches.
(needs apt abyss 2.3.7; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1)."""
import json, os, random, subprocess, sys, tempfile

PB = '/usr/lib/abyss/PopBubbles'
COMP = str.maketrans('ACGT', 'TGCA')


def rcs(s):
    return s.translate(COMP)[::-1]


def rnd(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, x):
    kind = rng.random()
    x = list(x)
    if kind < .35 and x:
        for _ in range(rng.randint(1, 3)):
            i = rng.randrange(len(x)); x[i] = rng.choice([c for c in 'ACGT' if c != x[i]])
        return ''.join(x)
    if kind < .6 and x:
        i = rng.randrange(len(x)); ln = rng.randint(1, 4)
        return ''.join(x[:i] + x[i + ln:])
    if kind < .8:
        i = rng.randrange(len(x) + 1)
        return ''.join(x[:i]) + rnd(rng, rng.randint(1, 4)) + ''.join(x[i:])
    return rnd(rng, rng.randint(max(0, len(x) - 3), len(x) + 3))


def name(v):
    return f'{v // 2}{"-" if v & 1 else "+"}'


def make_case(rng):
    k = rng.choice([15, 21, 25, 31]); o = k - 1
    nflank = rng.randint(2, 5)
    flanks = [rnd(rng, rng.randint(k + 1, k + 60)) for _ in range(nflank)]
    seqs = list(flanks)
    for j in range(nflank - 1):
        A, B = flanks[j], flanks[j + 1]
        nalt = rng.choice([2, 2, 2, 3, 3, 4, 5])
        base = rnd(rng, rng.randint(2, 40))
        xs = [base]
        for _ in range(nalt - 1):
            xs.append(mutate(rng, base) if rng.random() < .8 else rnd(rng, rng.randint(1, 30)))
        if rng.random() < .1:
            xs.append(rnd(rng, rng.randint(150, 400)))      # one long branch (too long for a small -b)
        for x in xs:
            s = A[-o:] + x + B[:o]
            if len(s) > o + 1 and s not in seqs: seqs.append(s)
        if rng.random() < .25:                             # a two-contig branch: the bubble is not simple
            x = rnd(rng, rng.randint(2 * o + 2, 2 * o + 20)); s = A[-o:] + x + B[:o]
            c = rng.randint(o + 1, len(s) - o - 1)
            for p in (s[:c + o], s[c:]):
                if p not in seqs: seqs.append(p)
    if rng.random() < .3:
        seqs.append(flanks[rng.randrange(nflank)][-o:] + rnd(rng, rng.randint(2, 20)))
    order = list(range(len(seqs))); rng.shuffle(order)
    seqs = [seqs[i] for i in order]
    n = len(seqs)
    oriented = []
    for i in range(n):
        oriented.append(seqs[i]); oriented.append(rcs(seqs[i]))
    out = [[] for _ in range(2 * n)]
    for u in range(2 * n):
        for v in range(2 * n):
            if len(oriented[u]) >= o and len(oriented[v]) >= o and oriented[u][-o:] == oriented[v][:o]:
                out[u].append(v)
    for lst in out: rng.shuffle(lst)
    return k, seqs, out


def make_many(rng):
    """one simple bubble with 17-120 single-contig branches and many equal coverages (std::sort leaves its insertion-sort range: F2280)."""
    k = rng.choice([15, 21, 25]); o = k - 1
    A, B = rnd(rng, k + 20), rnd(rng, k + 20)
    nalt = rng.choice([17, 18, 20, 24, 33, 40, 64, 70, 120])
    seqs = [A, B]
    while len(seqs) < nalt + 2:
        s = A[-o:] + rnd(rng, rng.randint(12, 14)) + B[:o]
        if s not in seqs: seqs.append(s)
    levels = [rng.randint(100, 4000) for _ in range(rng.choice([1, 2, 3, 5, 12]))]
    covs = [rng.choice(levels) for _ in seqs]
    if rng.random() < .3: covs = sorted(covs)          # ordered inputs drive the introsort pivots
    order = list(range(len(seqs))); rng.shuffle(order)
    seqs = [seqs[i] for i in order]; covs = [covs[i] for i in order]
    n = len(seqs)
    oriented = []
    for i in range(n):
        oriented.append(seqs[i]); oriented.append(rcs(seqs[i]))
    out = [[] for _ in range(2 * n)]
    for u in range(2 * n):
        for v in range(2 * n):
            if oriented[u][-o:] == oriented[v][:o]: out[u].append(v)
    for lst in out: rng.shuffle(lst)
    adj = ''.join(f'{i} {len(seqs[i])} {covs[i]}\t; {" ".join(name(v) for v in out[2 * i])}\t; {" ".join(name(v ^ 1) for v in out[2 * i + 1])}\n' for i in range(n))
    fasta = ''.join(f'>{i} {len(seqs[i])} {covs[i]}\n{seqs[i]}\n' for i in range(n))
    return k, fasta, adj


def many(outp, target):
    ver = subprocess.run([PB, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2280)
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        rows = 0
        while rows < target:
            k, fasta, adj = make_many(rng)
            p = rng.choice(['0', '0', '0.5'])
            graph = rng.random() < .3; bg = not graph and rng.random() < .7
            open(f'{w}/c.fa', 'w').write(fasta); open(f'{w}/g.adj', 'w').write(adj)
            args = [PB, f'-k{k}', '-a200', f'-p{p}', '-v'] + (['-g', 'og.adj'] if graph else []) + (['--bubble-graph'] if bg else []) + ['c.fa', 'g.adj']
            r = subprocess.run(args, capture_output=True, text=True, cwd=w)
            if r.returncode != 0: continue
            summary = [l for l in r.stderr.splitlines() if l.startswith('Bubbles:')]
            fo.write(json.dumps({'kind': 'pb', 'case': rows, 'k': k, 'a': 200, 'b': 10000, 'p': p, 'c': '0', 'scaffold': False, 'ss': False, 'graph': graph, 'bubble_graph': bg,
                                 'fasta': fasta, 'adj': adj, 'exit': 0, 'stdout': r.stdout, 'graph_adj': open(f'{w}/og.adj').read() if graph else '',
                                 'summary': summary[0] if summary else '', 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, file=sys.stderr)


def main():
    if sys.argv[1] == 'many':
        return many(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 80)
    outp = sys.argv[1]; target = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    ver = subprocess.run([PB, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2303)
    rows = 0; aborted = 0; tries = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        while rows < target:
            tries += 1
            k, seqs, out = make_case(rng)
            n = len(seqs)
            dist = {}
            if rng.random() < .2:
                edges = [(u, v) for u in range(2 * n) for v in out[u]]
                for (u, v) in rng.sample(edges, min(len(edges), rng.randint(1, 3))):
                    dd = -rng.randint(1, k - 1)
                    dist[(u, v)] = dd; dist[(v ^ 1, u ^ 1)] = dd

            def ent(u, v, flip):
                return name(v ^ flip) + (f' [d={dist[(u, v)]}]' if (u, v) in dist else '')
            adj = ''; fasta = ''
            for i in range(n):
                cov = rng.randint(1, 4000) if rng.random() > .1 else rng.randint(1, 6)
                l1 = ' '.join(ent(2 * i, v, 0) for v in out[2 * i])
                l2 = ' '.join(ent(2 * i + 1, v, 1) for v in out[2 * i + 1])
                adj += f'{i} {len(seqs[i])} {cov}\t; {l1}\t; {l2}\n'
                fasta += f'>{i} {len(seqs[i])} {cov}\n{seqs[i]}\n'
            a = rng.choice([2, 2, 2, 3, 4, 8]); b = rng.choice([10000, 10000, 10000, 100, 150, 60])
            p = rng.choice(['0.9', '0.9', '0.9', '0.8', '0.95', '0.5', '0', '1'])
            c = rng.choice(['0', '0', '0', '2', '5', '30'])
            scaffold = rng.random() < .35; ss = rng.random() < .15
            graph = rng.random() < .5; bg = (not graph) and rng.random() < .15
            open(f'{w}/c.fa', 'w').write(fasta); open(f'{w}/g.adj', 'w').write(adj)
            if os.path.exists(f'{w}/og.adj'): os.remove(f'{w}/og.adj')
            args = [PB, f'-k{k}', f'-a{a}', f'-b{b}', f'-p{p}', f'-c{c}', '-v'] + (['--scaffold'] if scaffold else []) + (['--SS'] if ss else []) + (['-g', 'og.adj'] if graph else []) + (['--bubble-graph'] if bg else []) + ['c.fa', 'g.adj']
            r = subprocess.run(args, capture_output=True, text=True, cwd=w)
            if r.returncode != 0: aborted += 1; continue
            summary = [l for l in r.stderr.splitlines() if l.startswith('Bubbles:')]
            fo.write(json.dumps({'kind': 'pb', 'case': rows, 'k': k, 'a': a, 'b': b, 'p': p, 'c': c, 'scaffold': scaffold, 'ss': ss, 'graph': graph, 'bubble_graph': bg,
                                 'fasta': fasta, 'adj': adj, 'exit': 0, 'stdout': r.stdout, 'graph_adj': open(f'{w}/og.adj').read() if graph else '',
                                 'summary': summary[0] if summary else '', 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, 'tries', tries, file=sys.stderr)


if __name__ == '__main__':
    main()
