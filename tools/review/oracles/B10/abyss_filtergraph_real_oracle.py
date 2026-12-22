#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `abyss-filtergraph` (R23a, F2146): apt `abyss` 2.3.7 (`/usr/lib/abyss/abyss-filtergraph`; source `FilterGraph/FilterGraph.cc`).

Rows (JSON lines):
  {"kind": "fg", "case": i, "k": k, "args": [...], "adj": "<ADJ>", "fasta": "<contigs or ''>", "ignore": "<-i file or ''>", "remove": "<-r file or ''>", "exit": 0, "graph": "<-g file>", "stdout": "..."}

Two families of graphs: (a) sequence-consistent graphs (flanks, bubbles, decoys; edges = the (k-1)-overlaps of the oriented contigs, some edges with explicit shorter overlaps) with the FASTA, so that the
inconsistent-edge filter has work; (b) random complement-closed graphs with random overlaps, many of them shims (short contigs that add no sequence). Options: -c -C -l -L -m -T -t, --no-shim,
--shim-max-degree, --assemble, --SS, -i (a path file of contigs to keep), -r (contigs to remove). Rows whose run aborts are not frozen (counted).
Usage: python3 -I abyss_filtergraph_real_oracle.py OUT.jsonl [N=600]   (needs apt abyss 2.3.7; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1)."""
import json, os, random, subprocess, sys, tempfile

FG = '/usr/lib/abyss/abyss-filtergraph'
COMP = str.maketrans('ACGT', 'TGCA')


def rcs(s):
    return s.translate(COMP)[::-1]


def rnd(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def name(v):
    return f'{v // 2}{"-" if v & 1 else "+"}'


def seq_graph(rng, k):
    o = k - 1
    nflank = rng.randint(2, 5)
    flanks = [rnd(rng, rng.randint(k + 1, k + 60)) for _ in range(nflank)]
    seqs = list(flanks)
    for j in range(nflank - 1):
        A, B = flanks[j], flanks[j + 1]
        for _ in range(rng.choice([1, 2, 2, 3])):
            x = rnd(rng, rng.randint(0, 25)); s = A[-o:] + x + B[:o]
            if len(s) > o + 1 and s not in seqs: seqs.append(s)
        if rng.random() < .3:  # a shim: overlaps both neighbours, adds no sequence (needs an explicit shorter overlap)
            s = A[-(o - 2):] + B[:o - 2]
            if s not in seqs and len(s) >= k: seqs.append(s)
    if rng.random() < .3: seqs.append(flanks[rng.randrange(nflank)][-o:] + rnd(rng, rng.randint(2, 20)))
    rng.shuffle(seqs)
    n = len(seqs)
    ori = []
    for i in range(n): ori += [seqs[i], rcs(seqs[i])]
    out = [[] for _ in range(2 * n)]
    dist = {}
    for u in range(2 * n):
        for v in range(2 * n):
            for m in ([o] if rng.random() < .85 else [o, rng.randint(max(3, o // 2), o - 1)]):
                if len(ori[u]) >= m and len(ori[v]) >= m and ori[u][-m:] == ori[v][:m] and (v not in out[u]):
                    out[u].append(v); dist[(u, v)] = -m; dist[(v ^ 1, u ^ 1)] = -m
    # the complement of every edge is an edge of the graph
    for (u, v) in list(dist):
        if v not in out[u]: out[u].append(v)
    for l in out: rng.shuffle(l)
    return n, seqs, out, dist


def random_graph(rng, k):
    n = rng.randint(6, 30)
    lengths = [rng.choice([rng.randint(k, 2 * k), rng.randint(k, 300), rng.randint(200, 2000)]) for _ in range(n)]
    edges = {}
    order = list(range(n)); rng.shuffle(order)
    i = 0
    while i < n:
        ln = rng.randint(2, 7); ch = [2 * c + rng.randint(0, 1) for c in order[i:i + ln]]; i += ln
        for a, b in zip(ch, ch[1:]):
            m = rng.randint(1, max(1, min(lengths[a // 2], lengths[b // 2]) - 1))
            edges[(a, b)] = -m; edges[(b ^ 1, a ^ 1)] = -m
    allv = [2 * c + s for c in range(n) for s in (0, 1)]
    for _ in range(rng.choice([0, 2, 4, 8])):
        u, v = rng.choice(allv), rng.choice(allv)
        m = rng.randint(1, max(1, min(lengths[u // 2], lengths[v // 2]) - 1))
        edges[(u, v)] = -m; edges[(v ^ 1, u ^ 1)] = -m
    out = [[] for _ in range(2 * n)]
    for (u, v) in sorted(edges): out[u].append(v)
    for l in out: rng.shuffle(l)
    return n, lengths, out, edges


def main():
    outp = sys.argv[1]; target = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    ver = subprocess.run([FG, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2305)
    rows = 0; aborted = 0; tries = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        while rows < target:
            tries += 1
            k = rng.choice([15, 21, 25, 31])
            fam = rng.random() < .45
            if fam:
                n, seqs, out, dist = seq_graph(rng, k); lengths = [len(s) for s in seqs]
                edges = dist
            else:
                n, lengths, out, edges = random_graph(rng, k); seqs = None
            adj = ''; fasta = ''
            for i in range(n):
                cov = rng.randint(1, 3000) if rng.random() > .12 else rng.randint(1, 8)
                def ent(u, v, flip):
                    d = edges.get((u, v), -(k - 1))
                    return name(v ^ flip) + ('' if d == -(k - 1) else f' [d={d}]')
                l1 = ' '.join(ent(2 * i, v, 0) for v in out[2 * i])
                l2 = ' '.join(ent(2 * i + 1, v, 1) for v in out[2 * i + 1])
                adj += f'{i} {lengths[i]} {cov}\t; {l1}\t; {l2}\n'
                if seqs: fasta += f'>{i} {lengths[i]} {cov}\n{seqs[i]}\n'
            args = []
            if rng.random() < .3: args += ['-c', rng.choice(['2', '5', '30', '300'])]
            if rng.random() < .15: args += ['-C', rng.choice(['500', '2000', '5000'])]
            if rng.random() < .3: args += ['-l', str(rng.choice([k + 5, 2 * k, 100, 300]))]
            if rng.random() < .15: args += ['-L', str(rng.choice([100, 500, 1000]))]
            if rng.random() < .3: args += ['-m', str(rng.choice([0, 1, 5, 10, 10, 20]))]
            if rng.random() < .25: args += ['-T', str(rng.choice([2 * k, 100, 500]))]
            if rng.random() < .3: args += ['-t', str(rng.choice([2 * k, 100, 500]))]
            if rng.random() < .25: args.append('--no-shim')
            if rng.random() < .4: args += ['--shim-max-degree', str(rng.choice([0, 1, 2, 3, 5]))]
            assemble = rng.random() < .6
            if assemble: args.append('--assemble')
            if assemble and rng.random() < .2: args.append('--SS')
            ignore = ''; remove = ''
            if rng.random() < .25:
                ignore = ''.join(f'{100 + j}\t' + ' '.join(f'{rng.randrange(n)}{rng.choice("+-")}' for _ in range(rng.randint(1, 3))) + '\n' for j in range(rng.randint(1, 3)))
            if rng.random() < .2:
                remove = '\n'.join(str(c) for c in rng.sample(range(n), rng.randint(1, min(3, n)))) + '\n'
            # the ignore file names its seed contigs; they must exist in the graph (ids 100.. are path names, only the path nodes are looked up)
            open(f'{w}/g.adj', 'w').write(adj)
            files = []
            if fasta: open(f'{w}/c.fa', 'w').write(fasta); files = ['c.fa']
            extra = []
            if ignore: open(f'{w}/ign.path', 'w').write(ignore); extra += ['-i', 'ign.path']
            if remove: open(f'{w}/rem.txt', 'w').write(remove); extra += ['-r', 'rem.txt']
            if os.path.exists(f'{w}/og.adj'): os.remove(f'{w}/og.adj')
            cmd = [FG, f'-k{k}'] + args + extra + ['-g', 'og.adj', 'g.adj'] + files
            r = subprocess.run(cmd, capture_output=True, text=True, cwd=w)
            if r.returncode != 0 or not os.path.exists(f'{w}/og.adj'): aborted += 1; continue
            fo.write(json.dumps({'kind': 'fg', 'case': rows, 'k': k, 'args': args, 'adj': adj, 'fasta': fasta, 'ignore': ignore, 'remove': remove, 'exit': 0,
                                 'graph': open(f'{w}/og.adj').read(), 'stdout': r.stdout, 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, 'tries', tries, file=sys.stderr)


if __name__ == '__main__':
    main()
