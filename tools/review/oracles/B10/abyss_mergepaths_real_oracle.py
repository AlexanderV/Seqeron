#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `MergePaths` (R23a, F2140): apt `abyss` 2.3.7 (`/usr/lib/abyss/MergePaths`).

Rows (JSON lines):
  {"kind": "mp", "case": i, "k": k, "s": seedLength, "G": genomeSize, "greedy": bool, "graph": bool, "len": "<LEN file>", "paths": "<PATH file>", "exit": 0,
   "out": "<-o file>", "stdout": "...", "stderr": "<the statistics line>", "dot": "<-g file or ''>"}

The real call is `cat x-3.fa.fai x-4.fa.fai | MergePaths -k$k -s$s -j$j -o x-4.path2 - x-4.path1`; the `abyss-pe` paired libraries are poor inputs (11 of 14 give an empty x-4.path1), so the oracle feeds the binary
SYNTHETIC LEN / PATH files: a random "genome" walk over oriented contigs (with tandem repeats, `nN` gaps and gaps that stand for a run of contigs), cut into overlapping sub-paths (reverse-complemented,
seeds on the forward strand), variants with the runs replaced by gaps of equal / slightly different size, cycles and unrelated paths. Rows whose run aborts (assert, unknown id, ...) are not frozen (counted).
Usage: python3 -I abyss_mergepaths_real_oracle.py OUT.jsonl [N=600]   (needs apt abyss 2.3.7; run as root with OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1). Seeds are fixed."""
import json, os, random, subprocess, sys, tempfile

MP = '/usr/lib/abyss/MergePaths'


def rc(w):
    return [x if isinstance(x, tuple) else x ^ 1 for x in reversed(w)]


def fmt_node(x, names):
    if isinstance(x, tuple):
        return f'{x[1]}N'
    return names[x // 2] + ('-' if x & 1 else '+')


def genome_walk(rng, n, length, repeats, cyc):
    contigs = list(range(n)); rng.shuffle(contigs)
    w = []
    pool = contigs[:]
    while len(w) < length and pool:
        c = pool.pop()
        w.append(2 * c + rng.randint(0, 1))
        if repeats and rng.random() < .12 and len(w) > 2:
            w.append(w[rng.randrange(len(w) - 1)])        # a repeated contig
        if repeats and rng.random() < .06:
            w.append(w[-1])                                 # a tandem repeat
    if cyc and len(w) > 3:
        w.append(w[0])
    return w


def kmers(lengths, k, x):
    return lengths[x // 2] - k + 1


def with_gaps(rng, w, lengths, k, rate):
    """Replace runs of interior contigs by an N gap of about the same size."""
    out = []; i = 0
    while i < len(w):
        if 0 < i < len(w) - 2 and rng.random() < rate:
            ln = rng.randint(1, min(3, len(w) - 1 - i))
            size = sum(kmers(lengths, k, x) for x in w[i:i + ln])
            size = max(1, size + rng.choice([0, 0, 0, 1, -1, 5, -7]))
            out.append(('N', size)); i += ln
        else:
            out.append(w[i]); i += 1
    return out


def make_case(rng):
    k = rng.choice([15, 21, 25, 31, 41])
    n = rng.randint(5, 26)
    lengths = [rng.randint(k, k + rng.choice([5, 60, 200, 500])) for _ in range(n)]
    nums = rng.random() < .93
    names = [str(i) for i in range(n)] if nums else [('c' if rng.random() < .5 else '') + str(i) for i in range(n)]
    if rng.random() < .3:
        names = [str(10 * i + 3) for i in range(n)]
    walk = genome_walk(rng, n, rng.randint(6, 18), repeats=rng.random() < .45, cyc=rng.random() < .1)
    pieces = []
    for _ in range(rng.randint(2, 9)):
        a = rng.randrange(0, max(1, len(walk) - 2)); b = rng.randrange(a + 2, len(walk) + 1) if a + 2 <= len(walk) else len(walk)
        pieces.append(walk[a:b])
    if rng.random() < .6:
        for _ in range(rng.randint(1, 3)):
            a = rng.randrange(0, max(1, len(walk) - 3)); b = rng.randrange(min(len(walk), a + 3), len(walk) + 1)
            pieces.append(with_gaps(rng, walk[a:b], lengths, k, .5))
    for _ in range(rng.choice([0, 0, 1, 2])):
        pieces.append([2 * rng.randrange(n) + rng.randint(0, 1) for _ in range(rng.randint(2, 4))])
    paths = []; seeds = set()
    for p in pieces:
        p = [x for x in p]
        if len(p) < 2: continue
        # the path is the forward-strand path of its seed
        cand = [i for i, x in enumerate(p) if not isinstance(x, tuple)]
        if not cand: continue
        i = rng.choice(cand)
        if p[i] & 1: p = rc(p)
        sid = None
        for x in p:
            if not isinstance(x, tuple) and not (x & 1):
                sid = x // 2; break
        if sid is None or sid in seeds: continue
        # keep the path non-trivially anchored: it must contain the seed forward
        if not isinstance(p[0], tuple) and not isinstance(p[-1], tuple):
            seeds.add(sid); paths.append((sid, p))
    if not paths: return None
    rng.shuffle(paths)
    return k, lengths, names, paths


def main():
    outp = sys.argv[1]; target = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    ver = subprocess.run([MP, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rng = random.Random(2301)
    rows = 0; aborted = 0; tries = 0
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        while rows < target:
            tries += 1
            c = make_case(rng)
            if c is None: continue
            k, lengths, names, paths = c
            lenfile = ''.join(f'{names[i]}\t{lengths[i]}\t{i * 1000}\t60\t61\n' for i in range(len(lengths)))
            pathfile = ''.join(f'{names[sid]}\t' + ' '.join(fmt_node(x, names) for x in p) + '\n' for sid, p in paths)
            greedy = rows % 2 == 1
            s = rng.choice([0, 0, 0, k + 10, k + 40, k + 120])
            G = rng.choice([0, 0, 500, 3000])
            graph = (not greedy) and rng.random() < .35
            open(f'{w}/len.fai', 'w').write(lenfile); open(f'{w}/p.path', 'w').write(pathfile)
            for f in ('out.path', 'g.dot'):
                if os.path.exists(f'{w}/{f}'): os.remove(f'{w}/{f}')
            args = [MP, f'-k{k}', f'-s{s}', f'-j1', '-o', 'out.path'] + ([f'-G{G}'] if G else []) + (['-g', 'g.dot'] if graph else []) + (['--greedy'] if greedy else []) + ['-', 'p.path']
            r = subprocess.run(args, input=lenfile, capture_output=True, text=True, cwd=w)
            if r.returncode != 0 or not os.path.exists(f'{w}/out.path'): aborted += 1; continue
            fo.write(json.dumps({'kind': 'mp', 'case': rows, 'k': k, 's': s, 'G': G, 'greedy': greedy, 'graph': graph, 'len': lenfile, 'paths': pathfile, 'exit': 0,
                                 'out': open(f'{w}/out.path').read(), 'stdout': r.stdout, 'stderr': r.stderr,
                                 'dot': open(f'{w}/g.dot').read() if graph else '', 'binary': ver}) + '\n')
            rows += 1
    print('rows', rows, 'aborted (not frozen)', aborted, 'tries', tries, file=sys.stderr)


if __name__ == '__main__':
    main()
