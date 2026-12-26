#!/usr/bin/env python3
"""R15-8a (B09 WP108b, F405) oracle, group `kalloc_multicore`: the `QM` lines of `--print-qname` (counters of the thread-local kalloc allocator of minimap2 2.26)
on inputs that need several 8 MiB cores of the allocator and, with `--cap-kalloc`, its reset.

The main oracle (generate_minimap2_debug_oracle.py) has few multi-core mini-batches (reads of tens of kilobases need them); this generator makes 160 command lines with
reference sequences of 8 - 70 kb, reads of 1.5 - 60 kb, 1 - 7 reads per mini-batch, the presets map-ont / map-pb / asm5 / asm10 / asm20 / ava-ont / map-hifi / splice / map10k,
-c / -a / --cs, -r, -z, -T, -N 0, -K, --cap-kalloc, -I, --secondary=no (seed 77), each run twice (a row whose two runs differ is dropped), and keeps the KEEP smallest inputs whose
stderr has a QM line with nCore >= 4 or a `reset thread-local memory` warning. The 160 lines were all compared with the port once in the sandbox (159 equal, see B09.md F405);
the kept rows are the committed test.
Every oracle line is {"set": "kalloc_multicore", "args": [...], "files": {name: text}, "stdout": ..., "stderr": <normalised as in generate_minimap2_debug_oracle.py>, "exit": rc}.
Usage: python3 scripts/alignment/generate_minimap2_kalloc_stress_oracle.py [keep=8] > minimap2_kalloc_stress_oracle.jsonl      (needs minimap2 2.26 on PATH)
"""
import io, json, random, re, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import generate_minimap2_debug_oracle as base
from minimap2_oracle_lib import fasta, fastq, revcomp
g = base.g
rnd = random.Random(77)
g.rnd = rnd
base.rnd = rnd

def big_ref():
    n_seq = rnd.choice([1, 1, 2, 3])
    seqs = []
    for i in range(n_seq):
        n = rnd.choice([8000, 15000, 25000, 40000, 70000])
        s = g.rseq(n, hp=rnd.random() < 0.3)
        if rnd.random() < 0.4:
            unit = s[:rnd.randint(30, 300)]
            pos = rnd.randrange(n // 2)
            s = s[:pos] + unit * rnd.randint(3, 20) + s[pos:]
        if seqs and rnd.random() < 0.4:
            s = seqs[-1][rnd.randint(0, 500):] + s
        seqs.append(s)
    names = ['ctg%d' % i for i in range(n_seq)]
    return fasta(names, seqs, None), names, seqs

def long_read(seqs, size=None):
    s = rnd.choice(seqs)
    size = size or rnd.choice([1500, 4000, 9000, 14000, 22000, 35000, 60000])
    size = min(size, len(s))
    a = rnd.randrange(len(s) - size + 1)
    q = s[a:a + size]
    kind = rnd.choice(['mut', 'mut', 'indel', 'chimera', 'inverted', 'rev', 'bigdel', 'repeatrich'])
    if kind == 'mut':
        q = g.mutate(q, rnd.choice([0.01, 0.05, 0.12]), True)
    elif kind == 'indel':
        q = g.mutate(q, 0.15, True)
    elif kind == 'chimera':
        b = rnd.randrange(len(s) - size + 1)
        q = q[:size // 2] + s[b:b + size // 2]
        q = g.mutate(q, 0.05, True)
    elif kind == 'inverted':
        q = q[:size // 3] + revcomp(q[size // 3:2 * size // 3]) + q[2 * size // 3:]
    elif kind == 'rev':
        q = revcomp(g.mutate(q, 0.05, True))
    elif kind == 'bigdel':
        a2 = rnd.randrange(size // 4, size // 2)
        q = q[:a2] + q[a2 + rnd.randint(500, 4000):]
        q = g.mutate(q, 0.04, True)
    else:
        q = g.mutate(q, 0.08, True)
    return q

def row(out, args, files):
    return base.emit_row(out, 'kalloc_multicore', args, files)

def case(out):
    text, names, seqs = big_ref()
    files = {'r.fa': text}
    nreads = rnd.choice([1, 1, 2, 3, 4, 6])
    reads = [('read%d' % i, long_read(seqs)) for i in range(nreads)]
    if rnd.random() < 0.3:
        reads.insert(rnd.randrange(len(reads) + 1), ('short', g.rseq(rnd.randint(50, 500))))
    files['q.fa'] = fasta([n for n, _ in reads], [q for _, q in reads])
    preset = rnd.choice(['map-ont', 'map-ont', 'map-pb', 'asm5', 'asm10', 'asm20', 'ava-ont', 'map-hifi', 'splice', 'map10k'])
    args = ['-t', '1', '--print-qname', '-x', preset]
    args.append(rnd.choice(['-c', '-c', '-c', '-a', '--cs', '-c']) if rnd.random() < 0.85 else '-c')
    if rnd.random() < 0.15: args += ['-r', rnd.choice(['2000', '5000,50000', '500,100000'])]
    if rnd.random() < 0.1: args += ['-z', rnd.choice(['200,50', '1000,100'])]
    if rnd.random() < 0.1: args += ['-T', '10']
    if rnd.random() < 0.1: args += ['-N', '0']
    if rnd.random() < 0.1: args += ['-K', rnd.choice(['5k', '20k', '60k'])]
    if rnd.random() < 0.15: args += ['--cap-kalloc', rnd.choice(['8m', '9m', '20m', '64m'])]
    if rnd.random() < 0.1: args += ['-I', rnd.choice(['20k', '50k'])]
    if rnd.random() < 0.1: args += ['--secondary=no']
    return row(out, args + ['r.fa', 'q.fa'], files)


def main():
    keep = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    rows = []
    tries = 0
    while len(rows) < 160 and tries < 640:
        tries += 1
        buf = io.StringIO()
        if case(buf):
            rows.append(json.loads(buf.getvalue()))
    good = []
    for r in rows:
        cores = [int(x) for x in re.findall(r'nCore=(\d+)', r['stderr'])]
        if (cores and max(cores) >= 4) or 'reset thread-local memory' in r['stderr']:
            good.append((sum(len(v) for v in r['files'].values()), len(good), r))
    good.sort(key=lambda t: t[:2])
    for _, _, r in good[:keep]:
        sys.stdout.write(json.dumps(r) + '\n')
    print('rows %d tries %d dropped %d candidates %d kept %d' % (len(rows), tries, base.DROPPED['n'], len(good), min(keep, len(good))), file=sys.stderr)


if __name__ == '__main__':
    main()
