#!/usr/bin/env python3
"""Held-out random sweeps of `spades.py` 3.15.5 (apt, -t 1) --meta / --plasmid after the default-pipeline fixes F3700-F3703 (B10 audit round 16).

    python3 -I spades_r36_sweep.py <this directory> <work dir> <out.jsonl> <kind> FIRST COUNT

kind: meta (spades_meta_real.py small/medium communities), meta-nanopore (--meta --nanopore with error-bearing long reads), meta-hammer (full pipeline with BayesHammer),
plasmid (spades_plasmid_real.py cases), plasmid-hammer (the paired-end plasmid cases with BayesHammer, i.e. without --only-assembler). One jsonl row per case the binary completes.
kind frozen (FIRST and COUNT ignored, <out> = .jsonl.gz): the committed corpus spades_r36_meta_real.jsonl.gz (F4051: first repeat resolution without a usable library)."""
import gzip, json, os, random, shutil, sys

sys.path.insert(0, sys.argv[1])
import spades_meta_real as meta
import spades_plasmid_real as plasmid


def quals(r, p):
    return [''.join(chr(33 + r.choice([12, 20, 30, 35, 37, 38, 40, 40, 40])) for _ in s) for s in p]


def longreads(seed, gs):
    r = random.Random(seed + 77)
    out = []
    for g, c in gs:
        for _ in range(max(2, len(g) * min(c, 30) // 4000)):
            n = min(len(g), r.randint(600, 2500)); p = r.randint(0, len(g) - n); s = []
            for ch in g[p:p + n]:
                u = r.random()
                if u < 0.02: s.append(r.choice('ACGT'))
                elif u < 0.04: pass
                elif u < 0.06: s.append(ch); s.append(r.choice('ACGT'))
                else: s.append(ch)
            s = ''.join(s)
            out.append(meta.rc(s) if r.random() < 0.5 else s)
    return out


def meta_row(kind, seed, work):
    make = meta.small if seed % 4 else meta.medium
    _, gs, (p1, p2) = make(seed)
    d = '%s/%s%d' % (work, kind, seed); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    row = dict(kind=kind, seed=seed, r1=p1, r2=p2)
    if kind == 'meta':
        row.update(meta.run(d, p1, p2))
    elif kind == 'meta-nanopore':
        longs = longreads(seed, gs)
        with open(d + '/long.fasta', 'w') as f:
            for i, s in enumerate(longs): f.write('>l%d\n%s\n' % (i, s))
        row.update(meta.run(d, p1, p2, ['--nanopore', d + '/long.fasta']), long=longs)
    else:
        r = random.Random(seed)
        q = [quals(r, p1), quals(r, p2)]
        row.update(meta.run(d, p1, p2, quals=q, only_assembler=False), q1=q[0], q2=q[1])
    shutil.rmtree(d, ignore_errors=True)
    return row


def plasmid_row(kind, seed, work):
    c = plasmid.loop_case(seed) if seed >= 1000 and seed % 5 == 0 else plasmid.case(seed)
    if kind == 'plasmid':
        out = plasmid.run(c, '%s/p%d' % (work, seed))
    else:
        if not c.get('r1') or c.get('mp1') or c.get('trusted') or c.get('reads'):
            return None
        W = '%s/ph%d' % (work, seed); shutil.rmtree(W, ignore_errors=True); os.makedirs(W)
        r = random.Random(seed)
        c['q1'], c['q2'] = quals(r, c['r1']), quals(r, c['r2'])
        meta.fastq(W + '/1.fastq', c['r1'], c['q1']); meta.fastq(W + '/2.fastq', c['r2'], c['q2'])
        a = ['spades.py', '--plasmid', '-t', '1', '-m', '4', '-o', 'out', '--phred-offset', '33', '-1', '1.fastq', '-2', '2.fastq']
        if c['careful']: a += ['--careful']
        if c['cutoff']: a += ['--cov-cutoff', c['cutoff']]
        if c['disable_rr']: a += ['--disable-rr']
        if c['k']: a += ['-k', ','.join(map(str, c['k']))]
        if plasmid.subprocess.run(a, cwd=W, capture_output=True, timeout=900).returncode:
            return None
        c['contigs'] = plasmid.readfa(W + '/out/contigs.fasta'); c['scaffolds'] = plasmid.readfa(W + '/out/scaffolds.fasta')
        c['ks'] = sorted(int(d[1:]) for d in os.listdir(W + '/out') if d.startswith('K') and d[1:].isdigit())
        shutil.rmtree(W, ignore_errors=True)
        out = c
    return None if out is None else dict(out, kind=kind)


def frozen(work, path):
    with gzip.GzipFile(path, 'wb', mtime=0) as f:
        for seed, with_singles in ((2031, False), (2038, False), (2042, False), (2038, True)):
            _, gs, (p1, p2) = meta.small(seed)
            d = '%s/f%d%d' % (work, seed, with_singles); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
            row = dict(name='skipped%d%s' % (seed, '_singles' if with_singles else ''), mode='singles' if with_singles else 'assembler', r1=p1, r2=p2)
            extra = []
            if with_singles:
                r = random.Random(seed)
                singles = []
                for g, c in gs:
                    for _ in range(max(1, len(g) * c // 1500)):
                        p = r.randint(0, len(g) - 90); singles.append(g[p:p + 90])
                meta.fastq(d + '/s.fastq', singles); row['singles'] = singles; extra = ['-s', d + '/s.fastq']
            row.update(meta.run(d, p1, p2, extra))
            f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())


def main():
    if sys.argv[4] == 'frozen':
        os.makedirs(sys.argv[2], exist_ok=True)
        return frozen(sys.argv[2], sys.argv[3])
    work, path, kind, first, count = sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
    os.makedirs(work, exist_ok=True)
    with open(path, 'w') as f:
        for seed in range(first, first + count):
            try:
                row = (meta_row if kind.startswith('meta') else plasmid_row)(kind, seed, work)
            except Exception as e:   # spades.py aborts
                print('seed', seed, 'dropped:', type(e).__name__)
                continue
            if row:
                f.write(json.dumps(row, separators=(',', ':')) + '\n'); f.flush()


if __name__ == '__main__':
    main()
