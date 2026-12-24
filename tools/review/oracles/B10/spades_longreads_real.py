#!/usr/bin/env python3
"""Long-read data generator + real-binary runner for the SPAdes GAligner libraries (--pacbio, --nanopore, --sanger, several contig / read libraries together; R26a, F2400-F2449).

Per case: one paired-end library (simulated as in spades_longlib_real.py) and one or two long-read libraries, plus optionally a contig library; records `before_rr.fasta`, `contigs.fasta`, `scaffolds.fasta`
of the apt `spades.py --only-assembler -t 1` (spades 3.15.5+dfsg) and the log counters.  A long read is stored as [start, length, strand, edits] over the genome with edits applied in order of position:
["s", pos, base] substitution, ["d", pos] deletion, ["i", pos, base] insertion before pos (positions on the forward genome segment; the strand is applied last).

Usage:  python3 -I spades_longreads_real.py SEED N OUT.jsonl [mode]     mode = clean | subst | indel | holes | mixed
  clean  error-free long reads (coverage 3-8)
  subst  1-3 % substitutions
  indel  1 % substitutions, 2-3 % insertions, 1-2 % deletions
  holes  as indel; the paired reads leave 20-150 base holes that only the long reads cover (the gap closer's consensus fills them)
  mixed  two long-read libraries of different types, plus a --untrusted-contigs or --trusted-contigs library
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mp  # noqa: E402
import spades_longlib_real as ll  # noqa: E402

rs, rc = pr.rs, pr.rc


def apply_read(genome, spec):
    start, length, strand, edits = spec
    seg = genome[start:start + length]
    out, last = [], 0
    for e in edits:
        pos = e[1]
        out.append(seg[last:pos])
        if e[0] == 's':
            out.append(e[2])
            last = pos + 1
        elif e[0] == 'd':
            last = pos + 1
        else:
            out.append(e[2])
            last = pos
    out.append(seg[last:])
    s = ''.join(out)
    return rc(s) if strand else s


def long_reads(rng, genome, coverage, rates, lo=700, hi=4000):
    sub, ins, dele = rates
    reads, total = [], 0
    while total < coverage * len(genome):
        length = rng.randint(lo, min(hi, len(genome)))
        start = max(0, min(len(genome) - length, rng.randint(-length // 3, len(genome) - length // 2)))
        edits = []
        for p in range(length):
            x = rng.random()
            if x < sub:
                edits.append(['s', p, rng.choice([c for c in 'ACGT' if c != genome[start + p]])])
            elif x < sub + dele:
                edits.append(['d', p])
            elif x < sub + dele + ins:
                edits.append(['i', p, rng.choice('ACGT')])
        reads.append([start, length, rng.randint(0, 1), edits])
        total += length
    return reads


def run_real(w, ks, libs, reads, longs, genome, contigs, flavour):
    args = ['spades.py', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    for li, lib in enumerate(libs):
        f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
        with open(f1, 'w') as a, open(f2, 'w') as b:
            for j in lib['idx']:
                a.write(f'>p{j}/1\n{reads[2 * j]}\n')
                b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
        args += [f'--pe{li + 1}-1', f1, f'--pe{li + 1}-2', f2, f'--pe{li + 1}-{lib["orient"]}']
    for n, lib in enumerate(longs):
        path = f'{w}/long{n}.fa'
        with open(path, 'w') as f:
            for i, spec in enumerate(lib['reads']):
                f.write(f'>r{n}_{i}\n{apply_read(genome, spec)}\n')
        args += [f'--{lib["type"].lower()}', path]
    if contigs:
        path = f'{w}/contigs_in.fa'
        with open(path, 'w') as f:
            for i, c in enumerate(contigs):
                f.write(f'>c{i}\n{c["seq"]}\n')
        args += [f'--{flavour}-contigs', path]
    args += os.environ.get('SPADES_EXTRA', '').split()
    p = subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/scaffolds.fasta'):
        return None
    txt = open(f'{out}/spades.log', errors='replace').read()
    log = pr.parse_log(f'{out}/spades.log')
    log['closed'] = [int(x) for x in ll.re.findall(r'Closed (\d+) gaps', txt)]
    log['aligned_batches'] = [[int(x) for x in m] for m in ll.re.findall(r'Read batch of size: (\d+) processed; (\d+) of them longer than 500; among long reads aligned: (\d+); paths of more than one edge received: (\d+)', txt)]
    return dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'), log=log)


def gen(seed, n, outp, mode):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [33], [21, 33], [25]])
        rl = 100
        genome = mp.make_genome(rng, 'long')
        segs = [[0, len(genome)]]
        if mode == 'holes':
            segs, pos = [], 0
            while pos < len(genome):
                end = min(len(genome), pos + rng.randint(1500, 3000))
                segs.append([pos, end])
                pos = end + rng.choice([rng.randint(20, 60), rng.randint(60, 150)])
            segs = [s for s in segs if s[1] - s[0] >= 200]
        err = rng.choice([0.0, 0.0, 0.002])
        ins = rng.choice([250, 300, 400])
        sd = rng.choice([15, 25])
        pairs = pr.sim_pairs(rng, genome, segs, rl, ins, sd, rng.choice([30, 40]), err, 'fr', 0)
        specs, reads = [], []
        for a, b in pairs:
            specs += [a, b]
            reads += [pr.materialize(genome, rl, a), pr.materialize(genome, rl, b)]
        libs = [dict(idx=list(range(len(pairs))), orient='fr', insert=float(ins), sd=float(sd))]

        def rates():
            if mode == 'clean':
                return (0, 0, 0)
            if mode == 'subst':
                return (rng.choice([0.01, 0.02, 0.03]), 0, 0)
            return (0.01, rng.choice([0.02, 0.03]), rng.choice([0.01, 0.02]))

        types = [rng.choice(['PacBio', 'Nanopore', 'Sanger'])]
        contigs, flavour = [], ''
        if mode == 'mixed':
            types = rng.sample(['PacBio', 'Nanopore', 'Sanger'], 2)
            flavour = rng.choice(['untrusted', 'trusted'])
            contigs = ll.make_contigs(rng, genome, 'exact')
        longs = [dict(type=t, reads=long_reads(rng, genome, rng.choice([1.5, 3, 5]) if mode != 'holes' else rng.choice([3, 5, 8]), rates())) for t in types]
        with tempfile.TemporaryDirectory() as w:
            res = run_real(w, ks, libs, reads, longs, genome, contigs, flavour)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, extra=os.environ.get('SPADES_EXTRA', ''), ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                         edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         libs=[dict(l, idx=[l['idx'][0], l['idx'][-1] + 1]) for l in libs], longLibs=longs,
                         flavour=flavour, contigIn=[dict(start=c['start'], length=c['length'], strand=c['strand'], edits=c['edits']) for c in contigs],
                         beforeRr=res['before_rr'], contigs=res['contigs'], scaffolds=res['scaffolds'], log=res['log']))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'clean')
