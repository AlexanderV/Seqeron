#!/usr/bin/env python3
"""Contig-library data generator + real-binary runner for the SPAdes long-read / contig libraries (R19a-WP13, F1430-F1449; A23 B5).

Generates genomes of unique segments separated by repeats (a paired-end library cannot cross the repeats, a contig that spans a repeat can), simulates one paired-end library with the helpers of
spades_paired_real.py / spades_mp_real.py, a list of contigs (exact substrings of the genome, some reverse-complemented, optionally with substitutions or with an interior stretch cut out) and records, per case: the reads,
the contigs, the library flavour (`--trusted-contigs` | `--untrusted-contigs`), `before_rr.fasta`, the final `contigs.fasta` and `scaffolds.fasta` of the apt `spades.py --only-assembler -t 1` (spades 3.15.5+dfsg) and the log counters
("Trusted contigs will be used", "Using N long reads scaffolding library", unique-edge storages "With length cutoff ... Unique edges quantity").

Usage:  python3 -I spades_longlib_real.py SEED N OUT.jsonl [mode]      mode = exact | subst | holes | nrun | conflict | multi   (default exact)
  exact    1-3 contigs, exact substrings of the genome crossing repeats
  subst    as exact, 1-4 substitutions per contig (the k-mers around a substitution are not in the graph: gaps in the mapping path)
  holes    reads cover the genome with holes (no read over a 20-60 base stretch inside a segment), the contigs span the holes: the contig k-mers are the only support of the hole
  nrun     as exact, 1-2 runs of 1-60 N inside every contig (the mapping splits the contig; gap sequences)
  conflict genome S0 R S1 R S2 R S3 (repeat R in three copies), contigs crossing single copies plus misjoined contigs (competing candidates for the extension chooser); contigSeqs holds the sequences
  multi    as exact but two paired-end libraries and 2-4 contigs
The environment variable SPADES_EXTRA adds spades.py options to the real run (R22b: `SPADES_EXTRA=--sc` records the --sc rows of the trusted-contig libraries; the rows then carry `extra`).
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mp  # noqa: E402

rs, rc = pr.rs, pr.rc


def make_contigs(rng, genome, mode):
    n = rng.randint(2, 4) if mode == 'multi' else rng.randint(1, 3)
    out = []
    for _ in range(n):
        ln = rng.randint(1200, min(4500, len(genome) - 1))
        st = rng.randint(0, len(genome) - ln)
        seq = list(genome[st:st + ln])
        edits = []
        if mode == 'subst':
            for _ in range(rng.randint(1, 4)):
                off = rng.randint(60, ln - 60)
                b = rng.choice([c for c in 'ACGT' if c != seq[off]])
                seq[off] = b
                edits.append([off, b])
        if mode == 'nrun':
            for _ in range(rng.randint(1, 2)):
                off = rng.randint(100, ln - 200)
                run = rng.choice([1, 1, 3, 10, 25, 60])
                for j in range(off, min(ln, off + run)):
                    seq[j] = 'N'
                edits.append([off, 'N' * run])
        s = ''.join(seq)
        strand = 1 if (mode in ('multi', 'exact', 'subst', 'holes', 'nrun') and rng.random() < 0.4) else 0
        out.append(dict(start=st, length=ln, strand=strand, edits=edits, seq=rc(s) if strand else s))
    return out


def make_conflict_case(rng):
    """A genome S0 R S1 R S2 R S3 (one repeat R of 500-900 bases in three copies) and contigs that cross single copies (the truth) plus, sometimes, one or two misjoined contigs that connect the flank of one copy
    with the other side of another copy: the long-read extension chooser meets competing candidates with different weights."""
    rep = rs(rng, rng.choice([500, 700, 900]))
    segs = [rs(rng, rng.randint(1800, 3200)) for _ in range(4)]
    genome = segs[0] + rep + segs[1] + rep + segs[2] + rep + segs[3]
    flank = rng.choice([300, 500, 800])
    contigs = []

    def cross(a, b):
        return segs[a][-flank:] + rep + segs[b][:flank]
    truth = [cross(0, 1), cross(1, 2), cross(2, 3)]
    for i in rng.sample(range(3), rng.choice([1, 2, 3])):
        for _ in range(rng.choice([1, 1, 2])):
            contigs.append(truth[i])
    for _ in range(rng.choice([0, 1, 1, 2])):
        a = rng.randrange(3)
        b = rng.choice([x for x in range(1, 4) if x != a + 1])
        contigs.append(cross(a, b))
    rng.shuffle(contigs)
    out = []
    for c in contigs:
        strand = 1 if rng.random() < 0.4 else 0
        out.append(dict(start=0, length=len(c), strand=strand, edits=[], seq=rc(c) if strand else c))
    return genome, out


def run_real(w, ks, libs, reads, contigs, flavour):
    args = ['spades.py', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    for li, lib in enumerate(libs):
        f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
        with open(f1, 'w') as a, open(f2, 'w') as b:
            for j in lib['idx']:
                a.write(f'>p{j}/1\n{reads[2 * j]}\n')
                b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
        args += [f'--pe{li + 1}-1', f1, f'--pe{li + 1}-2', f2, f'--pe{li + 1}-{lib["orient"]}']
    cf = f'{w}/contigs_in.fa'
    with open(cf, 'w') as f:
        for i, c in enumerate(contigs):
            f.write(f'>c{i}\n{c["seq"]}\n')
    args += [f'--{flavour}-contigs', cf] + os.environ.get('SPADES_EXTRA', '').split()
    p = subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/scaffolds.fasta'):
        return None
    txt = open(f'{out}/spades.log', errors='replace').read()
    log = pr.parse_log(f'{out}/spades.log')
    log['unique'] = [[int(a), float(b), int(c), int(d), int(e)] for a, b, c, d, e in re.findall(
        r'With length cutoff: (\d+), median long edge coverage: ([\d.e+-]+), and maximal unique coverage: [\d.e+-]+\n.*?Unique edges quantity: (\d+), unique edges length (\d+), total edges length (\d+)', txt)]
    log['long_scaffolding'] = [int(x) for x in re.findall(r'Using (\d+) long reads scaffolding librar', txt)]
    log['trusted_used'] = txt.count('Trusted contigs will be used in graph construction')
    log['extenders'] = [int(x) for x in re.findall(r'Total number of extenders is (\d+)', txt)]
    log['resolvable'] = [int(x) for x in re.findall(r'resolvable_repeat_length_bound set to (\d+)', txt)]
    return dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'), log=log)


def gen(seed, n, outp, mode, flavour):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [33], [21, 33], [25]])
        if os.environ.get('KS'):
            ks = [int(x) for x in os.environ['KS'].split(',')]
        rl = 100
        if mode == 'conflict':
            genome, conflict_contigs = make_conflict_case(rng)
        else:
            genome = mp.make_genome(rng, 'tangle' if mode == 'multi' else 'long')
        segs = [[0, len(genome)]]
        if mode == 'holes':
            segs = []
            pos = 0
            while pos < len(genome):
                end = min(len(genome), pos + rng.randint(1500, 3000))
                segs.append([pos, end])
                pos = end + rng.randint(20, 60)
            segs = [s for s in segs if s[1] - s[0] >= 200]
        err = rng.choice([0.0, 0.0, 0.002])
        nl = 2 if mode == 'multi' else 1
        libs, reads, specs = [], [], []
        for li in range(nl):
            ins = rng.choice([250, 300, 400]) if li == 0 else rng.choice([500, 600])
            sd = rng.choice([15, 25])
            pairs = pr.sim_pairs(rng, genome, segs, rl, ins, sd, rng.choice([30, 40]), err, 'fr', 0)
            idx = list(range(len(specs) // 2, len(specs) // 2 + len(pairs)))
            for a, b in pairs:
                specs += [a, b]
                reads += [pr.materialize(genome, rl, a), pr.materialize(genome, rl, b)]
            libs.append(dict(idx=idx, orient='fr', insert=float(ins), sd=float(sd)))
        contigs = conflict_contigs if mode == 'conflict' else make_contigs(rng, genome, mode)
        with tempfile.TemporaryDirectory() as w:
            res = run_real(w, ks, libs, reads, contigs, flavour)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, flavour=flavour, extra=os.environ.get('SPADES_EXTRA', ''), ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                         edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         libs=[dict(l, idx=[l['idx'][0], l['idx'][-1] + 1]) for l in libs],
                         contigIn=[dict(start=c['start'], length=c['length'], strand=c['strand'], edits=c['edits']) for c in contigs],
                         contigSeqs=[c['seq'] for c in contigs] if mode == 'conflict' else None,
                         beforeRr=res['before_rr'], contigs=res['contigs'], scaffolds=res['scaffolds'], log=res['log']))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'exact', sys.argv[5] if len(sys.argv) > 5 else 'trusted')
