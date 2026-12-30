#!/usr/bin/env python3
"""Real-output corpus of the assembly stages of `spades.py --truseq` (apt spades 3.15.5, -t 1) for the moleculo mode (F4420-).

The run itself ends with an error in the TruSeq post-processing (misc/assembled_scaffolds.fasta is never written); the outputs of the last k
(K<k>/before_rr.fasta, final_contigs.fasta, scaffolds.fasta) are complete and are what is recorded, with the k list and the failing step.

    python3 -I spades_moleculo_real.py <work dir> <out.jsonl.gz>
    python3 -I spades_moleculo_real.py --sweep <work dir> <out.jsonl.gz> A B
"""
import gzip, json, os, random, re, shutil, subprocess, sys

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(r, s, rate): return ''.join(r.choice([c for c in 'ACGT' if c != x]) if r.random() < rate else x for x in s)

def fragments(seed, scale):
    """A TruSeq well: a few long DNA fragments (some sharing repeats, some overlapping) at high, unequal coverage."""
    r = random.Random(seed * 977 + 11)
    reps = [rand(r, r.randint(80, 700)) for _ in range(3)]
    out = []
    for _ in range(r.randint(2, 6)):
        parts = []
        for _ in range(r.randint(1, 4)):
            parts.append(rand(r, int(r.randint(300, 3500) * scale)))
            if r.random() < 0.6: parts.append(r.choice(reps))
        parts.append(rand(r, int(r.randint(300, 2500) * scale)))
        g = ''.join(parts)
        out.append((g, r.choice([15, 25, 40, 80, 150])))
        if r.random() < 0.3:                       # an overlapping second fragment of the same region, other haplotype
            p = r.randrange(0, max(1, len(g) // 2))
            out.append((mutate(r, g[p:], 0.003), r.choice([8, 15, 30])))
    return out

def reads(seed, frags, L, ins, sd, err, paired=True):
    r = random.Random(seed * 53 + 1)
    p1, p2 = [], []
    for g, cov in frags:
        for _ in range(int(len(g) * cov / (L * (2 if paired else 1)))):
            l = min(len(g), max(L, int(r.gauss(ins, sd)))) if paired else L
            s = r.randint(0, len(g) - l); f = g[s:s + l]
            if r.random() < 0.5: f = rc(f)
            p1.append(mutate(r, f[:L], err))
            if paired: p2.append(mutate(r, rc(f)[:L], err))
    idx = list(range(len(p1))); r.shuffle(idx)
    return [p1[i] for i in idx], [p2[i] for i in idx] if paired else []

def fasta(path):
    out, cur = [], None
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            if cur is not None: out.append(''.join(cur))
            cur = []
        else: cur.append(line.strip())
    if cur is not None: out.append(''.join(cur))
    return out

def write_fastq(path, seqs):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))

def case(work, seed, L=100, ins=None, sd=30, err=0.004, mode='assembler', paired=True, scale=1.0, ks=None):
    frags = fragments(seed, scale)
    r1, r2 = reads(seed, frags, L, ins or max(300, int(2.5 * L)), sd, err, paired)
    row = dict(name='%s%d' % (mode, seed), mode=mode, r1=r1, r2=r2)
    d = '%s/c%s%d' % (work, mode, seed)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    cmd = ['spades.py', '--truseq', '-t', '1', '--disable-gzip-output', '-o', d + '/a']
    write_fastq(d + '/1.fastq', r1)
    if paired: write_fastq(d + '/2.fastq', r2); cmd += ['-1', d + '/1.fastq', '-2', d + '/2.fastq']
    else: cmd += ['-s', d + '/1.fastq']
    if mode == 'careful': cmd.append('--careful')
    if mode == 'disable-rr': cmd.append('--disable-rr')
    if ks: row['k'] = ks; cmd += ['-k', ','.join(map(str, ks))]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    row['exit'] = p.returncode
    row['postprocessing_failed'] = 'postprocessing_script.py' in p.stdout and 'finished abnormally' in p.stdout
    ks_run = sorted(int(x[1:]) for x in os.listdir(d + '/a') if re.fullmatch(r'K\d+', x))
    last = '%s/a/K%d/' % (d, ks_run[-1])
    row.update(ks=ks_run, before_rr=fasta(last + 'before_rr.fasta'), contigs=fasta(last + 'final_contigs.fasta'), scaffolds=fasta(last + 'scaffolds.fasta'))
    if mode == 'careful':                 # the mismatch corrector stage runs before the post-processing
        row['corrected'] = fasta(d + '/a/misc/assembled_contigs.fasta') or fasta(d + '/a/contigs.fasta')
    shutil.rmtree(d)
    return row

CASES = [
    dict(seed=1, scale=0.4), dict(seed=2, scale=0.4), dict(seed=3, scale=0.4), dict(seed=4, scale=0.4), dict(seed=5, scale=0.4),
    dict(seed=6, scale=0.4, L=150), dict(seed=7, scale=0.3, L=250), dict(seed=8, scale=0.4, L=76, ins=220), dict(seed=9, scale=0.4, L=50, ins=180),
    dict(seed=10, scale=0.4, err=0.012), dict(seed=11, scale=0.4, paired=False), dict(seed=12, scale=0.4, mode='disable-rr'),
    dict(seed=13, scale=0.4, mode='careful'), dict(seed=14, scale=0.4, ks=[21, 33, 55]), dict(seed=15, scale=0.4, err=0),
]

def sweep_case(work, seed):
    q = random.Random(seed * 19)
    mode = q.choice(['assembler'] * 7 + ['disable-rr', 'careful'])
    return case(work, seed, L=q.choice([75, 100, 100, 100, 150, 150, 250]), sd=q.choice([10, 30, 50]), err=q.choice([0, 0.002, 0.006, 0.012]),
                mode=mode, paired=q.random() < 0.9, scale=q.choice([0.3, 0.5, 1.0]))

def main(work, out, sweep=None):
    rows = [sweep_case(work, s) for s in range(*sweep)] if sweep else [case(work, **c) for c in CASES]
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        for row in rows: f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    print(len(rows), 'rows', sum(r['exit'] != 0 for r in rows), 'failed runs', sum(r['postprocessing_failed'] for r in rows), 'in post-processing')

if __name__ == '__main__':
    if sys.argv[1] == '--sweep': main(sys.argv[2], sys.argv[3], (int(sys.argv[4]), int(sys.argv[5])))
    else: main(sys.argv[1], sys.argv[2])
