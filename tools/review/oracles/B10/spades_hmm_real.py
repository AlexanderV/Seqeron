#!/usr/bin/env python3
"""Real-output corpus of the SPAdes HMM stage (`spades.py --custom-hmms`, `--corona`, `--bio`; apt spades 3.15.5, -t 1) for the port (F4500-).

The profile HMMs are built here with the installed hmmbuild from random protein families (no third-party model data is stored); a GA line is added
to each. Genomes encode mutated copies of the domains in varying order, with shared nucleotide repeats that break the contigs, so that the domain graph
gets strong (scaffold) and weak (graph path) edges. Recorded: reads, models, gene_clusters.fasta (K<last>/; spades.py copies it to scaffolds.fasta and renames the assembly
to raw_contigs.fasta / raw_scaffolds.fasta in this mode), hmm_statistics.txt, domain_graph.dot, raw contigs and scaffolds.

    SPADES_INSTALLED_HMMS=bio|corona (read by os.environ) sweeps with the installed model files instead.
    python3 -I spades_hmm_real.py <mode> <work dir> <out.jsonl.gz> <first seed> <end seed>      # mode: custom | corona | bio | meta | sc | isolate | plasmid | metaplasmid | rna
"""
import gzip, json, os, random, shutil, subprocess, sys

AA = 'ACDEFGHIKLMNPQRSTVWY'
CODONS = {}
for i, a in enumerate('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'):
    CODONS.setdefault(a, []).append('TCAG'[i // 16] + 'TCAG'[i // 4 % 4] + 'TCAG'[i % 4])

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(r, s, rate): return ''.join(r.choice([c for c in 'ACGT' if c != x]) if r.random() < rate else x for x in s)

def build_models(seed, d, names):
    """One family per name: a random ancestor, 8 members, hmmbuild, GA line."""
    r = random.Random(seed * 17 + 1)
    texts, ancestors = [], {}
    for n in names:
        anc = ''.join(r.choice(AA) for _ in range(r.randint(60, 160)))
        ancestors[n] = anc
        sto = d + '/' + n + '.sto'
        with open(sto, 'w') as f:
            f.write('# STOCKHOLM 1.0\n')
            for i in range(8):
                f.write('m%d %s\n' % (i, ''.join(r.choice(AA) if r.random() < 0.15 else c for c in anc)))
            f.write('//\n')
        subprocess.run(['hmmbuild', '--amino', '--seed', '42', '-n', n, d + '/' + n + '.hmm', sto], check=True, capture_output=True)
        lines = open(d + '/' + n + '.hmm').read().split('\n')
        out = []
        for line in lines:
            if line.startswith(('DATE', 'COM ')): continue
            if line.startswith('STATS LOCAL MSV') and r.random() < 0.85:
                out.append('GA    25.00 20.00;')
            out.append(line)
        texts.append('\n'.join(out))
    return ''.join(texts), ancestors

def installed_models(kind, d):
    """The models a SPAdes installation ships (bio or corona), one file each in d/hmms (old HMMER3/b files cannot be concatenated), their texts in the
    order spades.py reads the directory (os.listdir) and an hmmemit consensus per model (sweeps only; nothing is stored)."""
    base = '/usr/share/spades/' + ('biosynthetic_spades_hmms' if kind == 'bio' else 'coronaspades_hmms')
    os.makedirs(d + '/hmms')
    for f in sorted(os.listdir(base)):
        open(d + '/hmms/' + f[:-3], 'w').write(gzip.open(base + '/' + f, 'rt').read())
    texts, ancestors = [], {}
    for f in os.listdir(d + '/hmms'):
        texts.append(open(d + '/hmms/' + f).read())
        out = subprocess.run(['hmmemit', '-c', d + '/hmms/' + f], check=True, capture_output=True, text=True).stdout
        name = None
        for line in out.split('\n'):
            if line.startswith('>'): name = line[1:].split()[0].rsplit('-consensus', 1)[0]; ancestors[name] = ''
            elif name: ancestors[name] += ''.join(c if c in AA else 'A' for c in line.strip().upper())
    return texts, ancestors

def gene(r, protein):
    p = ''.join(r.choice(AA) if r.random() < 0.08 else c for c in protein)
    if r.random() < 0.15:                                                # a partial domain
        a = r.randrange(0, len(p) // 2); p = p[a:a + r.randint(len(p) // 8, len(p))]
    return ''.join(r.choice(CODONS[c]) for c in p)

def sample(seed, names, ancestors):
    r = random.Random(seed * 1009 + 11)
    repeats = [rand(r, r.randint(90, 400)) for _ in range(2)]
    genomes = []
    for _ in range(r.randint(1, 3)):
        g = rand(r, r.randint(100, 600))
        for _ in range(r.randint(2, 6)):
            x = gene(r, ancestors[r.choice(names)])
            if r.random() < 0.5 and genomes == [] or r.random() < 0.2:
                k = r.randrange(0, len(x)); x = x[:k] + r.choice(repeats) + x[k:] if r.random() < 0.3 else x
            g += x
            t = r.random()
            if t < 0.4: g += r.choice(repeats)
            else: g += rand(r, r.randint(20, 900))
        g += rand(r, r.randint(50, 500))
        if r.random() < 0.5: g = rc(g)
        cov = r.choice([15, 30, 60, 150])
        genomes.append((g, cov))
        if r.random() < 0.2:
            genomes.append((mutate(r, g, 0.01), max(3, cov // 6)))
    return genomes

def reads(seed, genomes, L, ins, sd, err):
    r = random.Random(seed * 31 + 3)
    p1, p2 = [], []
    for g, cov in genomes:
        for _ in range(int(len(g) * cov / (L * 2))):
            l = min(len(g), max(L, int(r.gauss(ins, sd))))
            s = r.randint(0, len(g) - l); f = g[s:s + l]
            if r.random() < 0.5: f = rc(f)
            p1.append(mutate(r, f[:L], err)); p2.append(mutate(r, rc(f)[:L], err))
    idx = list(range(len(p1))); r.shuffle(idx)
    return [p1[i] for i in idx], [p2[i] for i in idx]

def fasta(path):
    out, cur = [], None
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            out.append([line[1:].strip(), ''])
        else: out[-1][1] += line.strip()
    return out

def write_fastq(path, seqs):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))

def text(path):
    return open(path).read() if os.path.exists(path) else None

def one(mode, seed, work):
    d = '%s/%s_%d' % (work, mode, seed)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    r = random.Random(seed * 13 + 5)
    names = r.sample(['AMP', 'AT', 'CStart', 'KS', 'KR', 'TE', 'domX', 'domY'], r.randint(2, 5))
    installed = os.environ.get('SPADES_INSTALLED_HMMS')          # 'bio' or 'corona'
    if installed:
        models, anc = installed_models(installed, d)
        names = r.sample(sorted(anc), r.randint(2, 4))
        hmms = d + '/hmms'
    else:
        models, anc = build_models(seed, d, names)
        hmms = d + '/models.hmm'
    if not installed: open(hmms, 'w').write(models)
    genomes = sample(seed, names, anc)
    L = r.choice([75, 100, 150])
    if mode in ('plasmid', 'metaplasmid'):                               # circular replicons (reads across the origin)
        genomes = [(g + g[:600], c) for g, c in genomes]
    r1, r2 = reads(seed, genomes, L, r.choice([220, 300, 450]), 30, r.choice([0.0, 0.002, 0.008]))
    write_fastq(d + '/r1.fq', r1); write_fastq(d + '/r2.fq', r2)
    flags = {'custom': [], 'corona': ['--corona'], 'bio': ['--bio'], 'meta': ['--meta'], 'sc': ['--sc'], 'isolate': ['--isolate'], 'plasmid': ['--plasmid'],
             'metaplasmid': ['--metaplasmid'], 'rna': ['--rna']}[mode]
    cmd = ['spades.py'] + flags + ['--custom-hmms', hmms, '--only-assembler', '-t', '1', '--disable-gzip-output',
                                   '-1', d + '/r1.fq', '-2', d + '/r2.fq', '-o', d + '/a']
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write('seed %d failed: %s\n' % (seed, p.stdout[-2000:])); return None
    o = d + '/a'
    last = o + '/K%d' % max(int(x[1:]) for x in os.listdir(o) if x[0] == 'K' and x[1:].isdigit())
    return {'name': '%s_%d' % (mode, seed), 'mode': mode, 'models': models, 'r1': r1, 'r2': r2,
            'contigs': [s for _, s in fasta(o + '/raw_contigs.fasta')], 'scaffolds': [s for _, s in fasta(o + '/raw_scaffolds.fasta')],
            'clusters': fasta(last + '/gene_clusters.fasta'), 'statistics': text(o + '/hmm_statistics.txt'), 'dot': text(o + '/domain_graph.dot')}

if __name__ == '__main__':
    mode, work, out, a, b = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    os.makedirs(work, exist_ok=True)
    with gzip.open(out, 'wt') as f:
        for seed in range(a, b):
            row = one(mode, seed, work)
            if row: f.write(json.dumps(row) + '\n')
