#!/usr/bin/env python3
"""Real-output corpus of the SPAdes HMM stage (`spades.py --custom-hmms`, `--corona`, `--bio`; apt spades 3.15.5, -t 1) for the port (F4500-).

The profile HMMs are built here with the installed hmmbuild from random protein families (no third-party model data is stored); a GA line is added
to each. Genomes encode mutated copies of the domains in varying order, with shared nucleotide repeats that break the contigs, so that the domain graph
gets strong (scaffold) and weak (graph path) edges. Recorded: reads, models, gene_clusters.fasta (K<last>/; spades.py copies it to scaffolds.fasta and renames the assembly
to raw_contigs.fasta / raw_scaffolds.fasta in this mode), hmm_statistics.txt, domain_graph.dot, raw contigs and scaffolds.

    SPADES_INSTALLED_HMMS=bio|corona (read by os.environ) sweeps with the installed model files instead.
    SPADES_QUERY=aa|fa|dna|mix|tandem (F4521-): --custom-hmms with a directory of protein query files (.aa), DNA query files (.fa / .fna), DNA profiles
    (.hmm), all of them together, or protein profiles; the genomes hold tandem domain copies (multi-domain regions: the never re-seeded generator).
    SPADES_QUERY=rng (seeds 0..24): one protein query and a genome per line of spades_hmm_rng_cases.txt, inputs on which a re-seeded and a never
    re-seeded generator give different domain coordinates (two weak tandem arrays).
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

def tandem_sample(seed, names, gene_of):
    """As sample(), with genes from gene_of(r, name) and runs of 2-4 copies of a domain close together."""
    r = random.Random(seed * 1009 + 11)
    repeats = [rand(r, r.randint(90, 400)) for _ in range(2)]
    genomes = []
    for _ in range(r.randint(1, 2)):
        g = rand(r, r.randint(100, 600))
        for _ in range(r.randint(2, 5)):
            name = r.choice(names)
            x = gene_of(r, name)
            if r.random() < 0.45:
                for _ in range(r.randint(1, 3)):
                    x += rand(r, 3 * r.randint(0, 12)) + gene_of(r, name)
            g += x
            g += r.choice(repeats) if r.random() < 0.3 else rand(r, r.randint(20, 900))
        g += rand(r, r.randint(50, 500))
        if r.random() < 0.5: g = rc(g)
        cov = r.choice([15, 30, 60, 150])
        genomes.append((g, cov))
        if r.random() < 0.2:
            genomes.append((mutate(r, g, 0.01), max(3, cov // 6)))
    return genomes

def query_inputs(seed, d, kind):
    """A directory d/hmms of query / profile files and the genomes that carry their domains; returns [(file name, text)] in os.listdir order."""
    r = random.Random(seed * 7919 + 3)
    names = r.sample(['AMP', 'AT', 'CStart', 'KS', 'KR', 'TE', 'domX', 'domY'], r.randint(2, 4))
    os.makedirs(d + '/hmms')
    protein = {n: ''.join(r.choice(AA) for _ in range(r.randint(25, 110))) for n in names}
    dna = {n: ''.join(r.choice(CODONS[c]) for c in protein[n]) for n in names}
    def write(name, text):
        opener = gzip.open if name.endswith('.gz') else open
        with opener(d + '/hmms/' + name, 'wt') as f: f.write(text)
    def wrap(seq):
        return ''.join(seq[i:i + 60] + '\n' for i in range(0, len(seq), 60))
    def records(seqs, noise, letters):
        out = ''
        for n in seqs:
            q = ''.join(r.choice(letters) if r.random() < noise else c for c in seqs[n])
            out += '>%s%s\n%s' % (n, ' query of %s' % n if r.random() < 0.5 else '', wrap(q.lower() if r.random() < 0.15 else q))
        return out
    def family(n, anc, letters, alphabet, rate):
        sto = d + '/' + n + '.sto'
        with open(sto, 'w') as f:
            f.write('# STOCKHOLM 1.0\n')
            for i in range(8):
                f.write('m%d %s\n' % (i, ''.join(r.choice(letters) if r.random() < rate else c for c in anc)))
            f.write('//\n')
        subprocess.run(['hmmbuild', alphabet, '--seed', '42', '-n', n, d + '/' + n + '.hmm', sto], check=True, capture_output=True)
        out = []
        for line in open(d + '/' + n + '.hmm').read().split('\n'):
            if line.startswith(('DATE', 'COM ')): continue
            if line.startswith('STATS LOCAL MSV') and r.random() < 0.5:
                out.append('GA    12.00;' if alphabet == '--dna' else 'GA    25.00 20.00;')
            out.append(line)
        return '\n'.join(out)
    gz = '.gz' if r.random() < 0.25 else ''
    parts = [names] if kind != 'mix' else [names[0::3], names[1::3], names[2::3]]
    kinds = [kind] if kind != 'mix' else r.sample(['aa', 'fa', 'dna'], 3)
    for part, k in zip(parts, kinds):
        if not part: continue
        if k == 'aa':
            write('q%s.aa%s' % (part[0], gz), records({n: protein[n] for n in part}, 0.05, AA + 'XBZ'))
        elif k == 'fa':
            write('q%s.%s%s' % (part[0], r.choice(['fa', 'fna']), gz), records({n: dna[n] for n in part}, 0.04, 'ACGTNRY'))
        elif k == 'dna':
            for n in part:
                write(n + '.hmm' + gz, family(n, dna[n], 'ACGT', '--dna', 0.1))
        else:
            for n in part:
                write(n + '.hmm' + gz, family(n, protein[n], AA, '--amino', 0.15))
    def gene_of(r, n):
        if r.random() < 0.5:                                  # DNA near the query (nucleotide models); synonymous codons otherwise
            x = mutate(r, dna[n], r.choice([0.0, 0.03, 0.08, 0.15]))
        else:
            x = ''.join(r.choice(CODONS[r.choice(AA) if r.random() < 0.08 else c]) for c in protein[n])
        if r.random() < 0.15:
            a = r.randrange(0, len(x) // 2); x = x[a:a + r.randint(len(x) // 8, len(x))]
        return x
    files = []
    for f in os.listdir(d + '/hmms'):
        opener = gzip.open if f.endswith('.gz') else open
        with opener(d + '/hmms/' + f, 'rt') as h: files.append((f, h.read()))
    return files, tandem_sample(seed, names, gene_of)

def rng_inputs(seed, d):
    line = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'spades_hmm_rng_cases.txt')).read().split('\n')[seed]
    _, domain, coding = line.split()
    r = random.Random(seed)
    os.makedirs(d + '/hmms')
    query = '>rep\n%s\n' % domain
    open(d + '/hmms/q.aa', 'w').write(query)
    return [('q.aa', query)], [(rand(r, 300) + coding + rand(r, 300), 40)]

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
    query = os.environ.get('SPADES_QUERY')
    files = None
    if query:
        files, genomes = rng_inputs(seed, d) if query == 'rng' else query_inputs(seed, d, query)
        models, hmms = None, d + '/hmms'
    elif installed:
        models, anc = installed_models(installed, d)
        names = r.sample(sorted(anc), r.randint(2, 4))
        hmms = d + '/hmms'
    else:
        models, anc = build_models(seed, d, names)
        hmms = d + '/models.hmm'
    if not (installed or query): open(hmms, 'w').write(models)
    if not query: genomes = sample(seed, names, anc)
    L = r.choice([75, 100, 150])
    if mode in ('plasmid', 'metaplasmid'):                               # circular replicons (reads across the origin)
        genomes = [(g + g[:600], c) for g, c in genomes]
    r1, r2 = reads(seed, genomes, L, r.choice([220, 300, 450]), 30, 0.0 if query == 'rng' else r.choice([0.0, 0.002, 0.008]))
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
    gfa = {f: text(last + '/bgc_in_gfa/' + f) for f in sorted(os.listdir(last + '/bgc_in_gfa'))} if os.path.isdir(last + '/bgc_in_gfa') else {}
    head = {'name': '%s_%s%d' % (mode, query + '_' if query else '', seed), 'mode': mode, 'gfa': gfa}
    head.update({'files': files} if query else {'models': models})
    return {**head, 'r1': r1, 'r2': r2,
            'contigs': [s for _, s in fasta(o + '/raw_contigs.fasta')], 'scaffolds': [s for _, s in fasta(o + '/raw_scaffolds.fasta')],
            'clusters': fasta(last + '/gene_clusters.fasta'), 'statistics': text(o + '/hmm_statistics.txt'), 'dot': text(o + '/domain_graph.dot')}

if __name__ == '__main__':
    mode, work, out, a, b = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    os.makedirs(work, exist_ok=True)
    with gzip.open(out, 'wt') as f:
        for seed in range(a, b):
            row = one(mode, seed, work)
            if row: f.write(json.dumps(row) + '\n')
