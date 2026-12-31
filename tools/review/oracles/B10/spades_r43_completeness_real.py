#!/usr/bin/env python3
"""Real-output corpus of spades.py 3.15.5 (apt spades, -t 1) for the port's F5100-F5199: --ss with output files, --meta with a further library of any kind,
merged reads (--merged), assembly_graph_after_simplification.gfa, --large-genome, the output directory of the HMM modes and the mismatch corrector.

    python3 -I spades_r43_completeness_real.py <work dir> <out.jsonl.gz>

Every row holds the inputs (reads, contig libraries, flags) and the files the real program wrote. Data is simulated here; the HMM profiles are built with the
installed hmmbuild from random protein families (spades_hmm_real.py of this directory). Rows with 'fastq' run the default pipeline (BayesHammer), the others
--only-assembler.
"""
import gzip, json, os, random, shutil, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_hmm_real as H

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mut(r, s, rate): return ''.join(r.choice('ACGT') if r.random() < rate else c for c in s)

def genome_reads(seed):
    """Two repeats, one circular replicon at higher coverage, paired 2x100 reads; contigs: two genome fragments (contig libraries)."""
    r = random.Random(seed)
    rep = rand(r, 180)
    g = rand(r, 900) + rep + rand(r, 700) + rep + rand(r, 500)
    plasmid = rand(r, 700)
    r1, r2 = [], []
    for src, cov, circ in ((g, 22, False), (plasmid, 70, True)):
        s = src + src[:400] if circ else src
        for _ in range(int(len(src) * cov / 200)):
            n = r.randint(270, 330); p = r.randrange(0, len(s) - n); f = s[p:p + n]
            if r.random() < 0.5: f = rc(f)
            r1.append(mut(r, f[:100], 0.004)); r2.append(mut(r, rc(f[-100:]), 0.004))
    return r1, r2, [g[600:1500], g[1900:2600]]

def rna_reads(seed):
    """Stranded (rf) reads of alternatively spliced and unrelated transcripts."""
    r = random.Random(seed)
    ex = [rand(r, r.randint(120, 300)) for _ in range(5)]
    r1, r2 = [], []
    for s, cov in ((''.join(ex), 25), (ex[0] + ex[2] + ex[4], 15), (rand(r, 600), 20), (rand(r, 400), 40)):
        for _ in range(int(len(s) * cov / 150)):
            n = r.randint(180, 250); p = r.randrange(0, len(s) - n); f = s[p:p + n]
            r1.append(mut(r, rc(f[-75:]), 0.003)); r2.append(mut(r, f[:75], 0.003))
    return r1, r2

def merged_reads(seed):
    """Paired reads and merged reads (longer than a mate, shorter than two; a few with an N) of a repetitive genome."""
    r = random.Random(seed)
    reps = [rand(r, 180), rand(r, 330), rand(r, 90)]
    g = rand(r, 600) + reps[0] + rand(r, 400) + reps[1] + rand(r, 500) + reps[0] + rand(r, 300) + reps[2] + rand(r, 400) + reps[1] + rand(r, 300) + reps[2] + rand(r, 400)
    rl = [100, 75, 100, 151, 100, 75][seed % 6]
    cov = r.choice([18, 30, 45])
    r1, r2, m = [], [], []
    for _ in range(int(len(g) * cov * 0.6 / (2 * rl))):
        n = r.randint(2 * rl + 40, 2 * rl + 160); p = r.randrange(0, len(g) - n); f = g[p:p + n]
        if r.random() < 0.5: f = rc(f)
        r1.append(mut(r, f[:rl], 0.004)); r2.append(mut(r, rc(f[-rl:]), 0.004))
    for _ in range(int(len(g) * cov * 0.4 / (1.6 * rl))):
        n = r.randint(int(1.2 * rl), 2 * rl - 15); p = r.randrange(0, len(g) - n); f = g[p:p + n]
        if r.random() < 0.5: f = rc(f)
        s = mut(r, f, 0.004)
        if r.random() < 0.05:
            q = r.randrange(len(s)); s = s[:q] + 'N' + s[q + 1:]
        m.append(s)
    return r1, r2, m

def quals(r, seqs):
    return [''.join(chr(33 + (r.randint(2, 15) if r.random() < 0.03 else r.randint(30, 40))) for _ in s) for s in seqs]

def write(path, seqs, q=None):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs):
            f.write('@r%d\n%s\n+\n%s\n' % (i, s, q[i]) if q else '>r%d\n%s\n' % (i, s))

def fasta(path):
    return [s for _, s in H.fasta(path)]

def run(work, name, flags, r1, r2, merged=None, single=None, contigs=None, fastq=None, hmm_models=None):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    ext = 'fq' if fastq else 'fa'
    row = {'name': name, 'flags': flags, 'r1': r1, 'r2': r2}
    q = random.Random(name) if fastq else None
    args = []
    for key, seqs, opt in (('r1', r1, '-1'), ('r2', r2, '-2'), ('merged', merged, '--merged'), ('single', single, '-s')):
        if seqs is None: continue
        row[key] = seqs
        qs = quals(q, seqs) if fastq else None
        if qs: row['q_' + key] = qs
        write('%s/%s.%s' % (d, key, ext), seqs, qs)
        args += [opt, '%s/%s.%s' % (d, key, ext)]
    if contigs:
        kind, seqs = contigs
        row['contigs'] = {'kind': kind, 'sequences': seqs}
        write(d + '/c.fa', seqs); args += ['--' + kind, d + '/c.fa']
    if hmm_models:
        row['models'] = hmm_models
        open(d + '/models.hmm', 'w').write(hmm_models); args += ['--custom-hmms', d + '/models.hmm']
    cmd = ['spades.py'] + ([] if fastq else ['--only-assembler']) + ['-t', '1', '--disable-gzip-output', '-o', d + '/o'] + flags + args
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit('%s failed:\n%s' % (name, p.stdout[-3000:]))
    o = d + '/o'
    files = {}
    for f in sorted(os.listdir(o)):
        if f.endswith(('.fasta', '.fastg', '.gfa', '.paths', '.txt', '.dot')) and f != 'params.txt':
            files[f] = open(os.path.join(o, f)).read()
    if hmm_models:
        last = o + '/K%d' % max(int(x[1:]) for x in os.listdir(o) if x[0] == 'K' and x[1:].isdigit())
        for f in sorted(os.listdir(last + '/bgc_in_gfa')):
            files['bgc_in_gfa/' + f] = open(last + '/bgc_in_gfa/' + f).read()
    if '--careful' in flags:
        row['assembled'] = fasta(o + '/misc/assembled_contigs.fasta')
    row['files'] = files
    return row

def rows(work):
    for seed in (1, 2):
        for ss in ('rf', 'fr'):
            r1, r2 = rna_reads(seed)
            yield run(work, 'rna_ss%s_%d' % (ss, seed), ['--rna', '--ss', ss, '-k', '21,33'], r1, r2)
    r1, r2, c = genome_reads(3)
    for kind in ('trusted-contigs', 'untrusted-contigs', 'sanger'):
        yield run(work, 'meta_' + kind.split('-')[0], ['--meta', '-k', '21,33'], r1, r2, contigs=(kind, c))
    for name, flags in (('default', []), ('rr0', ['--disable-rr']), ('plasmid', ['--plasmid']), ('metaplasmid', ['--metaplasmid']), ('large', ['--large-genome']), ('sc', ['--sc'])):
        r1, r2, c = genome_reads(4)
        yield run(work, 'gfa_' + name, flags + ['-k', '21,33'], r1, r2)
    for seed, mode, flags in ((1, 'default', []), (3, 'default', []), (2, 'careful', ['--careful']), (4, 'meta', ['--meta', '-k', '21,33']),
                              (5, 'rna', ['--rna']), (6, 'sc', ['--sc']), (3, 'k55', ['-k', '33,55,77'])):
        r1, r2, m = merged_reads(seed)
        yield run(work, 'merged_%s_%d' % (mode, seed), flags, r1, r2, merged=m)
    for seed, mode, flags, single in ((1, 'default', [], False), (3, 'careful', ['--careful'], True), (4, 'meta', ['--meta'], False), (2, 'large', ['--large-genome'], False)):
        r1, r2, m = merged_reads(seed)
        yield run(work, 'hammer_%s_%d' % (mode, seed), flags, r1, r2, merged=m, single=r1[:60] if single else None, fastq=True)
    for seed, mode, flags in ((0, 'custom', []), (1, 'bio', ['--bio']), (2, 'careful', ['--careful']), (3, 'corona', ['--corona'])):
        d = os.path.join(work, 'models_%d' % seed); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        r = random.Random(seed * 13 + 5)
        names = r.sample(['AMP', 'AT', 'CStart', 'KS', 'KR', 'TE', 'domX', 'domY'], r.randint(2, 5))
        models, ancestors = H.build_models(seed, d, names)
        length = r.choice([75, 100, 150])
        r1, r2 = H.reads(seed, H.sample(seed, names, ancestors), length, r.choice([220, 300, 450]), 30, r.choice([0.0, 0.002, 0.008]))
        yield run(work, 'hmm_%s' % mode, flags, r1, r2, hmm_models=models)

if __name__ == '__main__':
    work, out = sys.argv[1], sys.argv[2]
    os.makedirs(work, exist_ok=True)
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
        for row in rows(work):
            f.write((json.dumps(row) + '\n').encode())
            print(row['name'], sorted(row['files']), flush=True)
