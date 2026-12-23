# Simulation of TestData/Epigenetics/bismark_aligner_{genome.fa,reads.fq} (seed 20261225); run from a directory with runs/genome/ (python3 bismark_aligner_simulate.py), then:
#   bismark_genome_preparation --bowtie2 runs/genome ; bismark --bowtie2 --sam [--non_directional|--pbat] --ambiguous --un -o out runs/genome runs/reads.fq ; bismark_methylation_extractor -s --comprehensive --no_header [--ignore 3 --ignore_3prime 2] out/*.sam
#   (v0.24.2, bowtie2 2.5.2; the Bismark copy only adds the two SAM tags ZA:Z (AS) and ZB:Z (XS))
import random, sys
rng = random.Random(20261225)
def rand_seq(n, gc):
    return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))
def comp(s): return s.translate(str.maketrans('ACGTN','TGCAN'))
def rc(s): return comp(s)[::-1]

# genome: two chromosomes; CpG-rich islands, a 260 bp repeat family (copies with 0/2/7 differences), a tandem repeat, an N gap
def mutate(s, k):
    s = list(s)
    for p in rng.sample(range(len(s)), k):
        s[p] = rng.choice([b for b in 'ACGT' if b != s[p]])
    return ''.join(s)
fam = rand_seq(260, 0.5)
cp2 = mutate(fam, 2)
cp7 = mutate(fam, 7)
chr1 = rand_seq(1500, .40) + rand_seq(400, .70) + rand_seq(1000, .42) + fam + rand_seq(2000, .45) + cp2 + rand_seq(1200, .38) \
     + ('ACGTTGCAAC'*12) + rand_seq(1500, .5) + rand_seq(500, .72) + rand_seq(1500, .41) + 'N'*60 + rand_seq(2000, .44) + cp7 + rand_seq(1000, .46)
chr2 = rand_seq(2500, .43) + rand_seq(400, .68) + rand_seq(2500, .4) + rc(fam) + rand_seq(2000, .47) + rand_seq(300,.5)
genome = {'chr1': chr1, 'chr2': chr2}
with open('runs/genome/g.fa', 'w') as f:
    for k, v in genome.items():
        f.write('>%s\n' % k)
        for i in range(0, len(v), 60): f.write(v[i:i+60] + '\n')

# methylation state per forward position (C on top strand / G on bottom strand), by context
def ctx_top(s, i):
    if s[i] != 'C': return None
    a = s[i+1] if i+1 < len(s) else 'N'; b = s[i+2] if i+2 < len(s) else 'N'
    if a == 'G': return 'CG'
    if b == 'G' and a in 'ACT': return 'CHG'
    return 'CHH'
def ctx_bot(s, i):
    if s[i] != 'G': return None
    a = s[i-1] if i-1 >= 0 else 'N'; b = s[i-2] if i-2 >= 0 else 'N'
    if a == 'C': return 'CG'
    if b == 'C' and a in 'ACT'.translate(str.maketrans('ACT','TGA')): return 'CHG'
    return 'CHH'
pm = {'CG': .75, 'CHG': .12, 'CHH': .04}
meth = {}
for ch, s in genome.items():
    t = [False]*len(s); b = [False]*len(s)
    for i in range(len(s)):
        c = ctx_top(s, i)
        if c: t[i] = rng.random() < pm[c]
        c = ctx_bot(s, i)
        if c: b[i] = rng.random() < pm[c]
    meth[ch] = (t, b)

def read_from(ch, strand, start, n):
    s = genome[ch]; t, b = meth[ch]
    reg = s[start:start+n]
    ncr = 0.012
    out = []
    for k, base in enumerate(reg):
        p = start + k
        if strand in ('OT', 'CTOT'):
            if base == 'C':
                keep = t[p] or rng.random() < ncr
                out.append('C' if keep else 'T')
            else: out.append(base)
        else:
            if base == 'G':
                keep = b[p] or rng.random() < ncr
                out.append('G' if keep else 'A')
            else: out.append(base)
    fw = ''.join(out)       # forward-orientation converted region
    if strand in ('OT', 'CTOB'): return fw
    return rc(fw)

def damage(r, errs, ins, dele, nrate):
    r = list(r)
    for i in range(len(r)):
        if rng.random() < errs:
            r[i] = rng.choice([x for x in 'ACGT' if x != r[i]])
        if rng.random() < nrate: r[i] = 'N'
    if ins and len(r) > 20:
        p = rng.randrange(8, len(r)-8)
        for _ in range(ins): r.insert(p, rng.choice('ACGT'))
    if dele and len(r) > 20:
        p = rng.randrange(8, len(r)-8)
        del r[p:p+dele]
    return ''.join(r)

reads = []
lens = [36, 50, 50, 75, 100, 101, 150]
strands = ['OT']*35 + ['OB']*35 + ['CTOT']*15 + ['CTOB']*15
rid = 0
def add(seq, tag):
    global rid
    rid += 1
    q = ''.join(chr(33 + rng.randint(10, 40)) for _ in seq)
    reads.append(('r%04d_%s' % (rid, tag), seq, q))
for _ in range(170):
    ch = rng.choice(['chr1', 'chr1', 'chr2'])
    n = rng.choice(lens); st = rng.choice(strands)
    start = rng.randrange(0, len(genome[ch]) - n)
    e = rng.choice([0, 0, 0, 0.01, 0.02, 0.04, 0.08, 0.15])
    ins = 1 if rng.random() < 0.08 else 0
    dele = rng.choice([1, 2, 3]) if rng.random() < 0.08 else 0
    r = damage(read_from(ch, st, start, n), e, ins, dele, 0.003)
    add(r, '%s_%s_%d' % (st, ch, start))
# reads inside the repeat family copies (ambiguous / unique-by-score)
famstarts = [(chr1.find(fam), 'chr1'), (chr1.find(mutate.__call__(fam, 0)), 'chr1')]
pos0 = genome['chr1'].find(fam)
for k in range(30):
    st = rng.choice(strands); n = rng.choice([50, 75, 100])
    off = rng.randrange(0, 260 - n)
    r = damage(read_from('chr1', st, pos0 + off, n), rng.choice([0, 0.01, 0.03]), 0, 0, 0)
    add(r, 'REP_%s_%d' % (st, pos0 + off))

# reads of the mutated repeat copies covering a position where they differ from the others: unique alignment with a second-best hit (XS)
for cp, label in ((cp2, 2), (cp7, 7)):
    cpos = genome['chr1'].find(cp)
    dpos = [i for i in range(260) if fam[i] != cp[i]]
    for k in range(20):
        st = rng.choice(strands); n = rng.choice([50, 75, 100])
        d = rng.choice(dpos); lo = max(0, d - n + 1); hi = min(260 - n, d)
        if lo > hi: continue
        off = rng.randint(lo, hi)
        r = damage(read_from('chr1', st, cpos + off, n), rng.choice([0, 0, 0.01]), 0, 0, 0)
        add(r, 'COPY%d_%s_%d' % (label, st, cpos + off))
# tandem repeat
tp = genome['chr1'].find('ACGTTGCAAC'*12)
for k in range(8):
    st = rng.choice(strands); n = rng.choice([36, 50])
    r = read_from('chr1', st, tp + rng.randrange(0, 30), n)
    add(r, 'TAN_%s' % st)
# reads near chromosome ends
for ch in ('chr1', 'chr2'):
    L = len(genome[ch])
    for k in range(8):
        n = rng.choice([36, 50, 75]); st = rng.choice(strands)
        start = rng.choice([0, 1, 2, 3, L-n, L-n-1, L-n-2, L-n-3])
        add(read_from(ch, st, start, n), 'EDGE_%s_%s_%d' % (st, ch, start))
# unalignable random reads
for k in range(10):
    n = rng.choice([36, 50, 100])
    add(rand_seq(n, .45), 'RAND')
# short reads (below the 22-nt seed length)
for k in range(10):
    ch = 'chr2'; n = rng.choice([15, 18, 20, 24, 28]); st = rng.choice(strands)
    start = rng.randrange(0, len(genome[ch]) - n)
    add(read_from(ch, st, start, n), 'SHORT_%s' % st)

# indel next to a cytosine context base (Bismark's read-aligned pseudo-genome context)
def near_c(strand, ch, n, kind):
    s = genome[ch]
    while True:
        start = rng.randrange(0, len(s) - n)
        top = strand in ('OT', 'CTOT')
        cand = [k for k in range(10, n - 10) if s[start + k] == ('C' if top else 'G') and (s[start+k+1] if top else s[start+k-1]) in 'ACGT']
        if cand: break
    k = rng.choice(cand); nb = k + 1 if top else k - 1
    fwd = strand in ('OT', 'CTOB')
    r = nb if fwd else n - 1 - nb
    seq = list(read_from(ch, strand, start, n))
    if kind == 'del': del seq[r]
    else: seq.insert(r, rng.choice('ACGT'))
    return ''.join(seq), start
for k in range(16):
    st = strands[k * 7 % len(strands)]; kind = 'del' if k % 2 == 0 else 'ins'
    seq, start = near_c(st, rng.choice(['chr1', 'chr2']), rng.choice([50, 75, 100]), kind)
    add(seq, 'INDELC_%s_%s_%d' % (st, kind, start))
with open('runs/reads.fq', 'w') as f:
    for name, s, q in reads:
        f.write('@%s\n%s\n+\n%s\n' % (name, s, q))
print(len(reads), 'reads')
