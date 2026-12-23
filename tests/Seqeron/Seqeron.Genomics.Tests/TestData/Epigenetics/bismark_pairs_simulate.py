# Simulation of TestData/Epigenetics/bismark_pairs_{reads_1,reads_2}.fq (seed 20261226) on the genome of bismark_aligner_genome.fa.
# Run in a directory containing pairs/genome/g.fa (= bismark_aligner_genome.fa):  python3 bismark_pairs_simulate.py  (writes pairs/reads_1.fq, pairs/reads_2.fq)
#   bismark_genome_preparation --bowtie2 pairs/genome ; bismark --bowtie2 --sam [--non_directional|--pbat] --ambiguous --un -o out pairs/genome -1 pairs/reads_1.fq -2 pairs/reads_2.fq ;
#   bismark_methylation_extractor -p --comprehensive --no_header [--ignore 3 --ignore_3prime 2 --ignore_r2 2 --ignore_3prime_r2 1 | --include_overlap] out/*_pe.sam
#   (v0.24.2, bowtie2 2.5.2; the Bismark copy only adds the SAM tags ZA:Z (sum of AS), ZB:Z (second-best sum), ZC:Z (AS1), ZD:Z (AS2) to the paired-end output)
import random, sys
rng = random.Random(20261225)
def rand_seq(n, gc):
    return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))
def comp(s): return s.translate(str.maketrans('ACGTN','TGCAN'))
def rc(s): return comp(s)[::-1]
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
# the genome must be the committed one
g = {}
name = None
for l in open('pairs/genome/g.fa'):
    l = l.strip()
    if l.startswith('>'): name = l[1:]; g[name] = ''
    else: g[name] += l
assert g == genome, 'genome differs from the committed bismark_aligner_genome.fa'

rng = random.Random(20261226)   # the pair stream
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
    if b == 'C' and a in 'AGT': return 'CHG'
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

def converted(ch, strand, start, n):
    """forward-orientation converted region of the top (OT/CTOT) or bottom (OB/CTOB) strand"""
    s = genome[ch]; t, b = meth[ch]
    out = []
    for k, base in enumerate(s[start:start+n]):
        p = start + k
        if strand in ('OT', 'CTOT'):
            out.append(('C' if (t[p] or rng.random() < 0.012) else 'T') if base == 'C' else base)
        else:
            out.append(('G' if (b[p] or rng.random() < 0.012) else 'A') if base == 'G' else base)
    return ''.join(out)

def damage(r, errs, ins, dele, nrate):
    r = list(r)
    for i in range(len(r)):
        if rng.random() < errs: r[i] = rng.choice([x for x in 'ACGT' if x != r[i]])
        if rng.random() < nrate: r[i] = 'N'
    if ins and len(r) > 20:
        p = rng.randrange(8, len(r)-8)
        for _ in range(ins): r.insert(p, rng.choice('ACGT'))
    if dele and len(r) > 20:
        p = rng.randrange(8, len(r)-8)
        del r[p:p+dele]
    return ''.join(r)

def pair_from(ch, strand, start, frag, n1, n2, trim1=0):
    """mates of one fragment [start, start+frag) from the given converted strand"""
    f = converted(ch, strand, start, frag)
    if strand == 'OT':     r1, r2 = f[trim1:trim1+n1], rc(f)[:n2]
    elif strand == 'OB':   r1, r2 = rc(f)[trim1:trim1+n1], f[:n2]
    elif strand == 'CTOT': r1, r2 = rc(f)[trim1:trim1+n1], f[:n2]
    else:                  r1, r2 = f[trim1:trim1+n1], rc(f)[:n2]   # CTOB
    return r1, r2

pairs = []
pid = 0
def add(r1, r2, tag):
    global pid
    pid += 1
    q1 = ''.join(chr(33 + rng.randint(10, 40)) for _ in r1)
    q2 = ''.join(chr(33 + rng.randint(10, 40)) for _ in r2)
    pairs.append(('p%04d_%s' % (pid, tag), r1, r2, q1, q2))

lens = [36, 50, 50, 75, 100, 101]
strands = ['OT']*35 + ['OB']*35 + ['CTOT']*15 + ['CTOB']*15
errs_ch = [0, 0, 0, 0.01, 0.02, 0.04, 0.08]
for _ in range(110):                                  # ordinary fragments
    ch = rng.choice(['chr1', 'chr1', 'chr2']); st = rng.choice(strands)
    n1 = rng.choice(lens); n2 = rng.choice(lens)
    frag = rng.randint(max(n1, n2, 40), 470)
    start = rng.randrange(0, len(genome[ch]) - frag)
    r1, r2 = pair_from(ch, st, start, frag, n1, n2)
    ins = 1 if rng.random() < 0.06 else 0
    dele = rng.choice([1, 2, 3]) if rng.random() < 0.06 else 0
    r1 = damage(r1, rng.choice(errs_ch), ins, dele, 0.003)
    r2 = damage(r2, rng.choice(errs_ch), 1 if rng.random() < 0.06 else 0, 0, 0.003)
    add(r1, r2, '%s_%s_%d_%d' % (st, ch, start, frag))
for _ in range(40):                                   # mates overlapping or one containing the other (fragment shorter than the mates)
    ch = rng.choice(['chr1', 'chr2']); st = rng.choice(strands)
    n1 = rng.choice([50, 75, 100]); n2 = rng.choice([50, 75, 100])
    frag = rng.randint(30, max(n1, n2) + 10)
    frag = max(frag, 30)
    start = rng.randrange(0, len(genome[ch]) - frag)
    f = converted(ch, st, start, frag)
    r1, r2 = pair_from(ch, st, start, frag, min(n1, frag), min(n2, frag))
    add(damage(r1, rng.choice([0, 0.01]), 0, 0, 0), damage(r2, rng.choice([0, 0.01]), 0, 0, 0), 'SHORT_%s_%s_%d_%d' % (st, ch, start, frag))
for _ in range(30):                                   # 5'-trimmed mate 1: mate 2 extends past the start of mate 1 (dovetail)
    ch = rng.choice(['chr1', 'chr2']); st = rng.choice(strands)
    n1 = rng.choice([36, 50, 75]); n2 = rng.choice([50, 75, 100])
    frag = rng.randint(70, 140)
    trim = rng.randint(6, 25)
    start = rng.randrange(0, len(genome[ch]) - frag)
    r1, r2 = pair_from(ch, st, start, frag, min(n1, frag - trim), min(n2, frag), trim1=trim)
    add(r1, r2, 'DOVE_%s_%s_%d_%d_%d' % (st, ch, start, frag, trim))
for _ in range(20):                                   # fragments around the maximum insert size 500
    ch = 'chr2'; st = rng.choice(strands)
    frag = rng.choice([480, 495, 499, 500, 501, 505, 520, 600])
    start = rng.randrange(0, len(genome[ch]) - frag)
    r1, r2 = pair_from(ch, st, start, frag, 50, 50)
    add(r1, r2, 'LONG_%s_%d' % (st, frag))
pos0 = genome['chr1'].find(fam)
for k in range(25):                                   # repeat family
    st = rng.choice(strands); frag = rng.randint(100, 260)
    off = rng.randrange(0, 260 - frag + 1)
    r1, r2 = pair_from('chr1', st, pos0 + off, frag, 50, 50)
    add(damage(r1, rng.choice([0, 0.01]), 0, 0, 0), damage(r2, rng.choice([0, 0.01]), 0, 0, 0), 'REP_%s_%d' % (st, pos0 + off))
for cp, label in ((cp2, 2), (cp7, 7)):               # mutated repeat copy: unique by score with a second-best pair
    cpos = genome['chr1'].find(cp)
    dpos = [i for i in range(260) if fam[i] != cp[i]]
    for k in range(10):
        st = rng.choice(strands); frag = rng.randint(120, 260)
        d = rng.choice(dpos); lo = max(0, d - frag + 1); hi = min(260 - frag, d)
        if lo > hi: continue
        off = rng.randint(lo, hi)
        r1, r2 = pair_from('chr1', st, cpos + off, frag, 50, 50)
        add(r1, r2, 'COPY%d_%s_%d' % (label, st, cpos + off))
for ch in ('chr1', 'chr2'):                           # chromosome ends
    L = len(genome[ch])
    for k in range(10):
        st = rng.choice(strands); frag = rng.choice([60, 80, 120])
        start = rng.choice([0, 1, 2, 3, 4, L - frag, L - frag - 1, L - frag - 2, L - frag - 3, L - frag - 4])
        r1, r2 = pair_from(ch, st, start, frag, 50, 50)
        add(r1, r2, 'EDGE_%s_%s_%d_%d' % (st, ch, start, frag))
for k in range(8):                                    # unalignable
    add(rand_seq(50, .45), rand_seq(50, .45), 'RAND')
for k in range(8):                                    # one mate random
    ch = rng.choice(['chr1', 'chr2']); st = rng.choice(strands); frag = rng.randint(100, 300)
    start = rng.randrange(0, len(genome[ch]) - frag)
    r1, r2 = pair_from(ch, st, start, frag, 50, 50)
    if k % 2: r2 = rand_seq(50, .45)
    else: r1 = rand_seq(50, .45)
    add(r1, r2, 'HALF_%s' % st)
for k in range(12):                                   # mates from unrelated places (discordant) and in the wrong orientation
    st = rng.choice(strands)
    ch1 = rng.choice(['chr1', 'chr2']); ch2 = rng.choice(['chr1', 'chr2'])
    s1 = rng.randrange(0, len(genome[ch1]) - 200); s2 = rng.randrange(0, len(genome[ch2]) - 200)
    a1, _ = pair_from(ch1, st, s1, 150, 50, 50)
    _, b2 = pair_from(ch2, st, s2, 150, 50, 50)
    if k % 3 == 2: b2 = rc(b2)
    add(a1, b2, 'DISC_%s' % st)
for k in range(10):                                   # short mates
    ch = 'chr2'; st = rng.choice(strands); frag = rng.randint(60, 150)
    start = rng.randrange(0, len(genome[ch]) - frag)
    r1, r2 = pair_from(ch, st, start, frag, rng.choice([18, 20, 24, 28]), rng.choice([20, 28, 36]))
    add(r1, r2, 'SMALL_%s' % st)

def near_c(strand, ch, n, kind):
    s = genome[ch]
    while True:
        start = rng.randrange(0, len(s) - 250)
        top = strand in ('OT', 'CTOT')
        cand = [k for k in range(10, n - 10) if s[start + k] == ('C' if top else 'G') and (s[start+k+1] if top else s[start+k-1]) in 'ACGT']
        if cand: break
    return start, cand
for k in range(24):                                   # indel next to a cytosine context base in mate 1 or 2
    st = strands[k * 7 % len(strands)]; kind = 'del' if k % 2 == 0 else 'ins'; ch = rng.choice(['chr1', 'chr2'])
    n = rng.choice([50, 75]); frag = rng.randint(n + 20, 300)
    start, _ = near_c(st, ch, n, kind)
    r1, r2 = pair_from(ch, st, start, frag, n, n)
    target = 1 + (k // 2) % 2
    r = r1 if target == 1 else r2
    pos = rng.randrange(10, n - 10)
    r = r[:pos] + (r[pos+1:] if kind == 'del' else rng.choice('ACGT') + r[pos:])
    if target == 1: r1 = r
    else: r2 = r
    add(r1, r2, 'INDEL%d_%s_%s_%d' % (target, st, kind, start))

# chromosome-end grid: every strand with the fragment starting 0..3 bases from the left end and ending 0..3 bases before the right end of chr2
L2 = len(genome['chr2'])
for st in ('OT', 'OB', 'CTOT', 'CTOB'):
    for k in range(4):
        r1, r2 = pair_from('chr2', st, k, 80, 50, 50)
        add(r1, r2, 'GRIDL_%s_%d' % (st, k))
        r1, r2 = pair_from('chr2', st, L2 - 80 - k, 80, 50, 50)
        add(r1, r2, 'GRIDR_%s_%d' % (st, k))

with open('pairs/reads_1.fq', 'w') as f1, open('pairs/reads_2.fq', 'w') as f2:
    for name, r1, r2, q1, q2 in pairs:
        f1.write('@%s\n%s\n+\n%s\n' % (name, r1, q1))
        f2.write('@%s\n%s\n+\n%s\n' % (name, r2, q2))
print(len(pairs), 'pairs')
