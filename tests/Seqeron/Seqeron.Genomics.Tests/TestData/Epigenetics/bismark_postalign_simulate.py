# Simulation of TestData/Epigenetics/bismark_postalign_{reads.fq,reads_1.fq,reads_2.fq} (seed 20261227) on the genome of bismark_aligner_genome.fa.
# A duplicate-rich corpus for the Bismark stages after the aligner (deduplicate_bismark, filter_non_conversion, bismark2bedGraph, coverage2cytosine):
# loci sampled several times (same start / same end / different read length / indel / different conversion draws), UMI-style ":BARCODE" name suffixes,
# a fraction of reads with failed bisulfite conversion (non-CG methylation) and, for pairs, one bad mate.
# Run in a directory containing genome/g.fa (= bismark_aligner_genome.fa):  python3 bismark_postalign_simulate.py  (writes reads.fq, reads_1.fq, reads_2.fq), then (v0.24.2, bowtie2 2.5.2):
#   bismark_genome_preparation --bowtie2 genome ; bismark --bowtie2 --sam [--non_directional] -o out_se genome reads.fq ; bismark --bowtie2 --sam [--non_directional] -o out_pe genome -1 reads_1.fq -2 reads_2.fq
#   bismark_methylation_extractor -s|-p --comprehensive [--CX] out/*.sam ; bismark2bedGraph ... ; coverage2cytosine ... ; deduplicate_bismark -s|-p [--barcode] ... ; filter_non_conversion ...
# (the exact commands per oracle file are in the header of each oracle .tsv)
import random

g = {}
name = None
for l in open('genome/g.fa'):
    l = l.strip()
    if l.startswith('>'):
        name = l[1:]
        g[name] = ''
    else:
        g[name] += l
genome = g
rng = random.Random(20261227)


def comp(s): return s.translate(str.maketrans('ACGTN', 'TGCAN'))
def rc(s): return comp(s)[::-1]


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


def converted(ch, strand, start, n, ncr):
    """forward-orientation converted region of the top (OT/CTOT) or bottom (OB/CTOB) strand; ncr = chance that an unmethylated C stays C (failed conversion)"""
    s = genome[ch]; t, b = meth[ch]
    out = []
    for k, base in enumerate(s[start:start+n]):
        p = start + k
        if strand in ('OT', 'CTOT'):
            out.append(('C' if (t[p] or rng.random() < ncr) else 'T') if base == 'C' else base)
        else:
            out.append(('G' if (b[p] or rng.random() < ncr) else 'A') if base == 'G' else base)
    return ''.join(out)


def damage(r, errs, dele):
    r = list(r)
    for i in range(len(r)):
        if rng.random() < errs: r[i] = rng.choice([x for x in 'ACGT' if x != r[i]])
    if dele and len(r) > 30:
        p = rng.randrange(10, len(r)-10)
        del r[p:p+dele]
    return ''.join(r)


def read_from(ch, strand, start, n, ncr):
    fw = converted(ch, strand, start, n, ncr)
    return fw if strand in ('OT', 'CTOB') else rc(fw)


# repeat regions (family copies and their reverse complement, tandem repeat, N gap): reads placed there may be ambiguous, so the duplicate loci avoid them
def _regions(k=32, pad=120):
    seen = {}
    for ch, sq in genome.items():
        for i in range(len(sq) - k + 1):
            for km in (sq[i:i+k], rc(sq[i:i+k])):
                seen.setdefault(km, set()).add((ch, i))
    reg = {ch: [] for ch in genome}
    for ch, sq in genome.items():
        for i in range(len(sq) - k + 1):
            km = sq[i:i+k]
            if len(seen[km]) > 1 or 'N' in km:
                reg[ch].append((i - pad, i + k + pad))
    return reg


REG = _regions()


def avoid(ch, lo, hi):
    return any(lo < b and hi > a for a, b in REG[ch])


L = {c: len(s) for c, s in genome.items()}
strands = ['OT', 'OB', 'CTOT', 'CTOB']
barcodes = ['ACGT', 'TTAG', 'GGCA', 'CATC']
ncr_good = 0.012

# ---------------------------------------------------------------- single-end
reads = []
rid = 0


def add_se(seq, tag, bc, ncr_flag=''):
    global rid
    rid += 1
    q = ''.join(chr(33 + rng.randint(10, 40)) for _ in seq)
    reads.append(('r%04d_%s%s:%s' % (rid, tag, ncr_flag, bc), seq, q))


for loc in range(70):
    ch = rng.choice(['chr1', 'chr2', 'chr2'])
    st = rng.choice(strands)
    n = rng.choice([50, 75, 100])
    while True:
        start = rng.randrange(0, L[ch] - n - 8)
        if not avoid(ch, start, start + n): break
    end = start + n
    k = rng.choice([1, 2, 2, 3, 4, 6])
    for c in range(k):
        v = rng.choice(['same', 'same', 'trim3', 'trim5', 'del', 'barcode'])
        s2, n2, dele = start, n, 0
        if v == 'trim3':                  # forward strands: same start; reverse strands: different end
            n2 = n - rng.randint(1, 12)
        elif v == 'trim5':                # forward strands: different start; reverse strands: same end
            cut = rng.randint(1, 12); s2 = start + cut; n2 = n - cut
        elif v == 'del':
            dele = rng.choice([1, 2, 3])
        ncr = 0.45 if rng.random() < 0.12 else ncr_good
        bc = rng.choice(barcodes[:2]) if v != 'barcode' else rng.choice(barcodes)
        r = damage(read_from(ch, st, s2, n2, ncr), rng.choice([0, 0, 0.01]), dele)
        add_se(r, 'L%d_%s_%s_%d_%s' % (loc, v, st, s2, ch), bc, 'B' if ncr > 0.1 else '')
for _ in range(40):                       # singletons
    ch = rng.choice(['chr1', 'chr2']); st = rng.choice(strands); n = rng.choice([36, 50, 75, 100])
    while True:
        start = rng.randrange(0, L[ch] - n - 8)
        if not avoid(ch, start, start + n): break
    ncr = rng.choice([ncr_good]*4 + [0.1, 0.25, 0.6])
    add_se(read_from(ch, st, start, n, ncr), 'S_%s_%s_%d' % (st, ch, start), rng.choice(barcodes), 'B' if ncr > 0.1 else '')
for ch in ('chr1', 'chr2'):               # chromosome ends, twice each (duplicates at the ends)
    for k in range(3):
        n = rng.choice([36, 50]); st = rng.choice(strands)
        start = rng.choice([0, 1, L[ch] - n, L[ch] - n - 1])
        for c in range(2):
            add_se(read_from(ch, st, start, n, ncr_good), 'EDGE_%s_%s_%d' % (st, ch, start), barcodes[c])

with open('reads.fq', 'w') as f:
    for name, s, q in reads:
        f.write('@%s\n%s\n+\n%s\n' % (name, s, q))
print(len(reads), 'reads')

# ---------------------------------------------------------------- paired-end


def pair_from(ch, strand, start, frag, n1, n2, trim1, ncr1, ncr2):
    f1 = converted(ch, strand, start, frag, ncr1)
    f2 = converted(ch, strand, start, frag, ncr2) if ncr2 != ncr1 else f1
    if strand == 'OT':     return f1[trim1:trim1+n1], rc(f2)[:n2]
    if strand == 'OB':     return rc(f1)[trim1:trim1+n1], f2[:n2]
    if strand == 'CTOT':   return rc(f1)[trim1:trim1+n1], f2[:n2]
    return f1[trim1:trim1+n1], rc(f2)[:n2]


pairs = []
pid = 0


def add_pe(r1, r2, tag, bc, flag=''):
    global pid
    pid += 1
    q1 = ''.join(chr(33 + rng.randint(10, 40)) for _ in r1)
    q2 = ''.join(chr(33 + rng.randint(10, 40)) for _ in r2)
    pairs.append(('p%04d_%s%s:%s' % (pid, tag, flag, bc), r1, r2, q1, q2))


for loc in range(50):
    ch = rng.choice(['chr1', 'chr2', 'chr2'])
    st = rng.choice(strands)
    frag = rng.randint(120, 400)
    while True:
        start = rng.randrange(0, L[ch] - frag - 4)
        if not avoid(ch, start, start + frag): break
    k = rng.choice([1, 2, 2, 3, 4, 5])
    for c in range(k):
        v = rng.choice(['same', 'same', 'len', 'shift', 'barcode'])
        n1 = rng.choice([50, 75, 100]); n2 = rng.choice([50, 75, 100])
        s2, frag2 = start, frag
        if v == 'len': n1 = 50; n2 = 100       # different mate lengths, same fragment
        if v == 'shift':                       # fragment with a different start (same end) or a different end (same start)
            if rng.random() < 0.5: s2 = start + rng.randint(1, 8); frag2 = frag - (s2 - start)
            else: frag2 = frag - rng.randint(1, 8)
        n1 = min(n1, frag2); n2 = min(n2, frag2)
        ncr1 = 0.45 if rng.random() < 0.1 else ncr_good
        ncr2 = 0.45 if rng.random() < 0.1 else ncr_good
        r1, r2 = pair_from(ch, st, s2, frag2, n1, n2, 0, ncr1, ncr2)
        bc = rng.choice(barcodes[:2]) if v != 'barcode' else rng.choice(barcodes)
        add_pe(damage(r1, rng.choice([0, 0, 0.01]), 0), damage(r2, rng.choice([0, 0, 0.01]), 0),
               'L%d_%s_%s_%d_%d' % (loc, v, st, s2, frag2), bc, 'B' if (ncr1 > 0.1 or ncr2 > 0.1) else '')
for _ in range(30):                        # singletons, some with a bad mate
    ch = rng.choice(['chr1', 'chr2']); st = rng.choice(strands)
    frag = rng.randint(100, 400)
    while True:
        start = rng.randrange(0, L[ch] - frag - 4)
        if not avoid(ch, start, start + frag): break
    ncr1 = rng.choice([ncr_good]*3 + [0.3, 0.6]); ncr2 = rng.choice([ncr_good]*3 + [0.3, 0.6])
    r1, r2 = pair_from(ch, st, start, frag, 75, 75, 0, ncr1, ncr2)
    add_pe(r1, r2, 'S_%s_%s_%d_%d' % (st, ch, start, frag), rng.choice(barcodes), 'B' if (ncr1 > 0.1 or ncr2 > 0.1) else '')
for st in strands:                          # chromosome ends, twice each
    for c in range(2):
        r1, r2 = pair_from('chr2', st, 0, 80, 50, 50, 0, ncr_good, ncr_good)
        add_pe(r1, r2, 'EDGEL_%s' % st, barcodes[c])
        r1, r2 = pair_from('chr2', st, L['chr2'] - 80, 80, 50, 50, 0, ncr_good, ncr_good)
        add_pe(r1, r2, 'EDGER_%s' % st, barcodes[c])

with open('reads_1.fq', 'w') as f1, open('reads_2.fq', 'w') as f2:
    for name, r1, r2, q1, q2 in pairs:
        f1.write('@%s\n%s\n+\n%s\n' % (name, r1, q1))
        f2.write('@%s\n%s\n+\n%s\n' % (name, r2, q2))
print(len(pairs), 'pairs')

# ---------------------------------------------------------------- edge-case genome and coverage for coverage2cytosine (writes bismark_postalign_edge_genome.fa, bismark_postalign_edge.cov, bismark_postalign_edge_clean.cov)
erng = random.Random(20261228)


def rnd(n, gc=0.5):
    return ''.join(erng.choice('GC') if erng.random() < gc else erng.choice('AT') for _ in range(n))


edge = {
    # starts with a CpG on both strands, GC / AC / GT motifs in the first bases, ends with CG and a GC
    'chrA': 'CGACGT' + rnd(180, .55) + 'AGCACGT' + rnd(120, .5) + 'TTGCTTACAGTA' + rnd(60, .6) + 'ACG',
    # starts GC, AC at index 1, GT at index 2; lower case stretch; ends CC
    'chrB': 'GCACGTGC' + rnd(100, .5) + 'ggcgcgcctacgtgg' + rnd(90, .6) + 'CGCC',
    'chrC': 'ACGCGT',                                  # shorter than most contexts
    'chrD': 'TGCA' + rnd(150, .5) + 'GCGC',            # no coverage (only reported without a threshold); ends GC GC
    'chrE': rnd(60, .5) + 'CNG' + 'NCG' + 'CGN' + rnd(40, .6) + 'N' * 7 + 'ACGTGC' + rnd(70, .5) + 'AC',
    'chrF': 'AC' + rnd(30, .5),                         # DRACH at the very start
}
with open('bismark_postalign_edge_genome.fa', 'w') as f:
    for k, v in edge.items():
        f.write('>%s some description\n' % k)
        for i in range(0, len(v), 50): f.write(v[i:i+50] + '\n')


def cyt_positions(seq):
    s = seq.upper()
    return [i + 1 for i, b in enumerate(s) if b in 'CG']


def cov_line(ch, pos, m, u):
    return '%s\t%d\t%d\t%.15g\t%d\t%d\n' % (ch, pos, pos, m / (m + u) * 100, m, u)


def make_cov(order, drop=0.55):
    lines = []
    for ch, part in order:
        if ch not in edge:                      # a chromosome that is not in the genome
            lines += [cov_line(ch, p, 2, 3) for p in (5, 9, 14)]
            continue
        pos = [p for p in cyt_positions(edge[ch]) if erng.random() > drop]
        # restrict to one half of the chromosome for the second block of a chromosome
        if part == 1: pos = [p for p in pos if p <= len(edge[ch]) // 2]
        if part == 2: pos = [p for p in pos if p > len(edge[ch]) // 2]
        for p in pos:
            m = erng.choice([0, 0, 1, 2, 3, 5, 9]); u = erng.choice([0, 1, 1, 2, 4, 7])
            if m + u == 0: u = 1
            lines.append(cov_line(ch, p, m, u))
    return lines


lines = make_cov([('chrB', 1), ('chrA', 0), ('chrB', 2), ('chrZ', 0), ('chrE', 0), ('chrC', 0), ('chrF', 0)])
lines.insert(3, cov_line('chrA', cyt_positions(edge['chrA'])[7], 1, 511))   # 1 / 512 = 0.1953125 %: an exact tie of sprintf("%.6f")
open('bismark_postalign_edge.cov', 'w').write(''.join(lines))
# a clean file (one block per chromosome, every CpG with coverage on both strands for the merge tests)
clean = []
for ch in ('chrA', 'chrB', 'chrC', 'chrE'):
    s = edge[ch].upper()
    for p in cyt_positions(edge[ch]):
        if erng.random() < 0.7:
            m = erng.choice([0, 1, 2, 3, 6, 10]); u = erng.choice([0, 1, 2, 5, 8])
            if m + u == 0: u = 2
            clean.append(cov_line(ch, p, m, u))
open('bismark_postalign_edge_clean.cov', 'w').write(''.join(clean))
print('edge genome written')
