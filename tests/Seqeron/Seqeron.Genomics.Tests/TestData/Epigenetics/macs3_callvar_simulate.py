# Oracle generator for `macs3 callvar` (MACS3 3.1.0, PyPI; `--fermi off`) and for the MD tags of `samtools calmd`.
# Usage: python3 macs3_callvar_simulate.py OUT.jsonl.gz   (needs macs3 3.1.0 and samtools on PATH)
# Every line of the output is one JSON object: {"file": name, "text": ...} (an input shared by several cases) or
#   {"id", "kind": "callvar", "args": [macs3 options], "peaks": file, "treatment": file, "control": file|null, "status": "ok"|"error", "vcf": data lines, "header": ...}
#   {"id", "kind": "md", "reference": file (FASTA), "sam": file (no MD), "md": "name\tMD:Z:..." lines of `samtools calmd`}
# Inputs are simulated with a random reference, two haplotypes (SNVs, 1-3 bp insertions and deletions, shared and private), allele-specific read
# sampling, sequencing errors, base qualities (a fraction below Q20), duplicates, MAPQ 0 reads, soft/hard clips and (rarely) N operations; reads are written
# as SAM, sorted and given MD tags by `samtools sort` / `samtools calmd`, converted to BAM + BAI for macs3 and back to SAM text (`samtools view -h`) for the C# test.
#
# What the oracle fixes and does not fix:
#  * macs3 3.1.0 `BAMaccessor.get_reads_in_region` scans BGZF blocks from the first block of the region's bins and never compares the chromosome of a record,
#    so in a BAM whose block holds several chromosomes it returns the neighbouring chromosome's reads (or stops at them). Every oracle run therefore uses a BAM with the
#    reads of ONE chromosome (the header lists all); multi-chromosome inputs are the concatenation of the per-chromosome runs in the ordinal order of the chromosome names.
#  * reads with an N operation make `RACollection.__get_peak_REFSEQ` shorter than the peak (get_REFSEQ does not insert the skipped bases) and macs3 dies with IndexError
#    in `call_variants_at_range` for such peaks: status "error".
import random, subprocess, os, sys, json, gzip, tempfile, shutil

import random, subprocess, os, sys, tempfile

def revcomp(s): return s[::-1].translate(str.maketrans('ACGTN','TGCAN'))

class Sim:
    def __init__(self, rng, W):
        self.rng = rng; self.W = W

    def sh(self, args, check=True, stdout=None):
        r = subprocess.run(args, cwd=self.W, capture_output=True, text=True)
        if check and r.returncode != 0:
            raise RuntimeError(' '.join(args) + '\n' + r.stderr)
        return r

def make_ref(rng, L):
    return ''.join(rng.choice('ACGT') for _ in range(L))

def make_hap(rng, ref, nsnv, nins, ndel, shared=None):
    """return dict pos-> ('S',alt) / ('I', ins) (inserted after pos) / ('D', len)"""
    v = dict(shared or {})
    L = len(ref)
    used = set(v)
    def free(p, w=1):
        return all((q not in used) for q in range(p - 2, p + w + 3))
    for _ in range(nsnv):
        p = rng.randrange(5, L - 5)
        if free(p):
            a = rng.choice([c for c in 'ACGT' if c != ref[p]]); v[p] = ('S', a); used.add(p)
    for _ in range(nins):
        p = rng.randrange(5, L - 5)
        if free(p):
            v[p] = ('I', ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 3)))); used.add(p)
    for _ in range(ndel):
        p = rng.randrange(5, L - 8)
        d = rng.randint(1, 3)
        if free(p, d):
            v[p] = ('D', d); used.update(range(p, p + d))
    return v

def aln_read(rng, ref, hap, start, rl, errp, softclip=0.0, splice=0.0, hardclip=0.0):
    """Return (pos0, cigar, seq) for a read from hap starting at ref pos start with query length rl"""
    L = len(ref); i = start; q = []; ops = []
    def add(op, n):
        if ops and ops[-1][0] == op: ops[-1][1] += n
        else: ops.append([op, n])
    spliced = False
    while len(q) < rl and i < L:
        if splice and not spliced and len(q) >= 10 and len(q) < rl - 8 and rng.random() < splice:
            n = rng.randint(15, 40); add('N', n); i += n; spliced = True
            if i >= L - 10: return None
            continue
        v = hap.get(i)
        if v and v[0] == 'D':
            if q:
                add('D', v[1])
            i += v[1]; continue
        if not q: start = i
        base = ref[i]
        if v and v[0] == 'S': base = v[1]
        if rng.random() < errp: base = rng.choice([c for c in 'ACGT' if c != base])
        q.append(base); add('M', 1); i += 1
        if v and v[0] == 'I' and len(q) < rl:
            ins = v[1][:rl - len(q)]
            for c in ins: q.append(c)
            add('I', len(ins))
    if len(q) < rl: return None
    seq = ''.join(q)
    # trailing/leading ops must be M/S
    if ops[0][0] != 'M' or ops[-1][0] != 'M': return None
    pos = start
    if softclip and rng.random() < softclip:
        k = rng.randint(1, 4)
        if ops[0][1] > k + 2:
            ops[0][1] -= k; seq = ''.join(rng.choice('ACGT') for _ in range(k)) + seq[k:]
            ops.insert(0, ['S', k]); pos = start + k
    if hardclip and rng.random() < hardclip:
        ops.insert(0, ['H', rng.randint(1, 6)])
    if hardclip and rng.random() < hardclip:
        ops.append(['H', rng.randint(1, 6)])
    cig = ''.join(f'{n}{o}' for o, n in ops)
    return pos, cig, seq

def sam_text(chroms, recs, sort=True):
    lines = ['@HD\tVN:1.6\tSO:unsorted'] + [f'@SQ\tSN:{c}\tLN:{len(s)}' for c, s in chroms.items()] + ['@PG\tID:sim\tPN:sim']
    for r in recs: lines.append('\t'.join(str(x) for x in r))
    return '\n'.join(lines) + '\n'
import random, subprocess, os, sys, json, gzip, shutil

def build_dataset(rng, nchrom=2, rl_choices=(36, 40, 50), cover=(30, 80), ccover=(8, 25), errp=0.01, indel=True, softclip=0.05, dup_p=0.08, lowmapq_p=0.02, bias=None, control=True, chrlen=(500, 800), peaks_per=(2, 3), lowq_p=0.15, edge=0, splice=0.0, hardclip=0.0):
    chroms = {}; peaks = []; hap1 = {}; hap2 = {}
    for k in range(nchrom):
        name = f'chr{k+1}'; L = rng.randint(*chrlen)
        ref = make_ref(rng, L); chroms[name] = ref
        homs = make_hap(rng, ref, 4, 1 if indel else 0, 1 if indel else 0)
        h1 = make_hap(rng, ref, 6, 2 if indel else 0, 2 if indel else 0, shared=homs)
        h2 = make_hap(rng, ref, 6, 2 if indel else 0, 2 if indel else 0, shared=homs)
        # remove conflicts: positions where h1 and h2 have different variants within 3 bp of one another are kept (compound het is allowed)
        hap1[name] = h1; hap2[name] = h2
        p = rng.randint(20, 80)
        for _ in range(rng.randint(*peaks_per)):
            w = rng.randint(100, 220)
            if p + w + 40 > L: break
            peaks.append((name, p, p + w)); p += w + rng.randint(40, 120)
    def reads(cov, pref, flagbase_dup=True):
        recs = []; n = 0
        for (c, s, e) in peaks:
            ref = chroms[c]
            nreads = rng.randint(*cov)
            for _ in range(nreads):
                rl = rng.choice(rl_choices)
                st = rng.randint(max(0, s - rl + 5 - edge), min(len(ref) - rl - 3, e - 5 + edge))
                pr = pref if pref is not None else 0.5
                hap = hap1[c] if rng.random() < pr else hap2[c]
                a = aln_read(rng, ref, hap, st, rl, errp, softclip, splice, hardclip)
                if a is None: continue
                pos, cig, seq = a
                strand = rng.random() < 0.5
                qual = ''.join(chr(33 + (rng.randint(2, 19) if rng.random() < lowq_p else rng.randint(21, 40))) for _ in seq)
                mapq = 0 if rng.random() < lowmapq_p else 60
                flag = 16 if strand else 0
                rec = [f'r{n}', flag, c, pos + 1, mapq, cig, '*', 0, 0, seq, qual]
                n += 1
                recs.append(rec)
                while rng.random() < dup_p:
                    r2 = list(rec); r2[0] = f'r{n}'; n += 1
                    r2[10] = ''.join(chr(33 + rng.randint(21, 40)) for _ in seq)
                    recs.append(r2)
        return recs
    t = reads(cover, bias)
    cc = reads(ccover, 0.5) if control else None
    return chroms, peaks, t, cc

def to_sam(sim, name, chroms, recs):
    W = sim.W
    txt = sam_text(chroms, recs)
    open(os.path.join(W, name + '.raw.sam'), 'w').write(txt)
    sim.sh(['samtools', 'sort', '-o', name + '.sorted.bam', name + '.raw.sam'])
    return name + '.sorted.bam'

def add_md(sim, bam, chroms, name):
    with open(os.path.join(sim.W, 'ref.fa'), 'w') as f:
        for c, s in chroms.items(): f.write(f'>{c}\n{s}\n')
    sim.sh(['samtools', 'faidx', 'ref.fa'])
    r = subprocess.run(['samtools', 'calmd', '-b', bam, 'ref.fa'], cwd=sim.W, capture_output=True)
    open(os.path.join(sim.W, name + '.md.bam'), 'wb').write(r.stdout)
    sim.sh(['samtools', 'index', name + '.md.bam'])
    return name + '.md.bam'

def view(sim, bam):
    return sim.sh(['samtools', 'view', '-h', bam]).stdout

def run_macs(sim, t, c, peaks_txt, extra, out='out.vcf'):
    open(os.path.join(sim.W, 'peaks.bed'), 'w').write(peaks_txt)
    args = ['macs3', 'callvar', '-b', 'peaks.bed', '-t', t] + (['-c', c] if c else []) + ['-o', out, '--outdir', '.', '--verbose', '3'] + extra
    r = sim.sh(args, check=False)
    vcf = open(os.path.join(sim.W, out)).read() if os.path.exists(os.path.join(sim.W, out)) else None
    return r, vcf


OUT = sys.argv[1]
files = {}
cases = []

def addfile(name, text):
    files[name] = text
    return name

def data_lines(vcf):
    return '\n'.join(l for l in (vcf or '').split('\n') if l and not l.startswith('#'))

def run_case(cid, sim, tsam, csam, ptxt, args, tname, cname, pname, keep_header=False):
    W = sim.W
    for n, tx in (('t.sam', tsam), ('c.sam', csam)):
        if tx is None: continue
        open(os.path.join(W, n), 'w').write(tx)
        b = n.replace('.sam', '.bam')
        sim.sh(['samtools', 'view', '-b', '-o', b, n]); sim.sh(['samtools', 'index', b])
    r, vcf = run_macs(sim, 't.bam', 'c.bam' if csam is not None else None, ptxt, ['--fermi', 'off'] + args, out='o.vcf')
    status = 'ok' if r.returncode == 0 else 'error'
    rec = {'id': cid, 'kind': 'callvar', 'args': args, 'peaks': pname, 'treatment': tname, 'control': cname, 'status': status,
           'vcf': data_lines(vcf) if status == 'ok' else ''}
    if keep_header and status == 'ok':
        rec['header'] = '\n'.join(l for l in vcf.split('\n') if l.startswith('#'))
    cases.append(rec)
    return rec

def dataset(did, seed, **kw):
    rng = random.Random(seed)
    W = tempfile.mkdtemp(prefix='cvo_')
    sim = Sim(rng, W)
    chroms, peaks, t, c = build_dataset(rng, **kw)
    tb = add_md(sim, to_sam(sim, 't0', chroms, t), chroms, 't0')
    cb = add_md(sim, to_sam(sim, 'c0', chroms, c), chroms, 'c0') if c is not None else None
    ptxt = ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks)
    tsam = view(sim, tb); csam = view(sim, cb) if cb else None
    return sim, chroms, peaks, ptxt, tsam, csam

SMALL = dict(cover=(18, 45), ccover=(5, 18), peaks_per=(2, 3), chrlen=(450, 650))

# ---- plain datasets, default options
profiles = [
    ('d01', 1, dict(nchrom=1)),
    ('d02', 2, dict(nchrom=1, rl_choices=(37, 41, 51))),
    ('d03', 3, dict(nchrom=1, control=False, cover=(30, 80))),
    ('d04', 4, dict(nchrom=1, bias=0.8, cover=(30, 80))),
    ('d05', 5, dict(nchrom=1, bias=0.9, dup_p=0.3, cover=(30, 70))),
    ('d06', 6, dict(nchrom=1, errp=0.03, lowq_p=0.3)),
    ('d07', 7, dict(nchrom=1, softclip=0.3, hardclip=0.2, rl_choices=(30, 31, 60))),
    ('d08', 8, dict(nchrom=1, edge=6, peaks_per=(3, 4), dup_p=0.2)),
    ('d09', 9, dict(nchrom=1, splice=0.03, hardclip=0.2, softclip=0.2)),
    ('d10', 10, dict(nchrom=1, splice=0.03, hardclip=0.2, softclip=0.2)),
    ('d11', 12, dict(nchrom=1)),
]
bases = {}
for did, seed, kw in profiles:
    kw2 = dict(SMALL); kw2.update(kw)
    sim, chroms, peaks, ptxt, tsam, csam = dataset(did, seed, **kw2)
    bases[did] = (sim, chroms, peaks, ptxt, tsam, csam)
    addfile(f'{did}.bed', ptxt); addfile(f'{did}.t.sam', tsam)
    if did == 'd01': addfile('d01.fa', ''.join(f'>{c}\n{x}\n' for c, x in chroms.items()))
    if csam is not None: addfile(f'{did}.c.sam', csam)
    run_case(f'{did}_defaults', sim, tsam, csam, ptxt, [], f'{did}.t.sam', f'{did}.c.sam' if csam is not None else None, f'{did}.bed', keep_header=(did == 'd01'))

# ---- option sweeps on three datasets
sweeps = [['-Q', '10'], ['-Q', '30'], ['-D', '0'], ['-D', '2'], ['-D', '3'], ['-g', '60', '-G', '30'], ['-g', '20.7', '-G', '10.9'], ['--top2alleles-mratio', '0.6'],
          ['--top2alleles-mratio', '0.95'], ['--altallele-count', '0'], ['--altallele-count', '4'], ['--max-ar', '0.8'], ['--max-ar', '0.99']]
for did in ('d01', 'd03', 'd05'):
    sim, chroms, peaks, ptxt, tsam, csam = bases[did]
    for a in sweeps:
        run_case(f'{did}_' + '_'.join(x.strip('-') for x in a), sim, tsam, csam, ptxt, a, f'{did}.t.sam', f'{did}.c.sam' if csam is not None else None, f'{did}.bed')

# fractional GQ cut-offs between the observed qualities of d05 (truncation to int)
sim, chroms, peaks, ptxt, tsam, csam = bases['d05']
base = [l for l in cases if l['id'] == 'd05_defaults'][0]
qs = sorted(set((int(l.split('\t')[5]), l.split('\t')[9].split(':')[0]) for l in base['vcf'].split('\n') if l))
het = sorted(q for q, g in qs if g != '1/1'); homo = sorted(q for q, g in qs if g == '1/1')
if het and homo:
    for k, (gh, gm) in enumerate([(het[len(het) // 2] + 0.5, homo[0] + 0.5), (het[len(het) // 2] + 0.99, homo[-1] + 0.99), (het[len(het) // 2] - 0.01, homo[-1] - 0.01)]):
        run_case(f'd05_gqfraction{k}', sim, tsam, csam, ptxt, ['-g', repr(gh), '-G', repr(gm)], 'd05.t.sam', 'd05.c.sam', 'd05.bed')

# ---- edge cases on a small base dataset
sim, chroms, peaks, ptxt, tsam, csam = bases['d11']
lines = tsam.split('\n'); recs = [i for i, l in enumerate(lines) if l and not l.startswith('@')]
def mod(fn, idx):
    L = list(lines); L[idx] = fn(L[idx]); return '\n'.join(L)
def drop_md(l): return '\t'.join(x for x in l.split('\t') if not x.startswith('MD:Z:'))
def setf(idx, col, val):
    def f(l):
        x = l.split('\t'); x[col] = val(x[col]) if callable(val) else val; return '\t'.join(x)
    return f
mid = recs[len(recs) // 3]
edge = {
    'md_missing_mid': mod(drop_md, mid), 'md_missing_first': mod(drop_md, recs[0]), 'md_missing_last': mod(drop_md, recs[-1]),
    'seq_star': mod(lambda l: '\t'.join(l.split('\t')[:9] + ['*', '*'] + l.split('\t')[11:]), mid),
    'qual_star': mod(setf(mid, 10, '*'), mid), 'lowercase_seq': mod(setf(mid, 9, str.lower), mid),
    'n_r_bases': mod(lambda l: '\t'.join(l.split('\t')[:9] + [l.split('\t')[9][:5] + 'N' + l.split('\t')[9][6] + 'R' + l.split('\t')[9][8:]] + l.split('\t')[10:]), mid),
}
def flagged(fn, mapq=None):
    L = list(lines)
    for j, i in enumerate(recs):
        f = L[i].split('\t'); f[1] = str(fn(j, int(f[1])))
        if mapq is not None and j % 5 == 0: f[4] = str(mapq)
        L[i] = '\t'.join(f)
    return '\n'.join(L)
edge.update({
    'flag_paired_proper': flagged(lambda j, fl: fl | 3 if j % 3 == 0 else fl), 'flag_paired_not_proper': flagged(lambda j, fl: fl | 1 if j % 4 == 0 else fl),
    'flag_mate_unmapped': flagged(lambda j, fl: fl | 11 if j % 5 == 0 else fl), 'flag_secondary': flagged(lambda j, fl: fl | 256 if j % 6 == 0 else fl),
    'flag_duplicate': flagged(lambda j, fl: fl | 1024 if j % 3 == 0 else fl), 'flag_supplementary': flagged(lambda j, fl: fl | 2048 if j % 7 == 0 else fl),
    'flag_qcfail': flagged(lambda j, fl: fl | 512 if j % 7 == 0 else fl), 'flag_unmapped': flagged(lambda j, fl: fl | 4 if j % 9 == 0 else fl),
    'mapq_255': flagged(lambda j, fl: fl, 255), 'mapq_1': flagged(lambda j, fl: fl, 1),
})
for name, tx in edge.items():
    addfile(f'edge_{name}.t.sam', tx)
    run_case(f'edge_{name}', sim, tx, csam, ptxt, [], f'edge_{name}.t.sam', 'd11.c.sam', 'd11.bed')
L0 = len(chroms['chr1'])
extra = ptxt + 'chrZ\t10\t100\n' + f'chr1\t{L0 - 60}\t{L0 + 500}\n' + ptxt.split('\n')[0].replace('\t', ' ') + '\n'
addfile('edge_extra_peaks.bed', extra)
run_case('edge_extra_peaks', sim, tsam, csam, extra, [], 'd11.t.sam', 'd11.c.sam', 'edge_extra_peaks.bed')
run_case('edge_no_control', sim, tsam, None, ptxt, [], 'd11.t.sam', None, 'd11.bed')

# ---- control header without the chromosome of the treatment reads
rng = random.Random(21); W = tempfile.mkdtemp(prefix='cvo_'); sim = Sim(rng, W)
chroms, peaks, t, c = build_dataset(rng, nchrom=2, **SMALL)
tb = add_md(sim, to_sam(sim, 't0', chroms, t), chroms, 't0'); cb = add_md(sim, to_sam(sim, 'c0', chroms, c), chroms, 'c0')
tsam2, csam2 = view(sim, tb), view(sim, cb)
only2 = '\n'.join(l for l in tsam2.split('\n') if l.startswith('@') or (l and l.split('\t')[2] == 'chr2')) + '\n'
c_no2 = '\n'.join(l for l in csam2.split('\n') if (l.startswith('@') and not l.startswith('@SQ\tSN:chr2')) or (l and not l.startswith('@') and l.split('\t')[2] == 'chr1')) + '\n'
p2 = ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks)
addfile('ctl.bed', p2); addfile('ctl.t.sam', only2); addfile('ctl.c.sam', c_no2)
run_case('control_header_lacks_chromosome', sim, only2, c_no2, p2, [], 'ctl.t.sam', 'ctl.c.sam', 'ctl.bed')

# ---- three chromosomes: the concatenation of the per-chromosome runs
rng = random.Random(31); W = tempfile.mkdtemp(prefix='cvo_'); sim = Sim(rng, W)
chroms, peaks, t, c = build_dataset(rng, nchrom=3, **SMALL)
tb = add_md(sim, to_sam(sim, 't0', chroms, t), chroms, 't0'); cb = add_md(sim, to_sam(sim, 'c0', chroms, c), chroms, 'c0')
tsam3, csam3 = view(sim, tb), view(sim, cb)
p3 = ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks)
addfile('multi.bed', p3); addfile('multi.t.sam', tsam3); addfile('multi.c.sam', csam3)
parts = []
for ch in sorted(chroms):
    hd = [l for l in tsam3.split('\n') if l.startswith('@')]
    tr = [l for l in tsam3.split('\n') if l and not l.startswith('@') and l.split('\t')[2] == ch]
    cr = [l for l in csam3.split('\n') if l and not l.startswith('@') and l.split('\t')[2] == ch]
    chp = ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks if a == ch)
    r = run_case(f'multi_{ch}', sim, '\n'.join(hd + tr) + '\n', '\n'.join(hd + cr) + '\n', chp, [], 'multi.t.sam', 'multi.c.sam', 'multi.bed')
    parts.append(r['vcf'])
cases = [c for c in cases if not c['id'].startswith('multi_')]
cases.append({'id': 'multi_chromosome', 'kind': 'callvar', 'args': [], 'peaks': 'multi.bed', 'treatment': 'multi.t.sam', 'control': 'multi.c.sam', 'status': 'ok',
              'vcf': '\n'.join(p for p in parts if p)})
# what macs3 writes for the same BAM with all three chromosomes in one block (recorded only: reads of the neighbouring chromosomes are mixed in)
open(os.path.join(sim.W, 'all.sam'), 'w').write(tsam3); open(os.path.join(sim.W, 'allc.sam'), 'w').write(csam3)
sim.sh(['samtools', 'view', '-b', '-o', 'all.bam', 'all.sam']); sim.sh(['samtools', 'index', 'all.bam']); sim.sh(['samtools', 'view', '-b', '-o', 'allc.bam', 'allc.sam']); sim.sh(['samtools', 'index', 'allc.bam'])
r, vcf = run_macs(sim, 'all.bam', 'allc.bam', p3, ['--fermi', 'off'], out='all.vcf')
cases.append({'id': 'multi_chromosome_single_block_macs3_defect', 'kind': 'record', 'variants_macs3': len(data_lines(vcf).split('\n')) if data_lines(vcf) else 0,
              'variants_per_chromosome': sum(1 for p in parts for l in p.split('\n') if l)})

# ---- MD tags of samtools calmd
for k, (seed, kw) in enumerate([(41, dict(nchrom=1)), (42, dict(nchrom=2, softclip=0.3, hardclip=0.2, splice=0.1)), (43, dict(nchrom=1, errp=0.1, rl_choices=(25, 80)))]):
    rng = random.Random(seed); W = tempfile.mkdtemp(prefix='cvo_'); sim = Sim(rng, W)
    kw2 = dict(SMALL); kw2.update(kw)
    chroms, peaks, t, c = build_dataset(rng, control=False, **kw2)
    # a reference with lower case stretches and N / IUPAC letters (calmd writes the upper-cased reference base and never matches N)
    ref = {}
    for ch, s in chroms.items():
        s = list(s)
        for _ in range(8):
            p = rng.randrange(len(s)); s[p] = rng.choice('NRYacgt')
        ref[ch] = ''.join(s)
    raw = sam_text(ref, t)
    open(os.path.join(W, 'x.sam'), 'w').write(raw)
    sim.sh(['samtools', 'sort', '-o', 'x.bam', 'x.sam'])
    with open(os.path.join(W, 'x.fa'), 'w') as f:
        for ch, s in ref.items(): f.write(f'>{ch}\n{s}\n')
    sim.sh(['samtools', 'faidx', 'x.fa'])
    r = subprocess.run(['samtools', 'calmd', '-b', 'x.bam', 'x.fa'], cwd=W, capture_output=True)
    open(os.path.join(W, 'y.bam'), 'wb').write(r.stdout)
    plain = subprocess.run(['samtools', 'view', '-h', 'x.bam'], cwd=W, capture_output=True, text=True).stdout
    calmd = subprocess.run(['samtools', 'view', 'y.bam'], cwd=W, capture_output=True, text=True).stdout
    md = '\n'.join(l.split('\t')[0] + '\t' + [x for x in l.split('\t')[11:] if x.startswith('MD:Z:')][0] for l in calmd.split('\n') if l)
    addfile(f'md{k}.fa', open(os.path.join(W, 'x.fa')).read()); addfile(f'md{k}.sam', plain)
    cases.append({'id': f'md{k}', 'kind': 'md', 'reference': f'md{k}.fa', 'sam': f'md{k}.sam', 'md': md})

with gzip.open(OUT, 'wt') as o:
    for name, text in files.items():
        o.write(json.dumps({'file': name, 'text': text}) + '\n')
    for c in cases:
        o.write(json.dumps(c) + '\n')
print(len(files), 'files', len(cases), 'cases')
