# Oracle generator for the MACS3 sibling sub-commands filterdup, randsample, predictd, pileup, bdgopt, cmbreps, bdgdiff (MACS3 3.1.0, PyPI).
# Usage: python3 macs3_commands_simulate.py OUT.jsonl.gz   (needs macs3 3.1.0 on PATH; run in an empty scratch directory)
# Every line of the output is one JSON object {id, cmd, args, in: {name: text}, out: {name: text}}: the input files, the command line and the
# files / numbers the command wrote.
#
# Notes on what the oracle does and does not fix:
#  * filterdup / randsample write the chromosomes in the iteration order of a Python `set` of bytes (hash-randomised); the lines are grouped by chromosome
#    and the groups ordered ordinally here (the order inside a chromosome is the program's). randsample (single-end) shuffles chromosome after chromosome
#    with one RandomState, so its chromosome order matters: the run is repeated with PYTHONHASHSEED = 0, 1, ... until the program itself walks the
#    chromosomes in ordinal order (the paired-end code uses sorted()).
#  * `macs3 bdgopt -m p2q` (3.1.0 BedGraph.py `p2q`) never increments the rank k (`# k += l` is commented out; 3.0.0-3.0.2 .pyx and MACS2 2.2.9.1 have it), so
#    its "q-values" are p - log10(N). The p2q oracle here is `macs3 bdgopt -m p2q` of MACS3 3.0.2 (compiled from the PyPI sdist, PYTHONPATH=$MACS3_302), whose
#    BedGraph.pyx increments the rank; the 3.1.0 output is stored as `macs3_3_1_0_out` for the record.
import random, subprocess, os, shutil, gzip, sys, json, re, tempfile, hashlib

rng = random.Random(20261227)
OUT = sys.argv[1]
W = tempfile.mkdtemp(prefix='macs3cmd_')
cases = []

def sh(args, env=None, check=True):
    e = dict(os.environ); e.update(env or {})
    r = subprocess.run(args, cwd=W, capture_output=True, text=True, env=e)
    if check and r.returncode != 0:
        raise RuntimeError(' '.join(args) + '\n' + r.stderr)
    return r

def write(name, text):
    with open(os.path.join(W, name), 'w') as f: f.write(text)

def read(name):
    with open(os.path.join(W, name)) as f: return f.read()

# ---------------------------------------------------------------- simulated reads
def se_reads(n_bg, peaks, L, chrom, frag, dup=0.25, lo=30, hi=40):
    r = []
    def add(five, rev):
        n = rng.randint(lo, hi)
        s = max(0, five - n) if rev else five
        r.append((chrom, s, s + n, rev))
    for _ in range(n_bg): add(rng.randrange(0, L), rng.random() < 0.5)
    for (c, h) in peaks:
        for _ in range(h):
            mid = int(rng.gauss(c, 40)); rev = rng.random() < 0.5
            add(max(0, mid + frag // 2 if rev else mid - frag // 2), rev)
    for _ in range(int(len(r) * dup)): r.append(rng.choice(r))
    for _ in range(4): add(rng.randrange(0, 60), rng.random() < 0.5)      # reads at the very start of the chromosome
    rng.shuffle(r); return r

def pe_reads(n_bg, peaks, L, chrom, dup=0.25):
    r = []
    def add(mid, ln):
        s = max(0, mid - ln // 2); r.append((chrom, s, s + ln))
    for _ in range(n_bg): add(rng.randrange(0, L), rng.randint(80, 300))
    for (c, h) in peaks:
        for _ in range(h): add(int(rng.gauss(c, 60)), rng.randint(100, 260))
    for _ in range(int(len(r) * dup)): r.append(rng.choice(r))
    rng.shuffle(r); return r

def sim_se(chroms, L, n_bg, npeaks=5, frag=150, dup=0.25, peak_reads=(15, 70)):
    out = []
    for ch in chroms:
        peaks = [(int((i + 0.5) * L / npeaks) + rng.randint(-200, 200), rng.randint(*peak_reads)) for i in range(npeaks)]
        out += se_reads(n_bg, peaks, L, ch, frag, dup)
    rng.shuffle(out); return out

def sim_pe(chroms, L, n_bg, npeaks=5, dup=0.25):
    out = []
    for ch in chroms:
        peaks = [(int((i + 0.5) * L / npeaks) + rng.randint(-200, 200), rng.randint(15, 70)) for i in range(npeaks)]
        out += pe_reads(n_bg, peaks, L, ch, dup)
    rng.shuffle(out); return out

def bed_se(reads):
    return ''.join(f"{c}\t{s}\t{e}\tr{i}\t0\t{'-' if rev else '+'}\n" for i, (c, s, e, rev) in enumerate(reads))

def bed_pe(frags):
    return ''.join(f"{c}\t{s}\t{e}\n" for (c, s, e) in frags)

def group_by_chrom(text, ncol=None):
    # lines grouped by chromosome (first column), groups ordered ordinally, lines inside a group in the program's order
    groups = {}
    for line in text.splitlines():
        if not line or line.startswith('track'): continue
        groups.setdefault(line.split('\t')[0], []).append(line)
    return ''.join(l + '\n' for k in sorted(groups) for l in groups[k])

def chrom_order(text):
    seen = []
    for line in text.splitlines():
        c = line.split('\t')[0]
        if c not in seen: seen.append(c)
    return seen

files = {}
def add(id, cmd, args, inputs, outputs):
    # input files are stored once, by content hash: {"file": hash, "text": ...} lines come first, a case refers to them as in: {name: hash}
    refs = {}
    for name, text in inputs.items():
        h = hashlib.sha1(text.encode()).hexdigest()[:16]
        files[h] = text; refs[name] = h
    cases.append({'id': id, 'cmd': cmd, 'args': args, 'in': refs, 'out': outputs})

# ---------------------------------------------------------------- filterdup
se1 = bed_se(sim_se(['chr1', 'chr2', 'chrX'], 20000, 450))
pe1 = bed_pe(sim_pe(['chr1', 'chr2', 'chrX'], 20000, 450))
for name, extra in [('keep1', ['--keep-dup', '1']), ('keep2', ['--keep-dup', '2']), ('keep3', ['--keep-dup', '3']), ('all', ['--keep-dup', 'all']),
                    ('auto_g20000', ['--keep-dup', 'auto', '-g', '20000']), ('auto_g5000', ['--keep-dup', 'auto', '-g', '5000']),
                    ('auto_p1e-3', ['--keep-dup', 'auto', '-g', '8000', '-p', '1e-3']), ('auto_p1e-8', ['--keep-dup', 'auto', '-g', '3000', '-p', '1e-8']),
                    ('keep1_tsize45', ['--keep-dup', '1', '-s', '45']), ('keep0', ['--keep-dup', '0'])]:
    write('in.bed', se1)
    r = sh(['macs3', 'filterdup', '-i', 'in.bed', '-f', 'BED', '-o', 'out.bed', '--verbose', '2'] + extra)
    m = re.search(r'tag size = (\d+)', r.stderr)
    outputs = {'out': group_by_chrom(read('out.bed')), 'tagsize': m.group(1)}
    if '-p' in extra:
        # filterdup_cmd.py calls cal_max_dup_tags(options.gsize, t0) without options.pvalue: MACS3 3.1.0 ignores -p (the run above is the default-p result).
        # The documented behaviour (smallest x with P(X <= x) > 1 - p, X ~ Binomial(tags, 1/g); scipy) is checked through `--keep-dup <that x>`.
        from scipy.stats import binom
        total = int(re.search(r'total tags in alignment file: (\d+)', r.stderr).group(1))
        pv = float(extra[extra.index('-p') + 1]); g = float(extra[extra.index('-g') + 1])
        x = int(binom.ppf(1 - pv, total, 1.0 / g))
        r2 = sh(['macs3', 'filterdup', '-i', 'in.bed', '-f', 'BED', '-o', 'out2.bed', '--keep-dup', str(x)])
        outputs = {'out': group_by_chrom(read('out2.bed')), 'tagsize': m.group(1), 'macs3_ignores_p_out': group_by_chrom(read('out.bed')), 'max': str(x)}
    add(f'filterdup_se_{name}', 'filterdup', ' '.join(extra), {'in': se1}, outputs)
    write('in.bed', pe1)
    r = sh(['macs3', 'filterdup', '-i', 'in.bed', '-f', 'BEDPE', '-o', 'out.bed', '--verbose', '2'] + extra)
    outputs = {'out': group_by_chrom(read('out.bed'))}
    if '-p' in extra:   # -p is ignored by 3.1.0 (see above)
        from scipy.stats import binom
        total = int(re.search(r'total fragments/pairs in alignment file: (\d+)', r.stderr).group(1))
        pv = float(extra[extra.index('-p') + 1]); g = float(extra[extra.index('-g') + 1])
        x = int(binom.ppf(1 - pv, total, 1.0 / g))
        sh(['macs3', 'filterdup', '-i', 'in.bed', '-f', 'BEDPE', '-o', 'out2.bed', '--keep-dup', str(x)])
        outputs = {'out': group_by_chrom(read('out2.bed')), 'macs3_ignores_p_out': group_by_chrom(read('out.bed')), 'max': str(x)}
    add(f'filterdup_pe_{name}', 'filterdup', ' '.join(extra) + ' -f BEDPE', {'in': pe1}, outputs)

# ---------------------------------------------------------------- randsample
se2 = bed_se(sim_se(['chr1', 'chr2', 'chr3'], 20000, 500, dup=0.1))
se_one = bed_se(sim_se(['chr1'], 20000, 800, dup=0.1))
pe2 = bed_pe(sim_pe(['chr1', 'chr2', 'chr3'], 20000, 500, dup=0.1))
def randsample_se(id, text, extra):
    write('in.bed', text)
    for hs in range(0, 400):
        sh(['macs3', 'randsample', '-i', 'in.bed', '-f', 'BED', '-o', 'out.bed', '--verbose', '2'] + extra, env={'PYTHONHASHSEED': str(hs)})
        o = read('out.bed')
        if chrom_order(o) == sorted(chrom_order(o)):
            add(id, 'randsample', ' '.join(extra), {'in': text}, {'out': o}); return
    raise RuntimeError('no hash seed with ordinal chromosome order for ' + id)
for name, extra in [('p30_seed7', ['-p', '30', '--seed', '7']), ('n500_seed11', ['-n', '500', '--seed', '11']), ('p100_seed1', ['-p', '100', '--seed', '1']),
                    ('p5_seed0', ['-p', '5', '--seed', '0']), ('p66.6_seed123456', ['-p', '66.6', '--seed', '123456']), ('n1_seed3', ['-n', '1', '--seed', '3'])]:
    randsample_se(f'randsample_se_{name}', se2, extra)
for name, extra in [('p40_seed5', ['-p', '40', '--seed', '5']), ('n77_seed9', ['-n', '77', '--seed', '9'])]:
    randsample_se(f'randsample_se1chrom_{name}', se_one, extra)
for name, extra in [('p40_seed3', ['-p', '40', '--seed', '3']), ('n300_seed5', ['-n', '300', '--seed', '5']), ('p100_seed2', ['-p', '100', '--seed', '2'])]:
    write('in.bed', pe2)
    sh(['macs3', 'randsample', '-i', 'in.bed', '-f', 'BEDPE', '-o', 'out.bed', '--verbose', '2'] + extra)
    add(f'randsample_pe_{name}', 'randsample', ' '.join(extra) + ' -f BEDPE', {'in': pe2}, {'out': group_by_chrom(read('out.bed'))})

# ---------------------------------------------------------------- predictd
def predictd(id, text, extra, fmt='BED'):
    write('in.bed', text)
    r = sh(['macs3', 'predictd', '-i', 'in.bed', '-f', fmt, '--verbose', '2', '--rfile', 'pd'] + extra, check=False)
    err = r.stderr
    out = {}
    m = re.search(r'predicted fragment length is (\d+) bps', err)
    if m: out['d'] = m.group(1)
    m = re.search(r'alternative fragment length\(s\) may be ([\d,\-]*) bps', err)
    if m: out['alternatives'] = m.group(1)
    m = re.search(r'tag size = (\d+)', err)
    if m: out['tagsize'] = m.group(1)
    m = re.search(r'Average insertion length of all pairs is (\d+) bps', err)
    if m: out['average'] = m.group(1)
    m = re.search(r'Total number of paired peaks: (\d+)', err)
    if m: out['pairs'] = m.group(1)
    if 'Can\'t find enough pairs' in err or 'needs at least 100' in err: out['failed'] = 'notenoughpairs'
    add(id, 'predictd', ' '.join(extra) + f' -f {fmt}', {'in': text}, out)
    return out
big = bed_se(sim_se(['chr1', 'chr2', 'chr3'], 500000, 2000, npeaks=50, dup=0.0, peak_reads=(150, 230)))
for name, extra in [('default_g1500000', ['-g', '1500000']), ('g1000000_m3_30', ['-g', '1000000', '-m', '3', '30']), ('bw200', ['-g', '1500000', '--bw', '200']),
                    ('dmin60', ['-g', '1500000', '--d-min', '60']), ('tsize30', ['-g', '1500000', '-s', '30']), ('m10_50', ['-g', '1500000', '-m', '10', '50']),
                    ('bw500_g3000000', ['-g', '3000000', '--bw', '500']), ('dmin200', ['-g', '1500000', '--d-min', '200'])]:
    predictd(f'predictd_se_{name}', big, extra)
predictd('predictd_se_notenough', se1, ['-g', '2913022398'])
pe_big = bed_pe(sim_pe(['chr1', 'chr2'], 20000, 300))
predictd('predictd_pe', pe_big, [], fmt='BEDPE')

# ---------------------------------------------------------------- pileup
se_edge = bed_se(sim_se(['chrB', 'chrA', 'chrC'], 5000, 200, npeaks=3))
pe_edge = bed_pe(sim_pe(['chrB', 'chrA'], 5000, 200, npeaks=3))
for name, text, extra, fmt in [('ext200', se_edge, ['--extsize', '200'], 'BED'), ('ext50', se_edge, ['--extsize', '50'], 'BED'), ('default', se_edge, [], 'BED'),
                               ('both_ext151', se_edge, ['-B', '--extsize', '151'], 'BED'), ('both_ext100', se_edge, ['-B', '--extsize', '100'], 'BED'),
                               ('ext1', se_edge, ['--extsize', '1'], 'BED'), ('pe', pe_edge, [], 'BEDPE'), ('both_ext1', se_edge, ['-B', '--extsize', '1'], 'BED')]:
    write('in.bed', text)
    sh(['macs3', 'pileup', '-i', 'in.bed', '-f', fmt, '-o', 'out.bdg'] + extra)
    add(f'pileup_{name}', 'pileup', ' '.join(extra) + f' -f {fmt}', {'in': text}, {'out': read('out.bdg')})

# ---------------------------------------------------------------- bedGraph inputs from callpeak -B
def callpeak_bdg(prefix, treat, ctrl):
    write(prefix + '_t.bed', treat); write(prefix + '_c.bed', ctrl)
    sh(['macs3', 'callpeak', '-t', prefix + '_t.bed', '-c', prefix + '_c.bed', '-f', 'BED', '--nomodel', '--extsize', '150', '-g', '200000', '-B', '-n', prefix, '--verbose', '0'])
    return read(prefix + '_treat_pileup.bdg'), read(prefix + '_control_lambda.bdg')

def cond(chroms, L, peak_specs, n_bg, ctrl_bg):
    t = []; c = []
    for ch in chroms:
        t += se_reads(n_bg, peak_specs[ch], L, ch, 150, dup=0.0)
        c += se_reads(ctrl_bg, [(p, max(2, h // 10)) for p, h in peak_specs[ch][::2]], L, ch, 150, dup=0.0)
    rng.shuffle(t); rng.shuffle(c); return bed_se(t), bed_se(c)

chroms = ['chr1', 'chr2']; L = 12000
base_peaks = {ch: [(int((i + 0.5) * L / 8) + rng.randint(-150, 150), rng.randint(30, 90)) for i in range(8)] for ch in chroms}
def variant(peaks, change):
    out = {}
    for ch, ps in peaks.items():
        out[ch] = []
        for i, (p, h) in enumerate(ps):
            k = (i + (1 if ch == 'chr2' else 0)) % 4
            if k == 0 and change: out[ch].append((p, h * 3))            # stronger in condition 2
            elif k == 1 and change: out[ch].append((p, max(3, h // 8)))  # weaker in condition 2
            elif k == 2 and change: out[ch].append((p + 900, h))        # shifted
            else: out[ch].append((p, h))
    return out
t1, c1 = cond(chroms, L, base_peaks, 400, 300)
t2, c2 = cond(chroms, L, variant(base_peaks, True), 500, 400)
cond1_t, cond1_c = callpeak_bdg('cond1', t1, c1)
cond2_t, cond2_c = callpeak_bdg('cond2', t2, c2)

# ---------------------------------------------------------------- bdgdiff
for name, extra in [('default', []), ('c2_l100_g50', ['-C', '2', '-l', '100', '-g', '50']), ('depth1_2', ['--d1', '1', '--d2', '2']), ('depth3_1', ['--d1', '3', '--d2', '1']),
                    ('c5_l300_g150', ['-C', '5', '-l', '300', '-g', '150']), ('c1_l60_g20', ['-C', '1', '-l', '60', '-g', '20']), ('depth_equal', ['--d1', '5', '--d2', '5']),
                    ('c3_l100_g50', ['-C', '3', '-l', '100', '-g', '50']), ('c1_l60_g20_d1_2', ['-C', '1', '-l', '60', '-g', '20', '--d1', '1', '--d2', '2']),
                    ('c2_l100_g50_d3_1', ['-C', '2', '-l', '100', '-g', '50', '--d1', '3', '--d2', '1']), ('c0.5_l40_g39', ['-C', '0.5', '-l', '40', '-g', '39']),
                    ('c1.5_l300_g250', ['-C', '1.5', '-l', '300', '-g', '250'])]:
    for fn, tx in [('t1.bdg', cond1_t), ('c1.bdg', cond1_c), ('t2.bdg', cond2_t), ('c2.bdg', cond2_c)]: write(fn, tx)
    sh(['macs3', 'bdgdiff', '--t1', 't1.bdg', '--c1', 'c1.bdg', '--t2', 't2.bdg', '--c2', 'c2.bdg', '--o-prefix', 'diff', '--verbose', '0'] + extra)
    cutoff = extra[extra.index('-C') + 1] if '-C' in extra else '3'
    c = f'{float(cutoff):.1f}'
    out = {k: ''.join(l + '\n' for l in read(f'diff_c{c}_{k}.bed').splitlines() if not l.startswith('track')) for k in ['cond1', 'cond2', 'common']}
    add(f'bdgdiff_{name}', 'bdgdiff', ' '.join(extra), {'t1': cond1_t, 'c1': cond1_c, 't2': cond2_t, 'c2': cond2_c}, out)

# ---------------------------------------------------------------- bdgopt
# input bedGraphs: raw pileup, a ppois score track, a hand-made track with a gap, a first row not starting at 0, equal neighbours and a second chromosome
write('p.bdg', cond1_t); write('l.bdg', cond1_c)
sh(['macs3', 'bdgcmp', '-t', 'p.bdg', '-c', 'l.bdg', '-m', 'ppois', '-o', 'ppois1.bdg', '--verbose', '0'])
ppois1 = read('ppois1.bdg')
write('p.bdg', cond2_t); write('l.bdg', cond2_c)
sh(['macs3', 'bdgcmp', '-t', 'p.bdg', '-c', 'l.bdg', '-m', 'ppois', '-o', 'ppois2.bdg', '--verbose', '0'])
ppois2 = read('ppois2.bdg')
write('p.bdg', cond1_t); write('l.bdg', cond1_c)
sh(['macs3', 'bdgcmp', '-t', 'p.bdg', '-c', 'l.bdg', '-m', 'ppois', '-p', '0.5', '-o', 'ppois3.bdg', '--verbose', '0'])
ppois3 = read('ppois3.bdg')
odd = ("track type=bedGraph name=\"x\"\n# comment\nchrB\t10\t50\t1.5\nchrB\t50\t80\t1.5\nchrB\t80\t120\t-2.25\nchrB\t130\t200\t0.00001\nchrB\t200\t260\t7\n"
       "chrA\t0\t30\t0\nchrA\t30\t90\t3.14159\nchrA\t90\t150\t3.14159\nchrA\t150\t152\t100000.123456\n")
for name, text in [('ppois', ppois1), ('pileup', cond1_t), ('odd', odd)]:
    for method, param in [('multiply', '2.5'), ('multiply', '0.1'), ('multiply', '-1'), ('add', '3.3'), ('add', '-1.5'), ('max', '2'), ('min', '2'), ('max', '0'), ('min', '-1.0')]:
        write('in.bdg', text)
        sh(['macs3', 'bdgopt', '-i', 'in.bdg', '-m', method, '-p', param, '-o', 'out.bdg', '--verbose', '0'])
        out = ''.join(l + '\n' for l in read('out.bdg').splitlines() if not l.startswith('track'))
        add(f'bdgopt_{name}_{method}_{param}', 'bdgopt', f'-m {method} -p {param}', {'in': text}, {'out': out})

# p2q: MACS3 3.1.0 (rank never incremented) and MACS3 3.0.2 (rank incremented; compiled from the PyPI sdist, PYTHONPATH=$MACS3_302)
M302 = os.environ['MACS3_302']  # a Python 3.12 venv with numpy<2 and macs3==3.0.2 built from the PyPI sdist (3.0.2 needs numpy 1.x)
strip = lambda t: ''.join(l + '\n' for l in t.splitlines() if not l.startswith('track'))
assert '3.0.2' in sh([M302 + '/bin/macs3', '--version']).stdout + sh([M302 + '/bin/macs3', '--version']).stderr
for name, text in [('ppois1', ppois1), ('ppois2', ppois2), ('ppois3', ppois3)]:
    write('in.bdg', text)
    sh(['macs3', 'bdgopt', '-i', 'in.bdg', '-m', 'p2q', '-o', 'out_3_1_0.bdg', '--verbose', '0'])
    sh([M302 + '/bin/macs3', 'bdgopt', '-i', 'in.bdg', '-m', 'p2q', '-o', 'out_3_0_2.bdg', '--verbose', '0'])
    add(f'bdgopt_p2q_{name}', 'bdgopt', '-m p2q', {'in': text}, {'out': strip(read('out_3_0_2.bdg')), 'macs3_3_1_0_out': strip(read('out_3_1_0.bdg'))})

# ---------------------------------------------------------------- cmbreps
def cmb(id, texts, method):
    names = []
    for i, t in enumerate(texts):
        write(f'rep{i}.bdg', t); names.append(f'rep{i}.bdg')
    sh(['macs3', 'cmbreps', '-i'] + names + ['-m', method, '-o', 'cmb.bdg', '--verbose', '0'])
    out = ''.join(l + '\n' for l in read('cmb.bdg').splitlines() if not l.startswith('track'))
    add(id, 'cmbreps', f'-m {method} ({len(texts)} files)', {f'rep{i}': t for i, t in enumerate(texts)}, {'out': out})
for method in ['fisher', 'max', 'mean']:
    cmb(f'cmbreps_{method}_2', [ppois1, ppois2], method)
    cmb(f'cmbreps_{method}_3', [ppois1, ppois2, ppois3], method)
    cmb(f'cmbreps_{method}_odd', [odd, ppois1.replace('chr1', 'chrA')], method)
cmb('cmbreps_fisher_4', [ppois1, ppois2, ppois3, ppois1], 'fisher')
cmb('cmbreps_max_pileup', [cond1_t, cond2_t, cond1_c], 'max')

with gzip.open(OUT, 'wt') as f:
    for h, text in files.items(): f.write(json.dumps({'file': h, 'text': text}, separators=(',', ':')) + '\n')
    for c in cases: f.write(json.dumps(c, separators=(',', ':')) + '\n')
shutil.rmtree(W)
print(len(cases), 'cases')
