# Oracle generator for macs3 callpeak --call-summits / --broad / --cutoff-analysis / --down-sample on simulated reads.
# Usage: python3 gen_modes.py OUT.tsv.gz   (needs macs3 3.1.0 on PATH; runs `macs3 callpeak`, parses its text outputs)
import random, subprocess, os, shutil, gzip, sys, re
rng = random.Random(20261224)

def add_read(r, chrom, five, rev, rl):
    s = five - rl if rev else five
    if s < 0: s = 0
    r.append((chrom, s, s + rl, rev))

def se_reads(n_bg, peaks, L, chrom, rl, frag, dup=0.05, width=40, sub=None):
    r = []
    for _ in range(n_bg): add_read(r, chrom, rng.randrange(0, L), rng.random() < 0.5, rl)
    for (c, h) in peaks:
        centres = [c] if not sub else [c + o for o in sub]
        for ctr in centres:
            for _ in range(h):
                mid = int(rng.gauss(ctr, width)); rev = rng.random() < 0.5
                add_read(r, chrom, mid + frag // 2 if rev else mid - frag // 2, rev, rl)
    for _ in range(int(len(r) * dup)): r.append(rng.choice(r))
    rng.shuffle(r); return r

def pe_reads(n_bg, peaks, L, chrom, dup=0.05, sub=None, width=50):
    r = []
    for _ in range(n_bg):
        s = rng.randrange(0, L); r.append((chrom, s, s + rng.randint(80, 260), False))
    for (c, h) in peaks:
        centres = [c] if not sub else [c + o for o in sub]
        for ctr in centres:
            for _ in range(h):
                f = rng.randint(90, 230); m = int(rng.gauss(ctr, width)); s = max(0, m - f // 2); r.append((chrom, s, s + f, False))
    for _ in range(int(len(r) * dup)): r.append(rng.choice(r))
    rng.shuffle(r); return r

def simulate(pe, npeaks, L, n_bg, chroms, control, height=(5, 80), rl=36, frag=150, sub=None, width=40):
    t = []; c = []
    for ch in chroms:
        peaks = [(int((i + 0.5) * L / npeaks) + rng.randint(-200, 200), rng.randint(*height)) for i in range(npeaks)]
        if pe: t += pe_reads(n_bg, peaks, L, ch, sub=sub, width=width + 10)
        else: t += se_reads(n_bg, peaks, L, ch, rl, frag, sub=sub, width=width)
        if control:
            cp = [(p, max(1, h // 6)) for p, h in peaks[::2]] + [(rng.randrange(0, L), rng.randint(5, 40)) for _ in range(3)]
            nb = int(n_bg * control)
            c += pe_reads(nb, cp, L, ch) if pe else se_reads(nb, cp, L, ch, rl, frag)
    return t, (c if control else None)

def bed(path, reads, pe):
    with open(path, 'w') as f:
        for ch, s, e, rev in reads:
            f.write(f"{ch}\t{s}\t{e}\n" if pe else f"{ch}\t{s}\t{e}\t.\t0\t{'-' if rev else '+'}\n")

def lines(path, sep=','):
    if not os.path.exists(path): return '-'
    out = []
    for l in open(path):
        if l.startswith('track') or not l.strip(): continue
        out.append(sep.join(l.rstrip('\n').split('\t')))
    return ';'.join(out) if out else '-'

cases = []
def case(name, pe, args, sim, env=None):
    t, c = sim
    shutil.rmtree('o', ignore_errors=True); os.mkdir('o')
    bed('o/t.bed', t, pe)
    cmd = ['macs3', 'callpeak', '-t', 'o/t.bed', '-f', 'BEDPE' if pe else 'BED', '-n', 'x', '--outdir', 'o']
    if c is not None: bed('o/c.bed', c, pe); cmd += ['-c', 'o/c.bed']
    cmd += args.split()
    e = dict(os.environ); e.update(env or {})
    r = subprocess.run(cmd, capture_output=True, text=True, env=e)
    if r.returncode: raise SystemExit(name + r.stderr[-3000:])
    info = {}
    for l in open('o/x_peaks.xls'):
        if l.startswith('# d = '): info['d'] = l.split('=')[1].strip()
        if 'tags after filtering in treatment' in l or 'fragments after filtering in treatment' in l or 'total tags in treatment' in l or 'total fragments in treatment' in l: info['t'] = l.split(':')[1].strip()
        if 'tags after filtering in control' in l or 'fragments after filtering in control' in l or 'total tags in control' in l or 'total fragments in control' in l: info['c'] = l.split(':')[1].strip()
    kept = re.findall(r'(\d+) (?:Tags|fragments|Fragments) from (?:treatment|control)? ?(?:are )?kept', r.stderr)
    kept = [m for m in re.findall(r'#3 (\d+) [Tt]ags from treatment are kept|#3 (\d+) [a-z]+s from control are kept', r.stderr)]
    ds = ';'.join(a or b for a, b in kept) if kept else '-'
    cases.append('\t'.join([name, args, str(int(pe)), '-' if False else ';'.join(f"{ch},{s},{e_},{int(rev)}" for ch, s, e_, rev in t),
        '-' if c is None else ';'.join(f"{ch},{s},{e_},{int(rev)}" for ch, s, e_, rev in c),
        f"d={info['d']};t={info['t']};c={info.get('c','0')};kept={ds}",
        lines('o/x_peaks.narrowPeak'), lines('o/x_peaks.broadPeak'), lines('o/x_peaks.gappedPeak', '|'),
        lines('o/x_cutoff_analysis.txt') if os.path.exists('o/x_cutoff_analysis.txt') else '-']))
    print(name, len(t), len(c or []), lines('o/x_peaks.narrowPeak').count(';') + 1, lines('o/x_peaks.broadPeak').count(';') + 1, ds)

G = '-g 200000'
SUB = [-150, 0, 160]
# --call-summits
case('cs_se_control', False, f'{G} --nomodel --extsize 147 --call-summits', simulate(False, 12, 60000, 400, ['chr1', 'chr2'], 1.0, sub=SUB, height=(10, 40)))
case('cs_se_nocontrol', False, f'{G} --nomodel --extsize 180 --call-summits', simulate(False, 12, 80000, 700, ['chr1', 'chr2'], None, sub=SUB, height=(10, 40)))
case('cs_se_pvalue', False, f'{G} --nomodel --extsize 150 --call-summits -p 0.001', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=[-200, -40, 90, 240], height=(8, 30), width=25))
case('cs_se_minlen', False, f'{G} --nomodel --extsize 120 --call-summits --min-length 60 --max-gap 30', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=[-100, 0, 100], height=(10, 40), width=20))
case('cs_se_fe', False, f'{G} --nomodel --extsize 150 --call-summits --fe-cutoff 3', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=SUB, height=(10, 40)))
case('cs_se_nolambda', False, f'{G} --nomodel --extsize 150 --call-summits --nolambda', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=SUB, height=(10, 40)))
case('cs_se_plain', False, f'{G} --nomodel --extsize 150 --call-summits', simulate(False, 14, 60000, 600, ['chr1'], 1.0, height=(10, 80)))
case('cs_se_model', False, '-g 1000000 -m 2 80 --call-summits', simulate(False, 170, 500000, 3000, ['chr1'], 1.0, height=(20, 60), frag=180))
case('cs_pe_control', True, f'{G} --call-summits', simulate(True, 12, 60000, 500, ['chr1', 'chr2'], 1.0, sub=SUB, height=(10, 40)))
case('cs_pe_nocontrol', True, f'{G} --call-summits --min-length 80', simulate(True, 12, 60000, 700, ['chr1'], None, sub=[-120, 100], height=(10, 40)))
# --broad
case('br_se_control', False, f'{G} --nomodel --extsize 147 --broad', simulate(False, 12, 60000, 400, ['chr1', 'chr2'], 1.0, sub=SUB, height=(10, 40)))
case('br_se_nocontrol', False, f'{G} --nomodel --extsize 180 --broad --broad-cutoff 0.2', simulate(False, 12, 80000, 700, ['chr1', 'chr2'], None, sub=SUB, height=(10, 40)))
case('br_se_pvalue', False, f'{G} --nomodel --extsize 150 --broad -p 0.0001 --broad-cutoff 0.01', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=[-200, 0, 220, 450], height=(8, 30), width=30))
case('br_se_gap', False, f'{G} --nomodel --extsize 150 --broad --max-gap 15 --min-length 250 --broad-cutoff 0.3', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=SUB, height=(10, 40)))
case('br_se_fe', False, f'{G} --nomodel --extsize 150 --broad --fe-cutoff 2.5 -q 0.1', simulate(False, 10, 60000, 500, ['chr1'], 1.0, sub=SUB, height=(10, 40)))
case('br_pe_control', True, f'{G} --broad', simulate(True, 12, 60000, 500, ['chr1', 'chr2'], 1.0, sub=SUB, height=(10, 40)))
case('br_pe_nocontrol', True, f'{G} --broad --broad-cutoff 0.5', simulate(True, 12, 60000, 700, ['chr1'], None, sub=[-150, 150], height=(10, 40)))
# --cutoff-analysis
case('ca_se_control', False, f'{G} --nomodel --extsize 147 --cutoff-analysis', simulate(False, 12, 60000, 400, ['chr1', 'chr2'], 1.0, sub=SUB, height=(10, 40)))
case('ca_se_nocontrol', False, f'{G} --nomodel --extsize 180 --cutoff-analysis --min-length 100 --max-gap 40', simulate(False, 12, 80000, 700, ['chr1', 'chr2'], None, height=(10, 80)))
case('ca_pe_control', True, f'{G} --cutoff-analysis', simulate(True, 12, 60000, 500, ['chr1', 'chr2'], 1.0, height=(10, 80)))
case('ca_se_broad', False, f'{G} --nomodel --extsize 147 --broad --cutoff-analysis', simulate(False, 12, 60000, 400, ['chr1'], 1.0, sub=SUB, height=(10, 40)))
# --down-sample (seeded)
case('ds_se_treat_larger', False, f'{G} --nomodel --extsize 147 --down-sample --seed 7', simulate(False, 12, 60000, 900, ['chr1'], 0.5, height=(10, 80)))
case('ds_se_control_larger', False, f'{G} --nomodel --extsize 147 --down-sample --seed 11', simulate(False, 12, 60000, 400, ['chr1'], 2.0, height=(10, 80)))
case('ds_se_two_chrom', False, f'{G} --nomodel --extsize 147 --down-sample --seed 3', simulate(False, 10, 60000, 700, ['chr1', 'chr2'], 0.6, height=(10, 80)), env={'PYTHONHASHSEED': '0'})
case('ds_pe_treat_larger', True, f'{G} --down-sample --seed 5', simulate(True, 12, 60000, 900, ['chr1', 'chr2'], 0.5, height=(10, 80)))
case('ds_pe_control_larger', True, f'{G} --down-sample --seed 9', simulate(True, 12, 60000, 400, ['chr1'], 2.0, height=(10, 80)))
case('ds_pe_control_padded', True, f'{G} --down-sample --seed 13', simulate(True, 12, 60000, 900, ['chr1'], 0.7, height=(10, 80)))
head = ["#oracle: macs3 3.1.0 (PyPI) callpeak (--call-summits, --broad, --cutoff-analysis, --down-sample --seed) on simulated reads; generator gen_modes.py (committed beside this file)",
        "#name\targs\tpaired\ttreatment(chrom,start,end,reverse;)\tcontrol\tinfo(d;tags;control tags;kept after down-sampling)\tnarrowPeak(chrom,start,end,name,score,.,fc,pscore,qscore,summit-offset;)\tbroadPeak(chrom,start,end,name,score,.,fc,pscore,qscore;)\tgappedPeak(BED12+3, fields joined by |, lines by ;)\tcutoff_analysis(pscore,qscore,npeaks,lpeaks,avelpeak;)"]
with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
    f.write(('\n'.join(head + cases) + '\n').encode())
