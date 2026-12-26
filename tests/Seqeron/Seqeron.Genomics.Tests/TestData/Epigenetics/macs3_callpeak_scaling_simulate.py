# Oracle generator for macs3 callpeak --ratio (custom ChIP/control scaling) and --SPMR (signal per million reads in the -B tracks).
# Usage: python3 macs3_callpeak_scaling_simulate.py OUT.tsv.gz   (needs macs3 3.1.0 on PATH; runs `macs3 callpeak -B`, parses its outputs)
# The simulators are those of macs3_callpeak_modes_simulate.py (copied so that this file is self-contained).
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


def bdg(path):
    out = []
    for l in open(path):
        if l.startswith('track') or not l.strip(): continue
        out.append(','.join(l.rstrip('\n').split('\t')))
    return ';'.join(out) if out else '-'

def narrow(path):
    out = []
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 10: continue
        # chrom,start,end,absolute summit,score,fold enrichment,-log10 p,-log10 q
        out.append(','.join([f[0], f[1], f[2], str(int(f[1]) + int(f[9])), f[4], f[6], f[7], f[8]]))
    return ';'.join(out) if out else '-'

def spmr_round_trip(args, info, c):
    """macs3 bdgcmp -m ppois -S <depth in millions> on the --SPMR bedGraphs (MACS3's documented way to undo SPMR); '-' when not applicable."""
    if '--SPMR' not in args or '--down-sample' in args or c is None: return '-', '-'
    import numpy as np
    t1, c1 = int(info['t']), int(info['c'])
    toks = args.split()
    ratio = float(toks[toks.index('--ratio') + 1]) if '--ratio' in toks else 1.0
    large = '--scale-to' in toks and toks[toks.index('--scale-to') + 1] == 'large'
    tocontrol = (t1 <= c1) if large else (t1 > c1)
    eff = ratio if ratio != 1.0 else t1 / c1
    scaled_down = tocontrol and np.float32(1.0 / eff) != np.float32(1.0)   # treat_scaling_factor != 1 (float32)
    depth = (c1 if scaled_down else t1) / 1e6
    r = subprocess.run(['macs3', 'bdgcmp', '-t', 'o/x_treat_pileup.bdg', '-c', 'o/x_control_lambda.bdg', '-m', 'ppois', '-S', repr(depth), '--outdir', 'o', '--o-prefix', 'rt'], capture_output=True, text=True)
    if r.returncode: raise SystemExit(r.stderr[-2000:])
    return repr(depth), bdg('o/rt_ppois.bdg')

cases = []
def case(name, pe, args, sim, track=True, env=None):
    t, c = sim
    shutil.rmtree('o', ignore_errors=True); os.mkdir('o')
    bed('o/t.bed', t, pe)
    cmd = ['macs3', 'callpeak', '-t', 'o/t.bed', '-f', 'BEDPE' if pe else 'BED', '-n', 'x', '--outdir', 'o', '-B']
    if c is not None: bed('o/c.bed', c, pe); cmd += ['-c', 'o/c.bed']
    cmd += args.split()
    e = dict(os.environ); e['PYTHONHASHSEED'] = '0'; e.update(env or {})
    r = subprocess.run(cmd, capture_output=True, text=True, env=e)
    if r.returncode: raise SystemExit(name + r.stderr[-3000:])
    info = {}
    for l in open('o/x_peaks.xls'):
        if l.startswith('# d = '): info['d'] = l.split('=')[1].strip()
        if 'tags after filtering in treatment' in l or 'fragments after filtering in treatment' in l or 'total tags in treatment' in l or 'total fragments in treatment' in l: info['t'] = l.split(':')[1].strip()
        if 'tags after filtering in control' in l or 'fragments after filtering in control' in l or 'total tags in control' in l or 'total fragments in control' in l: info['c'] = l.split(':')[1].strip()
    kept = [m for m in re.findall(r'#3 (\d+) [Tt]ags from treatment are kept|#3 (\d+) [a-z]+s from control are kept', r.stderr)]
    ds = ';'.join(a or b for a, b in kept) if kept else '-'
    rt_depth, rt_bdg = spmr_round_trip(args, info, c)
    cases.append('\t'.join([name, args, str(int(pe)),
        ';'.join(f"{ch},{s},{e_},{int(rev)}" for ch, s, e_, rev in t),
        '-' if c is None else ';'.join(f"{ch},{s},{e_},{int(rev)}" for ch, s, e_, rev in c),
        f"d={info['d']};t={info['t']};c={info.get('c','0')};kept={ds}",
        narrow('o/x_peaks.narrowPeak'),
        bdg('o/x_treat_pileup.bdg') if track else '-', bdg('o/x_control_lambda.bdg') if track else '-', rt_depth, rt_bdg]))
    print(name, len(t), len(c or []), narrow('o/x_peaks.narrowPeak').count(';') + 1)

G = '-g 200000 --nomodel --extsize 147'
H = (10, 60)
def se(ctl, chroms=('chr1',), n_bg=400, npeaks=12): return simulate(False, npeaks, 60000, n_bg, list(chroms), ctl, height=H)
def pe(ctl, chroms=('chr1',), n_bg=500): return simulate(True, 12, 60000, n_bg, list(chroms), ctl, height=H)
# --ratio
case('ratio_se_baseline_1', False, f'{G} --ratio 1.0', se(0.6))
case('ratio_se_treat_larger_2', False, f'{G} --ratio 2', se(0.6, chroms=('chr1', 'chr2')))
case('ratio_se_treat_larger_half', False, f'{G} --ratio 0.5', se(0.6))
case('ratio_se_control_larger', False, f'{G} --ratio 1.7', se(2.0))
case('ratio_se_control_larger_small', False, f'{G} --ratio 0.3', se(2.0))
case('ratio_se_scale_large', False, f'{G} --scale-to large --ratio 3', se(0.6))
case('ratio_se_scale_large_ctl_larger', False, f'{G} --scale-to large --ratio 0.8', se(1.8))
case('ratio_se_nolambda', False, f'{G} --nolambda --ratio 2', se(0.6))
case('ratio_se_pvalue', False, f'{G} -p 0.001 --ratio 0.8', se(1.5))
case('ratio_se_slocal', False, f'{G} --slocal 500 --llocal 5000 --ratio 1.4', se(0.7))
case('ratio_se_downsample', False, f'{G} --down-sample --seed 7 --ratio 2', se(0.5, chroms=('chr1',), n_bg=900))
case('ratio_se_no_control', False, f'{G} --ratio 3', se(None))
case('ratio_se_float32_one', False, f'{G} --ratio 1.00000001', se(0.6))
case('ratio_pe_treat_larger', True, '-g 200000 --ratio 1.5', pe(0.5))
case('ratio_pe_control_larger', True, '-g 200000 --ratio 0.7', pe(1.8))
case('ratio_pe_no_control', True, '-g 200000 --ratio 2', pe(None))
# --SPMR
case('spmr_se_treat_larger', False, f'{G} --SPMR', se(0.6, chroms=('chr1', 'chr2')))
case('spmr_se_control_larger', False, f'{G} --SPMR', se(2.0))
case('spmr_se_scale_large', False, f'{G} --SPMR --scale-to large', se(0.6))
case('spmr_se_scale_large_ctl_larger', False, f'{G} --SPMR --scale-to large', se(1.8))
case('spmr_se_nolambda', False, f'{G} --SPMR --nolambda', se(0.6))
case('spmr_se_no_control', False, f'{G} --SPMR', se(None))
case('spmr_se_downsample_treat_larger', False, f'{G} --SPMR --down-sample --seed 11', se(0.5, chroms=('chr1',), n_bg=900))
case('spmr_se_downsample_ctl_larger', False, f'{G} --SPMR --down-sample --seed 5', se(2.0, chroms=('chr1',)))
case('spmr_se_pvalue', False, f'{G} --SPMR -p 0.001', se(1.5))
case('spmr_se_ratio', False, f'{G} --SPMR --ratio 2', se(0.6))
case('spmr_se_ratio_float32_one', False, f'{G} --SPMR --ratio 1.00000001', se(0.6))
case('spmr_se_shift', False, '-g 200000 --nomodel --extsize 147 --shift -30 --SPMR', se(0.6))
case('spmr_pe_treat_larger', True, '-g 200000 --SPMR', pe(0.5, chroms=('chr1', 'chr2')))
case('spmr_pe_control_larger', True, '-g 200000 --SPMR', pe(1.8))
case('spmr_pe_no_control', True, '-g 200000 --SPMR', pe(None))
case('spmr_pe_ratio', True, '-g 200000 --SPMR --ratio 1.5', pe(0.5))
head = ["#oracle: macs3 3.1.0 (PyPI) callpeak -B --ratio / --SPMR on simulated reads; generator macs3_callpeak_scaling_simulate.py (committed beside this file)",
        "#name\targs\tpaired\ttreatment(chrom,start,end,reverse;)\tcontrol\tinfo(d;tags;control tags;kept after down-sampling)\tnarrowPeak(chrom,start,end,summit,score,fold enrichment,-log10 p,-log10 q;)\ttreat_pileup.bdg(chrom,start,end,value;)\tcontrol_lambda.bdg\tSPMR depth in millions given to bdgcmp -S\tbdgcmp -m ppois -S depth of the two SPMR bedGraphs (round trip)"]
with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
    f.write(('\n'.join(head + cases) + '\n').encode())
