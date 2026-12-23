# Oracle generator for `macs3 callpeak -f BED | BEDPE | SAM` (input text and the peaks MACS3 3.1.0 calls from it).
# Usage: python3 gen_parsers.py OUT.tsv.gz  (needs macs3 3.1.0 on PATH)
import random, subprocess, os, shutil, gzip, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
rng = random.Random(20261225)

def se_reads(n_bg, peaks, L, chrom, rl, frag, dup=0.05):
    r = []
    def add(five, rev):
        s = five - rl if rev else five
        if s < 0: s = 0
        r.append((chrom, s, s + rl, rev))
    for _ in range(n_bg): add(rng.randrange(0, L), rng.random() < 0.5)
    for (c, h) in peaks:
        for _ in range(h):
            mid = int(rng.gauss(c, 40)); rev = rng.random() < 0.5
            add(mid + frag // 2 if rev else mid - frag // 2, rev)
    for _ in range(int(len(r) * dup)): r.append(rng.choice(r))
    rng.shuffle(r); return r

def sim(chroms, npeaks, L, n_bg, ctrl_ratio):
    t, c = [], []
    for ch in chroms:
        peaks = [(int((i + 0.5) * L / npeaks) + rng.randint(-200, 200), rng.randint(10, 60)) for i in range(npeaks)]
        t += se_reads(n_bg, peaks, L, ch, 36, 150)
        if ctrl_ratio:
            cp = [(p, max(1, h // 6)) for p, h in peaks[::2]]
            c += se_reads(int(n_bg * ctrl_ratio), cp, L, ch, 36, 150)
    return t, c

def esc(s): return s.replace('\\', '\\\\').replace('\t', '\\t').replace('\n', '\\n')

def bed_text(reads, strand=True, header=True):
    out = ["track name=reads description=\"x\"", "browser position chr1:1-100", "# comment"] if header else []
    for ch, s, e, rev in reads:
        out.append(f"{ch}\t{s}\t{e}\tr\t0\t{'-' if rev else '+'}" if strand else f"{ch}\t{s}\t{e}")
    return '\n'.join(out) + '\n'

def bedpe_text(reads):
    out = ["# fragments", "track name=f"]
    for ch, s, e, rev in reads: out.append(f"{ch}\t{s}\t{e}")
    return '\n'.join(out) + '\n'

def sam_text(reads, suffix=''):
    out = ["@HD\tVN:1.6\tSO:unsorted", f"@SQ\tSN:chr1{suffix}\tLN:100000", f"@SQ\tSN:chr2{suffix}\tLN:100000", "@PG\tID:x"]
    for i, (ch, s, e, rev) in enumerate(reads):
        R = e - s
        junk = rng.random()
        if junk < 0.06: flag, cig = 4, '*'                        # unmapped
        elif junk < 0.10: flag, cig = 256 + (16 if rev else 0), f"{R}M"   # secondary
        elif junk < 0.12: flag, cig = 2048, f"{R}M"               # supplementary
        elif junk < 0.14: flag, cig = 1 + 2 + 8, f"{R}M"          # proper pair but mate unmapped
        elif junk < 0.17: flag, cig = 1 + 2 + 128 + (16 if rev else 0), f"{R}M"   # second of pair
        elif junk < 0.20: flag, cig = 1 + 64, f"{R}M"             # paired, not proper
        elif junk < 0.30: flag, cig = 1 + 2 + 64 + (16 if rev else 32), f"{R}M"   # first of proper pair: kept
        else: flag, cig = (16 if rev else 0), None
        if cig is None:
            if rev:
                kind = rng.choice(['clip', 'del', 'skip', 'eqx', 'plain'])
                if kind == 'clip': cig = f"2S{R-4}M3D1M"
                elif kind == 'del': cig = f"{R//2}M{4}D{R-R//2-4}M"
                elif kind == 'skip': cig = f"{R//2}M{5}N{R-R//2-5}M"
                elif kind == 'eqx': cig = f"{R//2}={R-R//2}X"
                else: cig = f"{R}M"
            else:
                cig = rng.choice([f"{R}M", f"3S{R-3}M", f"{R//2}M2I{R-R//2-2}M"])
        # SEQ length: M, I, S, =, X count
        qlen = sum(int(n) for n, op in re.findall(r'(\d+)([MIS=X])', cig)) if cig != '*' else R
        out.append('\t'.join([f"r{i}", str(flag), ch + suffix, str(s + 1), "60", cig, "*", "0", "0", 'A' * qlen, '*']))
    return '\n'.join(out) + '\n'

cases = []
def run(name, fmt, args, treat_text, ctrl_text, via_bam=False):
    # via_bam: MACS3 3.1.0 SAMParser raises TypeError on every reverse-strand read (cython.cast(int, bytes) in the CIGAR sum), so the
    # same SAM text is converted with samtools and read by the BAM parser (same flag filter, same 5'-end rule).
    shutil.rmtree('o', ignore_errors=True); os.mkdir('o')
    ext = 'bam' if via_bam else 'txt'
    for tag, text in (('t', treat_text), ('c', ctrl_text)):
        if text is None: continue
        if via_bam:
            open(f'o/{tag}.sam', 'w').write(text)
            subprocess.run(['samtools', 'view', '-b', '-o', f'o/{tag}.bam', f'o/{tag}.sam'], check=True)
        else:
            open(f'o/{tag}.txt', 'w').write(text)
    cmd = ['macs3', 'callpeak', '-t', 'o/t.' + ext, '-f', 'BAM' if via_bam else fmt, '-n', 'x', '--outdir', 'o'] + args.split()
    if ctrl_text: cmd += ['-c', 'o/c.' + ext]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode: raise SystemExit(name + r.stderr[-3000:])
    m = re.search(r'tag size is determined as (\d+) bps|fragment size is determined as (\d+) bps', r.stderr)
    tsize = (m.group(1) or m.group(2)) if m else '-'
    info = {}
    for l in open('o/x_peaks.xls'):
        if l.startswith('# d = '): info['d'] = l.split('=')[1].strip()
        if 'after filtering in treatment' in l or 'total tags in treatment' in l or 'total fragments in treatment' in l: info['t'] = l.split(':')[1].strip()
        if 'after filtering in control' in l or 'total tags in control' in l or 'total fragments in control' in l: info['c'] = l.split(':')[1].strip()
    peaks = [l.rstrip('\n').replace('\t', ',') for l in open('o/x_peaks.narrowPeak')]
    cases.append('\t'.join([name, fmt, args, esc(treat_text), esc(ctrl_text) if ctrl_text else '-',
        f"tsize={tsize};d={info['d']};t={info['t']};c={info.get('c','0')}", ';'.join(peaks)]))
    print(name, tsize, info, len(peaks))

G = '-g 200000 --nomodel --extsize 150'
t, c = sim(['chr1', 'chr2'], 10, 60000, 500, 1.0)
run('bed_strand_header', 'BED', G, bed_text(t), bed_text(c))
t3 = [(a, b, e, False) for (a, b, e, r) in t]
run('bed_three_columns', 'BED', G + ' --keep-dup all', bed_text(t3, strand=False), None)
t1, c1 = sim(['chr1'], 12, 60000, 500, 1.0)
run('sam_flags_cigar', 'SAM', G, sam_text(t1), sam_text(c1), via_bam=True)
fw1 = [(a, b, e, False) for (a, b, e, r) in t1]
run('sam_forward_text', 'SAM', G, sam_text(fw1), sam_text([(a, b, e, False) for (a, b, e, r) in c1]))
run('sam_fa_suffix', 'SAM', G + ' --max-gap 20', sam_text(fw1, '.fa'), None)
run('bedpe_header', 'BEDPE', '-g 200000', bedpe_text([(a, b, e + 60, r) for (a, b, e, r) in t1]), bedpe_text([(a, b, e + 60, r) for (a, b, e, r) in c1]))
head = ["#oracle: macs3 3.1.0 (PyPI) callpeak -f BED|SAM|BEDPE on the alignment text of columns 4-5 (\\t, \\n, \\\\ escaped); generator gen_parsers.py beside this file",
        "#name\tformat\targs\ttreatment text\tcontrol text\tinfo(tsize;d;tags;control tags)\tnarrowPeak(chrom,start,end,name,score,.,fc,pscore,qscore,summit-offset;)"]
with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
    f.write(('\n'.join(head + cases) + '\n').encode())
