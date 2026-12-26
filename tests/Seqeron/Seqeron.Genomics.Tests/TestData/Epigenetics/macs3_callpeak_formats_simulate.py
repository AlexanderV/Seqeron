# Oracle generator for `macs3 callpeak -f ELAND | ELANDMULTI | ELANDEXPORT | BOWTIE | BAMPE` (input text and the peaks MACS3 3.1.0 calls from it).
# Usage: python3 macs3_callpeak_formats_simulate.py OUT.tsv.gz   (needs macs3 3.1.0 and samtools on PATH; run in an empty scratch directory)
#
# Column 8 of every case is the 5' end of every read/fragment that `macs3 filterdup --keep-dup all -f FORMAT` writes for the treatment file
# (chrom:position:strand, sorted; fragments chrom:left:right), i.e. the parsers' result before any peak calling.
#
# ELANDMULTI: MACS3 3.1.0 (Parser.py ELANDMultiParser.fw_parse_line) raises TypeError on the hit counts of every line with 4 or more fields
# (cython.cast(cython.int, bytes)), and its strand test `pos[-2] == b"F"` compares an int with bytes (also in MACS2 2.2.9.1 Parser.pyx under Python 3).
# The oracle for that format is therefore MACS3's own `-f BED` parser (same fwtrack, same 5' ends, same callpeak) fed with the file the documented
# format (MACS 1.4 / MACS2 Parser.pyx logic with Python-2 byte semantics: strand = the character before the mismatch digit) denotes.
import random, subprocess, os, shutil, gzip, sys, re
rng = random.Random(20261226)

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

def vary(reads, lo=30, hi=40):
    # same 5' ends, read lengths 30..40 (the sequence length matters for the reverse-strand 5' end of ELAND/Bowtie)
    out = []
    for ch, s, e, rev in reads:
        five = e if rev else s
        n = rng.randint(lo, hi)
        out.append((ch, max(0, five - n) if rev else five, five if rev else five + n, rev))
    return out

def esc(s): return s.replace('\\', '\\\\').replace('\t', '\\t').replace('\n', '\\n')
BASES = 'ACGT'
def seq(n): return ('ACGT' * 25)[:n]   # content is irrelevant to the parsers; fixed so the file compresses

def eland_text(reads, suffix):
    out = ["# ELAND result file", "# comment"]
    # lines that are not unique alignments, some of them inside the first 10 lines that give the tag size
    for i in range(3): out.append(f"junk{i}\t{seq(20 + i)}\tNM\t0\t0\t0")
    for i, (ch, s, e, rev) in enumerate(reads):
        n = e - s
        u = rng.random()
        if u < 0.04: out.append(f"m{i}\t{seq(n)}\tR0\t0\t0\t0\t{ch}{suffix}\t{s + 1}\t{'R' if rev else 'F'}\tN")
        elif u < 0.07: out.append(f"m{i}\t{seq(n)}\tQC\t0\t0\t0")
        else:
            code = rng.choice(['U0', 'U1', 'U2'])
            pos = (e - n + 1) if rev else (s + 1)
            out.append(f"m{i}\t{seq(n)}\t{code}\t1\t0\t0\t{ch}{suffix}\t{pos}\t{'R' if rev else 'F'}\tN\t.\t.")
    return '\n'.join(out) + '\n'

def export_text(reads):
    out = ["# export"]
    for i in range(3): out.append('\t'.join(['M1', '7', '1', '1', str(i), '5', '0', '1', seq(25 + i), 'B' * (25 + i), 'NM'] + [''] * 9))
    for i, (ch, s, e, rev) in enumerate(reads):
        n = e - s
        if rng.random() < 0.05: out.append('\t'.join(['M1', '7', '1', '1', str(i), '5', '0', '1', seq(n), 'B' * n, 'QC', '', '', '', '', '']))
        else:
            pos = (e - n + 1) if rev else (s + 1)
            out.append('\t'.join(['M1', '7', '1', '1', str(i), '5', '0', '1', seq(n), 'B' * n, ch, 'contig', str(pos), 'R' if rev else 'F', 'N', '99', '99', '0', '0', '0', '99', 'Y']))
    return '\n'.join(out) + '\n'

def bowtie_text(reads):
    out = []
    for i, (ch, s, e, rev) in enumerate(reads):
        n = e - s
        out.append(f"r{i}\t{'-' if rev else '+'}\t{ch}\t{e - n if rev else s}\t{seq(n)}\t{'I' * n}\t{rng.randint(0, 3)}\t")
    return '\n'.join(out) + '\n'

def multi_text(reads, suffix):
    # all lines of one length (36): the BED equivalent then has the same tag size
    out = ["# eland multi"]
    for i in range(3): out.append(f"nm{i}\t{seq(36)}\tNM")
    for i, (ch, s, e, rev) in enumerate(reads):
        n = e - s
        pos = (e - n + 1) if rev else (s + 1)
        u = rng.random()
        if u < 0.08: out.append(f"m{i}\t{seq(n)}\t2:0:0\t{ch}{suffix}:{pos}{'R' if rev else 'F'}0,{ch}{suffix}:{pos + 100}F1")   # multiple hits
        elif u < 0.12: out.append(f"m{i}\t{seq(n)}\t0:0:0\t")                                                   # no hit but 4 fields
        elif u < 0.16: out.append(f"m{i}\t{seq(n)}\t0:0:0")                                                      # 3 fields
        else:
            x, y, z = rng.choice([(1, 0, 0), (0, 1, 0), (0, 0, 1)])
            out.append(f"m{i}\t{seq(n)}\t{x}:{y}:{z}\t{ch}{suffix}:{pos}{'R' if rev else 'F'}{rng.randint(0, 2)}")
    return '\n'.join(out) + '\n'

def multi_to_bed(text):
    # MACS 1.4 / MACS2 ELANDMultiParser semantics (Python 2 bytes), written as BED with the + / - 5' end
    out = []
    for line in text.split('\n'):
        if line.startswith('#') or not line.rstrip(): continue
        f = line.rstrip().split('\t')
        if len(f) < 4: continue
        if sum(int(x) for x in f[2].split(':')) > 1: continue
        chrom, pos = f[3].split(':')
        if '.fa' in chrom: chrom = chrom[:chrom.rindex('.fa')]
        strand = pos[-2]; p = int(pos[:-2]); n = len(f[1])
        if strand == 'F': out.append(f"{chrom}\t{p - 1}\t{p - 1 + n}\tr\t0\t+")
        else: out.append(f"{chrom}\t{p + n - 1 - n}\t{p + n - 1}\tr\t0\t-")
    return '\n'.join(out) + '\n'

def sam_pairs(reads, suffix=''):
    out = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{c}{suffix}\tLN:100000" for c in ('chr1', 'chr2')] + ["@PG\tID:x"]
    def rec(n, flag, ch, pos, nx, pn, tl, cig='36M'): out.append('\t'.join([n, str(flag), ch + (suffix if ch != '*' else ''), str(pos), '60', cig, nx, str(pn), str(tl), seq(36), '*']))
    for i, (ch, s, e, rev) in enumerate(reads):
        fl = rng.randint(90, 260); left = s; right = s + fl - 36
        junk = rng.random()
        if junk < 0.04: rec(f"q{i}", 77, '*', 0, '*', 0, 0); rec(f"q{i}", 141, '*', 0, '*', 0, 0); continue      # both unmapped
        if junk < 0.07: rec(f"q{i}", 65, ch, left + 1, '=', right + 1, fl); rec(f"q{i}", 129, ch, right + 1, '=', left + 1, -fl); continue   # not proper
        if junk < 0.10: rec(f"q{i}", 1 + 2 + 8 + 64, ch, left + 1, '=', 0, 0); continue                         # mate unmapped (flag & 8)
        if junk < 0.13: rec(f"q{i}", 256 + 1 + 2 + 64 + 32, ch, left + 1, '=', right + 1, fl)                    # secondary alignment
        if junk < 0.15: rec(f"q{i}", 2048 + 1 + 2 + 64 + 32, ch, left + 1, '=', right + 1, fl)                   # supplementary
        dup = 1024 if rng.random() < 0.05 else 0                                                               # duplicate flag does not filter
        if rev:   # first mate on the reverse strand, to the right; TLEN negative
            rec(f"q{i}", 1 + 2 + 16 + 64 + dup, ch, right + 1, '=', left + 1, -fl); rec(f"q{i}", 1 + 2 + 32 + 128, ch, left + 1, '=', right + 1, fl)
        else:
            rec(f"q{i}", 1 + 2 + 32 + 64 + dup, ch, left + 1, '=', right + 1, fl); rec(f"q{i}", 1 + 2 + 16 + 128, ch, right + 1, '=', left + 1, -fl)
    return '\n'.join(out) + '\n'

cases = []
def run(name, fmt, args, treat_text, ctrl_text, macs_fmt=None, macs_text=None, via_bam=False):
    shutil.rmtree('o', ignore_errors=True); os.mkdir('o')
    ext = 'bam' if via_bam else 'txt'
    mt, mc = (macs_text or (treat_text, ctrl_text))
    for tag, text in (('t', mt), ('c', mc)):
        if text is None: continue
        if via_bam:
            open(f'o/{tag}.sam', 'w').write(text)
            subprocess.run(['samtools', 'view', '-b', '-o', f'o/{tag}.bam', f'o/{tag}.sam'], check=True)
        else:
            open(f'o/{tag}.txt', 'w').write(text)
    mf = macs_fmt or fmt
    cmd = ['macs3', 'callpeak', '-t', 'o/t.' + ext, '-f', mf, '-n', 'x', '--outdir', 'o'] + args.split()
    if mc: cmd += ['-c', 'o/c.' + ext]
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
    r = subprocess.run(['macs3', 'filterdup', '-i', 'o/t.' + ext, '-f', mf, '--keep-dup', 'all', '-g', '200000', '-o', 'o/f.bed'], capture_output=True, text=True)
    if r.returncode: raise SystemExit(name + r.stderr[-3000:])
    ends = []
    for l in open('o/f.bed'):
        f = l.rstrip('\n').split('\t')
        ends.append(f"{f[0]}:{f[1]}:{f[2]}" if len(f) == 3 else f"{f[0]}:{f[2] if f[5] == '-' else f[1]}:{f[5]}")
    ends.sort()
    cases.append('\t'.join([name, fmt, args, esc(treat_text), esc(ctrl_text) if ctrl_text else '-',
        f"tsize={tsize};d={info['d']};t={info['t']};c={info.get('c','0')}", ';'.join(peaks), ';'.join(ends)]))
    print(name, tsize, info, len(peaks), len(ends))

G = '-g 200000 --nomodel --extsize 150'
t, c = sim(['chr1', 'chr2'], 10, 60000, 500, 1.0)
tv, cv = vary(t), vary(c)
run('eland_fa_suffix', 'ELAND', G, eland_text(tv, '.fa'), eland_text(cv, '.fa'))
run('eland_plain_names', 'ELAND', G, eland_text(tv, ''), None)
run('elandexport', 'ELANDEXPORT', G, export_text(tv), export_text(cv))
run('bowtie', 'BOWTIE', G, bowtie_text(tv), bowtie_text(cv))
t36 = [(a, b, e, r) for (a, b, e, r) in t]
mt_, mc_ = multi_text(t36, '.fa'), multi_text(c, '.fa')
run('elandmulti_fa_suffix', 'ELANDMULTI', G, mt_, mc_, macs_fmt='BED', macs_text=(multi_to_bed(mt_), multi_to_bed(mc_)))
mt2 = multi_text(t36, '')
run('elandmulti_plain', 'ELANDMULTI', G, mt2, None, macs_fmt='BED', macs_text=(multi_to_bed(mt2), None))
t1, c1 = sim(['chr1', 'chr2'], 10, 60000, 400, 1.0)
run('bampe_flags', 'BAMPE', '-g 200000', sam_pairs(t1), sam_pairs(c1), via_bam=True)
run('bampe_fa_names', 'BAMPE', '-g 200000', sam_pairs(t1[:600], '.fa'), None, via_bam=True)
head = ["#oracle: macs3 3.1.0 (PyPI) callpeak -f ELAND|ELANDMULTI|ELANDEXPORT|BOWTIE|BAMPE on the alignment text of columns 4-5 (\\t, \\n, \\\\ escaped; BAMPE: SAM text converted by samtools to BAM; ELANDMULTI: see the header of macs3_callpeak_formats_simulate.py); generator beside this file",
        "#name\tformat\targs\ttreatment text\tcontrol text\tinfo(tsize;d;tags;control tags)\tnarrowPeak(chrom,start,end,name,score,.,fc,pscore,qscore,summit-offset;)\tfilterdup --keep-dup all 5' ends of the treatment file (chrom:pos:strand or chrom:left:right; sorted)"]
with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
    f.write(('\n'.join(head + cases) + '\n').encode())
