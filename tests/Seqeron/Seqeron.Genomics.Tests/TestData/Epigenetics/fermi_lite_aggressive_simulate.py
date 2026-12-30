# Oracle generator for the aggressive passes of the fermi-lite port (FermiLiteAssembler: AggressiveTipTrimming / OpenBubblePopping / SimplifyBubbles / TrimLength).
# Usage: python3 fermi_lite_aggressive_simulate.py FERMI_LITE_DIR OUT.jsonl.gz
#   FERMI_LITE_DIR = the MACS3/fermi-lite directory of the macs3 3.1.0 sdist (public C source). It is compiled unchanged together with fermi_lite_aggressive_driver.c
#   (example.c with the magopt_t flag, trim_len, trim_depth, max_bvtx, max_bdist and max_bdiff exposed; no compiled binary is inspected).
# Every output line (one read set): {"id", "e", "l", "reads": [[seq, qual], ...], "runs": [{"flag", "trim", "depth", "bvtx", "bdist", "bdiff", "unitigs": [[sequence, nsr, coverage], ...]}, ...]}
import sys, os, subprocess, random, json, gzip, tempfile

SRC = sys.argv[1]; OUT = sys.argv[2]
HERE = os.path.dirname(os.path.abspath(__file__))
W = tempfile.mkdtemp(prefix='fmlag_')
exe = os.path.join(W, 'fml-aggr')
files = ['bfc.c', 'bseq.c', 'bubble.c', 'htab.c', 'ksw.c', 'kthread.c', 'mag.c', 'misc.c', 'mrope.c', 'rld0.c', 'rle.c', 'rope.c', 'unitig.c']
subprocess.run(['gcc', '-O2', '-I', SRC, '-o', exe, os.path.join(HERE, 'fermi_lite_aggressive_driver.c')] + [os.path.join(SRC, f) for f in files] + ['-lm', '-lpthread', '-lz'], check=True, capture_output=True)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
def rc(s): return ''.join(COMP[c] for c in reversed(s))

def make_reads(seed):
    # a diploid locus: 1-3 heterozygous sites (SNP / small indel), reads with substitution errors (0.3-2 %) so that short tips and bubbles of low and equal coverage appear
    random.seed(1000 + seed)
    L = random.choice([300, 600, 1000]); g = ''.join(random.choice('ACGT') for _ in range(L))
    hap = [g, g]
    for _ in range(random.randint(1, 3)):
        p = random.randint(60, L - 60); h = hap[1]
        t = random.random()
        if t < 0.5: hap[1] = h[:p] + random.choice([c for c in 'ACGT' if c != h[p]]) + h[p + 1:]
        elif t < 0.75: hap[1] = h[:p] + h[p + random.randint(1, 4):]
        else: hap[1] = h[:p] + ''.join(random.choice('ACGT') for _ in range(random.randint(1, 4))) + h[p:]
    rl = random.choice([50, 76, 100]); cov = random.choice([6, 10, 15, 25, 40]); err = random.choice([0.003, 0.008, 0.02])
    n = int(L * cov / rl); reads = []
    for _ in range(n):
        h = random.choice(hap); p = random.randint(0, len(h) - rl); r = list(h[p:p + rl])
        for j in range(rl):
            if random.random() < err: r[j] = random.choice('ACGT')
        r = ''.join(r)
        if random.random() < 0.5: r = rc(r)
        reads.append((r, ''.join(chr(33 + random.choice([40, 38, 35, 30, 25, 15, 10])) for _ in range(rl))))
    return reads

def run(reads, e, l, flag, trim, depth, bvtx, bdist, bdiff):
    fq = os.path.join(W, 'in.fq')
    with open(fq, 'w') as f:
        for i, (s, q) in enumerate(reads): f.write(f'@r{i}\n{s}\n+\n{q}\n')
    out = subprocess.run([exe, '-e', str(e), '-l', str(l), '-f', str(flag), '-T', str(trim), '-D', str(depth), '-V', str(bvtx), '-B', str(bdist), '-d', str(bdiff), fq], capture_output=True, text=True).stdout.split('\n')
    return [[out[i + 1], int(out[i].split('\t')[1]), out[i + 3]] for i in range(0, len(out) - 4, 4)]

FLAGS = [0x80, 0xC0, 0xA0, 0xE0, 0x00, 0x40, 0x20, 0x60]   # NO_SIMPL (MACS3), +POPOPEN, +AGGRESSIVE, both, simplify only, simplify + POPOPEN / AGGRESSIVE / both
with gzip.open(OUT, 'wt') as o:
    n = 0; changed = {}
    for seed in range(1, 41):
        reads = make_reads(seed)
        e, l = [(0, 30), (-1, 25), (0, 20), (11, 33)][seed % 4]
        base = None; runs = []
        def add(flag, trim, depth, bvtx, bdist, bdiff):
            global n
            u = run(reads, e, l, flag, trim, depth, bvtx, bdist, bdiff); n += 1
            runs.append({'flag': flag, 'trim': trim, 'depth': depth, 'bvtx': bvtx, 'bdist': bdist, 'bdiff': bdiff, 'unitigs': u})
            return u
        for flag in FLAGS:
            bvtx, bdist, bdiff = 64, 512, 50
            if seed % 5 == 0 and flag in (0x80, 0xC0): bdiff = 5
            if seed % 7 == 0 and flag in (0x00, 0x40): bvtx, bdist = 4, 60
            u = add(flag, 0, 6, bvtx, bdist, bdiff)
            if flag == 0x80 and bdiff == 50: base = u
            elif base is not None and u != base: changed[flag] = changed.get(flag, 0) + 1
        for trim, depth in [(5, 6), (15, 6), (30, 40)]:   # mag_g_trim_open on the MACS3 flag and on the aggressive flag
            for flag in (0x80, 0xE0): add(flag, trim, depth, 64, 512, 50)
        o.write(json.dumps({'id': f'agg{seed}', 'e': e, 'l': l, 'reads': reads, 'runs': runs}) + '\n')
print(n, 'assemblies; runs whose unitigs differ from the 0x80 baseline per flag:', {hex(k): v for k, v in sorted(changed.items())})
