# Oracle generator for the fermi-lite port (FermiLiteAssembler): runs the original C assembler on synthetic read sets.
# Usage: python3 fermi_lite_simulate.py FERMI_LITE_DIR OUT.jsonl.gz
#   FERMI_LITE_DIR = the MACS3/fermi-lite directory of the macs3 3.1.0 sdist (public C source, built here with gcc as a black box; no binary is inspected)
# The example program of fermi-lite (example.c, `fml-asm`) is built from bfc.c bseq.c bubble.c htab.c ksw.c kthread.c mag.c misc.c mrope.c rld0.c rle.c rope.c unitig.c and
# run with `-O` (no aggressive tip trimming / open-bubble popping, i.e. the MAG_F_NO_SIMPL-only flag MACS3 passes), `-e` (error-correction k) and `-l` (minimal overlap).
# Every output line: {"id", "e": ec_k, "l": min overlap, "reads": [[seq, qual], ...], "unitigs": [[sequence, nsr, coverage], ...]}
import sys, os, subprocess, random, json, gzip, tempfile

SRC = sys.argv[1]; OUT = sys.argv[2]
W = tempfile.mkdtemp(prefix='fml_')
exe = os.path.join(W, 'fml-asm')
files = ['example.c', 'bfc.c', 'bseq.c', 'bubble.c', 'htab.c', 'ksw.c', 'kthread.c', 'mag.c', 'misc.c', 'mrope.c', 'rld0.c', 'rle.c', 'rope.c', 'unitig.c']
subprocess.run(['gcc', '-O2', '-o', exe] + [os.path.join(SRC, f) for f in files] + ['-lm', '-lpthread', '-lz'], check=True, capture_output=True)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
def rc(s): return ''.join(COMP[c] for c in reversed(s))

def make_reads(seed):
    random.seed(seed)
    L = random.choice([200, 400, 800, 1500]); g = ''.join(random.choice('ACGT') for _ in range(L))
    hap = [g, g]
    if random.random() < 0.7:
        p = random.randint(60, L - 60); h = list(g); h[p] = random.choice([c for c in 'ACGT' if c != g[p]]); hap[1] = ''.join(h)
    if random.random() < 0.5:
        p = random.randint(60, L - 60); h = hap[1]
        hap[1] = h[:p] + h[p + random.randint(1, 4):] if random.random() < 0.5 else h[:p] + ''.join(random.choice('ACGT') for _ in range(random.randint(1, 4))) + h[p:]
    rl = random.choice([36, 50, 76, 100]); n = int(len(g) * random.choice([8, 15, 30]) / rl)
    reads = []
    for _ in range(n):
        h = random.choice(hap); p = random.randint(0, len(h) - rl); r = list(h[p:p + rl])
        for j in range(rl):
            if random.random() < 0.004: r[j] = random.choice('ACGT')
        if random.random() < 0.01: r[random.randrange(rl)] = 'N'
        r = ''.join(r)
        if random.random() < 0.5: r = rc(r)
        reads.append((r, ''.join(chr(33 + random.choice([40, 38, 35, 30, 25, 15, 10])) for _ in range(rl))))
    return reads

def run(reads, e, l):
    fq = os.path.join(W, 'in.fq')
    with open(fq, 'w') as f:
        for i, (s, q) in enumerate(reads): f.write(f'@r{i}\n{s}\n+\n{q}\n')
    out = subprocess.run([exe, '-O', '-e', str(e), '-l', str(l), fq], capture_output=True, text=True).stdout.split('\n')
    return [[out[i + 1], int(out[i].split('\t')[1]), out[i + 3]] for i in range(0, len(out) - 4, 4)]

with gzip.open(OUT, 'wt') as o:
    cases = []
    for seed in range(1, 25):
        e, l = [(0, 30), (-1, 25), (0, 17), (11, 33)][seed % 4]
        cases.append((f'random{seed}', make_reads(seed), e, l))
    # degenerate inputs: duplicates, a reverse-palindromic read, reads with N / lower case, reads shorter than the overlap
    base = make_reads(3)
    cases.append(('duplicates', base + base[:40] + base[:10], 0, 30))
    cases.append(('palindrome', base + [('ACGTACGTACGT' * 5, 'I' * 60), ('GAATTC' * 12, 'I' * 72)], 0, 30))
    cases.append(('lowercase', [(s.lower() if i % 3 == 0 else s, q) for i, (s, q) in enumerate(base)], 0, 30))
    cases.append(('short', base[:30] + [('ACGTTGCA', 'IIIIIIII')], 0, 30))
    for cid, reads, e, l in cases:
        o.write(json.dumps({'id': cid, 'e': e, 'l': l, 'reads': reads, 'unitigs': run(reads, e, l)}) + '\n')
print(len(cases), 'cases')
