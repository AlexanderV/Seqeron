#!/usr/bin/env python3
"""R4-WP2 (A21-11): parity of GenomeAssemblyAnalyzer.FindRepetitiveRegions (default = WindowMaskerOptions.NcbiDefaults)
with the installed NCBI windowmasker binary (BLAST+ 2.12.0, /usr/bin/windowmasker; the binary is run as an oracle, no third-party
source is built or run).

Per corpus (>= 30 random sequences with mutated repeat families and microsatellites):
  windowmasker -mk_counts -in c.fa -out counts.txt        (unit size / T_low / T_high from the counts header)
  windowmasker -ustat counts.txt -in c.fa -out o.int      (binary defaults)
  our harness (windowmasker_binary_parity_harness.cs.txt) -> thresholds + intervals with FindRepetitiveRegions(seqs, unit)
Reports the unit, the thresholds of both sides and the number of identical / differing masked intervals.
Usage: windowmasker_binary_parity.py <harness.dll> [workdir]  (the harness is a console project built from the .cs.txt file)
Options: --genome-size N (passed to -mk_counts), --checkdup
"""
import json, os, random, subprocess, sys, tempfile

def corpus(seed, nseq=40):
    rnd = random.Random(seed)
    R = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    mut = lambda s, p=0.05: ''.join(rnd.choice('ACGT') if rnd.random() < p else c for c in s)
    fams = [R(300) for _ in range(4)]
    out = []
    for i in range(nseq):
        parts = [R(rnd.randint(300, 900))]
        for _ in range(rnd.randint(0, 3)):
            parts += [mut(rnd.choice(fams)), R(rnd.randint(100, 500))]
        if rnd.random() < 0.3:
            parts += [rnd.choice(['CA', 'AAT', 'GGC']) * rnd.randint(10, 40), R(200)]
        out.append((f'seq{i}', ''.join(parts)))
    return out

def write_fa(path, seqs):
    with open(path, 'w') as f:
        for n, s in seqs:
            f.write('>%s\n' % n)
            for j in range(0, len(s), 70):
                f.write(s[j:j + 70] + '\n')

def read_int(path):
    res, cur = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            cur = line[1:].split()[0]
        elif ' - ' in line:
            a, b = line.split(' - ')
            res.append((cur, int(a), int(b)))
    return res

def main():
    dll = sys.argv[1]
    work = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else tempfile.mkdtemp()
    extra = []
    if '--genome-size' in sys.argv:
        extra += ['-genome_size', sys.argv[sys.argv.index('--genome-size') + 1]]
    if '--checkdup' in sys.argv:
        extra += ['-checkdup', 'true']
    tot_b = tot_o = tot_same = 0
    for seed in (20261205, 7, 99, 1234, 31337):
        seqs = corpus(seed)
        fa = os.path.join(work, f'c{seed}.fa'); cnt = os.path.join(work, f'c{seed}.counts'); oi = os.path.join(work, f'c{seed}.int')
        write_fa(fa, seqs)
        subprocess.run(['windowmasker', '-mk_counts', '-in', fa, '-out', cnt, '-sformat', 'ascii'] + extra, check=True, capture_output=True)
        hdr = [l for l in open(cnt) if l.startswith('##parameters')][0]
        unit = int(hdr.split('unit=')[1].split()[0])
        subprocess.run(['windowmasker', '-ustat', cnt, '-in', fa, '-out', oi], check=True, capture_output=True)
        binary = read_int(oi)
        js = os.path.join(work, f'c{seed}.json')
        subprocess.run(['dotnet', dll, fa, str(unit), 'default', js], check=True)
        ours = json.load(open(js))
        ours_iv = [(r[0], int(r[1]), int(r[2])) for r in ours['regions']]
        same = len(set(binary) & set(ours_iv))
        tot_b += len(binary); tot_o += len(ours_iv); tot_same += same
        print(f'seed {seed}: sequences {len(seqs)} unit {unit} header [{hdr.strip()}] ours T_low {ours["tLow"]} T_high {ours["tHigh"]} '
              f'T_ext {ours["tExtend"]} T_thr {ours["tThreshold"]}; binary intervals {len(binary)} ours {len(ours_iv)} identical {same}')
    print(f'TOTAL binary {tot_b} ours {tot_o} identical {tot_same}')

main()
