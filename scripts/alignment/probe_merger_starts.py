#!/usr/bin/env python3
"""B09 WP110e (R15-9e, F435): proof by the installed program that EMBOSS 6.6.0 `merger` never has start1 > start2 > 0 (the `b[-1]` read of embAlignReportGlobal) nor start2 > start1 > 0.
Source proof (emboss/merger.c, nucleus/embaln.c): the walk `embAlignWalkNWMatrix` ends when `xpos < 0 || ypos < 0` and returns start2 = xpos + 1, start1 = ypos + 1; the first row and column of the
compass matrix are 0 (diagonal), LEFT / DOWN occur only at xpos >= 1 / ypos >= 1 and a gap step stops at index 0 at the latest, so only a diagonal step takes a coordinate to -1: at least one start is 0.
This script interposes embAlignReportGlobal (merger_starts_shim.c), runs `merger` on random pairs (nucleotide / protein, related and unrelated, every gap penalty of the table) and counts the cases.
Usage: python3 scripts/alignment/probe_merger_starts.py [processes=4] [runs per process=8000]      (needs EMBOSS 6.6.0 and gcc)      Result recorded in WP110e: 31 694 reports, 0 with both starts > 0."""
import collections, os, random, shutil, subprocess, sys, tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
SHIM = ''


def work(args):
    seed, n = args
    rnd = random.Random(seed)
    d = tempfile.mkdtemp()
    sf = os.path.join(d, 'starts')
    env = dict(os.environ, LD_PRELOAD=SHIM, STARTS_FILE=sf)
    res = collections.Counter()
    for _ in range(n):
        prot = rnd.random() < 0.2
        alpha = rnd.choice(['AC', 'ACGT', 'ACGT', 'AT']) if not prot else rnd.choice(['AC', 'ACDEFGHIKLMNPQRSTVWY'])
        la, lb = rnd.choice([rnd.randint(1, 8), rnd.randint(1, 40), rnd.randint(1, 120)]), rnd.choice([rnd.randint(1, 8), rnd.randint(1, 40), rnd.randint(1, 120)])
        a = ''.join(rnd.choice(alpha) for _ in range(la))
        if rnd.random() < 0.5:
            i = rnd.randint(0, la - 1)
            j = rnd.randint(i + 1, la)
            b = ''.join(rnd.choice(alpha) for _ in range(rnd.choice([0, 1, 3, 12]))) + a[i:j] + ''.join(rnd.choice(alpha) for _ in range(rnd.choice([0, 1, 3, 12])))
        else:
            b = ''.join(rnd.choice(alpha) for _ in range(lb))
        open(os.path.join(d, 'a.fa'), 'w').write('>a\n' + a + '\n')
        open(os.path.join(d, 'b.fa'), 'w').write('>b\n' + b + '\n')
        go, ge = rnd.choice([(50, 5), (10, 0.5), (0, 0), (1, 1), (100, 10), (3, 0), (0, 5), (20, 2)])
        if os.path.exists(sf):
            os.remove(sf)
        subprocess.run(['merger', '-auto', '-asequence', 'a.fa', '-bsequence', 'b.fa', '-outfile', 'o.txt', '-outseq', 'o.fa', '-gapopen', str(go), '-gapextend', str(ge)] + (['-datafile', 'EBLOSUM62'] if prot else []), cwd=d, env=env, capture_output=True)
        if not os.path.exists(sf):
            res['no report (the program stopped before)'] += 1
            continue
        s1, s2 = map(int, open(sf).read().split())
        res['reports'] += 1
        res['both starts > 0' if s1 > 0 and s2 > 0 else ('only start1 > 0' if s1 > 0 else ('only start2 > 0' if s2 > 0 else 'both 0'))] += 1
        res['largest start'] = max(res['largest start'], s1, s2)
    shutil.rmtree(d, ignore_errors=True)
    return res


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 8000
    tmp = tempfile.mkdtemp()
    SHIM = os.path.join(tmp, 'shim.so')
    subprocess.run(['gcc', '-shared', '-fPIC', '-o', SHIM, os.path.join(HERE, 'merger_starts_shim.c'), '-ldl'], check=True)
    tot = collections.Counter()
    with Pool(nproc) as p:
        for r in p.map(work, [(900 + k, per) for k in range(nproc)]):
            for k, v in r.items():
                tot[k] = max(tot[k], v) if k == 'largest start' else tot[k] + v
    shutil.rmtree(tmp, ignore_errors=True)
    print(dict(tot))
    sys.exit(1 if tot['both starts > 0'] else 0)
