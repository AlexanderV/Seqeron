#!/usr/bin/env python3
"""Real-binary oracle for the IDBA-UD scaffolding stage (R10-WP18, F970-F971): idba 1.1.3-8 (apt) `idba_ud` on paired reads.

Genome of random bases with a window no read covers (the contigs split there; pairs bridge the window).  Case kinds:
  jitter - insert sizes 380..420 (sd > 0): real scaffolds (scaffold.fa) are frozen next to the contigs (contig-<maxk>.fa);
  fixed  - ONE insert size (sd = 0, `distance mean 400 sd 0`): real idba_ud 1.1.3 dies with SIGSEGV after "expected coverage" (NormalCDF(inf):
           int(x * 1000 + 0.5) is INT_MIN on x86 and normal_cdf_table[INT_MIN] is read); the exit status and the last log lines are frozen.
Usage: idba_scaffold_real_oracle.py OUT.jsonl   (run with python3 -I; needs idba_ud)."""
import json, os, random, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(path):
    out, cur = [], []
    for l in open(path):
        l = l.strip()
        if l.startswith('>'):
            if cur: out.append(''.join(cur))
            cur = []
        elif l: cur.append(l)
    if cur: out.append(''.join(cur))
    return out


def main():
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'idba'], capture_output=True, text=True).stdout
    rows = []
    for ci, (kind, glen, gap) in enumerate((('jitter', 4000, (1900, 2100)), ('jitter', 5000, (2400, 2650)), ('jitter', 6000, (3000, 3200)), ('fixed', 4000, (1900, 2100)), ('fixed', 5000, (2400, 2650)))):
        rng = random.Random(1000 + ci)
        g = ''.join(rng.choice('ACGT') for _ in range(glen))
        L = 60
        reads = []
        for cov in range(30):
            for st in range(rng.randrange(7), glen - 450, 7):
                ins = 400 if kind == 'fixed' else rng.randint(380, 420)
                if st + ins > glen: continue
                if (st < gap[1] and st + L > gap[0]) or (st + ins - L < gap[1] and st + ins > gap[0]): continue
                reads.append((g[st:st + L], rc(g[st + ins - L:st + ins])))
            if len(reads) > 6000: break
        flat = [x for p in reads for x in p]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/p.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(flat)))
            r = subprocess.run(['idba_ud', '-r', 'p.fa', '-o', 'out', '--mink', '20', '--maxk', '40', '--step', '10', '--num_threads', '1'], cwd=w, capture_output=True, text=True)
            row = dict(name=f'{kind}{ci}', kind=kind, ks=[20, 30, 40], reads=flat, exit=r.returncode, log_tail=r.stdout.strip().splitlines()[-3:], binary='idba ' + ver)
            if os.path.exists(f'{w}/out/contig-40.fa'): row['contigs'] = fasta(f'{w}/out/contig-40.fa')
            if os.path.exists(f'{w}/out/scaffold.fa'): row['scaffolds'] = fasta(f'{w}/out/scaffold.fa')
        rows.append(row)
    with open(sys.argv[1], 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')


if __name__ == '__main__':
    main()
