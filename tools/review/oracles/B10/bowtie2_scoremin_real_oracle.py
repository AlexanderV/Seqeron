#!/usr/bin/env python3
"""Real-binary oracle of `bowtie2 --score-min` with one to three tokens (B10, WP r33b), bowtie2 2.5.2.

usage: python3 -I bowtie2_scoremin_real_oracle.py OUT.jsonl [SEED=3]   (needs `bowtie2`, `bowtie2-build` on PATH)
Each row: local, scoreMin, reference, reads [[name, seq, qual]], error (the binary rejects the argument) and
records ["name flag pos mapq cigar AS" | "name *"] in input order.
"""
import json, random, subprocess, sys, tempfile

FORMS = ['L', 'C', 'G', 'S', 'L,-0.4', 'C,-20', 'S,-3', 'G,-5', 'L,,-0.2', 'L,-0.4,', 'L,-0.4,,-0.3', 'L,x', 'C,30',
         'C,30,5', 'G,30', 'L,10', 'L,10,1', 'S,15,2', 'C,-30,5', 'Linear,-1', 'L,-1,-0.5', ',L', '-0.6', 'L,1,2,3', 'Q,1']


def main():
    out = open(sys.argv[1], 'w')
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    for form in FORMS:
        for local in (False, True):
            ref = ''.join(rng.choice('ACGT') for _ in range(400))
            reads = []
            for i in range(30):
                n = rng.randrange(30, 80)
                p = rng.randrange(0, len(ref) - n)
                s = list(ref[p:p + n])
                for _ in range(rng.choice([0, 0, 1, 2, 4, 7, 12])):
                    s[rng.randrange(n)] = rng.choice('ACGT')
                if rng.random() < 0.2:
                    del s[rng.randrange(5, len(s) - 5)]
                reads.append([f'r{i}', ''.join(s), ''.join(rng.choice('#5?I') if rng.random() < 0.2 else 'I' for _ in s)])
            with tempfile.TemporaryDirectory() as w:
                open(f'{w}/g.fa', 'w').write('>g\n' + ref + '\n')
                open(f'{w}/r.fq', 'w').write(''.join(f'@{n}\n{s}\n+\n{q}\n' for n, s, q in reads))
                subprocess.run(['bowtie2-build', '-q', 'g.fa', 'idx'], cwd=w, check=True, capture_output=True)
                r = subprocess.run(['bowtie2', '--local' if local else '--end-to-end', '--score-min', form, '--reorder', '-x', 'idx', '-U', 'r.fq'],
                                   cwd=w, capture_output=True, text=True)
            records = []
            for line in r.stdout.split('\n'):
                if not line or line.startswith('@'):
                    continue
                f = line.split('\t')
                if int(f[1]) & 4:
                    records.append(f'{f[0]} *')
                else:
                    score = next(t[5:] for t in f[11:] if t.startswith('AS:i:'))
                    records.append(f'{f[0]} {f[1]} {f[3]} {f[4]} {f[5]} {score}')
            error = r.returncode != 0
            out.write(json.dumps(dict(local=local, scoreMin=form, reference=ref, reads=reads, error=error,
                                      records=[] if error else records), separators=(',', ':')) + '\n')


main()
