#!/usr/bin/env python3
"""Real-binary oracle, round 22c, for Bowtie 2 over references with N stretches (F1913, F2180-F2189).

Runs the distro `bowtie2` 2.5.2 (`-p 1 --reorder --show-rand-seed`). `bowtie2-build` indexes the JOINED text of the N-free fragments, so a seed can match across a removed N stretch
(Ebwt::joinedToTextOff straddled hits). Four references (5,000 bases, 6-10 N runs of 1-12 bases, some runs close together), 250 reads each: windows around an N run (N replaced by a random
base for half of them), junction reads = left flank + right flank with the N run DELETED (they equal the joined text), with 0-3 mismatches and 0-1 indels, both strands. Option sets:
`--local -N 1`, `-N 1`, `--local -N 1 -k 3`, `--local`, default. Rows of the schema of bowtie2_real_r20c_oracle.py (kind "xn", full SAM record incl. XN / MD / ZS).

usage:  python3 -I bowtie2_real_r22c_oracle.py OUT.jsonl      Frozen: TestData/Assembly/bowtie2_real_r22c_oracle.jsonl.gz (`gzip_corpora.py`)
"""
import importlib.util, json, os, random, re, subprocess, sys, tempfile

_here = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location('r20c', os.path.join(_here, 'bowtie2_real_r20c_oracle.py')); r20c = importlib.util.module_from_spec(s); s.loader.exec_module(r20c)
rnd_seq, mutate, quals, rc, run_se = r20c.rnd_seq, r20c.mutate, r20c.quals, r20c.rc, r20c.run_se
ARGS = ([('--local', '-N', '1'), ('-N', '1'), ('--local', '-N', '1', '-k', '3'), ('--local',), ()])


def make_ref(rng, n):
    ref = list(rnd_seq(rng, n))
    runs = []
    for _ in range(rng.randint(6, 10)):
        at = rng.randint(150, n - 150); ln = rng.choice([1, 1, 2, 2, 3, 5, 12])
        for j in range(at, at + ln): ref[j] = 'N'
    return ''.join(ref)


def main():
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(sys.argv[1], 'w') as fo, tempfile.TemporaryDirectory() as w:
        for sid, rseed in (('J1', 22301), ('J2', 22302), ('J3', 22303), ('J4', 22304)):
            rng = random.Random(rseed)
            ref = make_ref(rng, 5000)
            open(f'{w}/{sid}.fa', 'w').write('>ref\n' + ref + '\n')
            subprocess.run(['bowtie2-build', '-q', f'{w}/{sid}.fa', f'{w}/{sid}'], check=True, stdout=subprocess.DEVNULL)
            fo.write(json.dumps({'kind': 'ref', 'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            runs = [(m.start(), m.end()) for m in re.finditer('N+', ref)]
            rr = random.Random(rseed + 10)
            reads = []
            for i in range(250):
                L = rr.choice([36, 40, 47, 60, 75, 100])
                a, b = rr.choice(runs)
                if rr.random() < 0.5:   # junction read: flanks of the removed run (equals the joined text)
                    left = rr.randint(8, L - 8)
                    s = ref[max(0, a - left):a] + ref[b:b + L - left]
                    s = s.replace('N', rr.choice('ACGT'))
                else:                   # window around the run
                    st = max(0, min(len(ref) - L, a - rr.randint(0, L)))
                    s = ref[st:st + L]
                    if rr.random() < 0.5: s = s.replace('N', rr.choice('ACGT'))
                s = mutate(rr, s, rr.choice([0, 1, 2, 3]), rr.choice([0, 0, 1]))
                if rr.random() < .5: s = rc(s)
                reads.append((f'Q{i}', s, quals(rr, len(s))))
            for args in ARGS:
                by = run_se(w, sid, list(args), reads)
                for n, s, q in reads:
                    fo.write(json.dumps({'kind': 'xn', 'set': sid, 'feature': 'joined', 'args': list(args), 'name': n, 'read': s, 'qual': q, 'recs': by[n]}) + '\n')


if __name__ == '__main__':
    main()
