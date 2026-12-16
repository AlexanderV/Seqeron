#!/usr/bin/env python3
"""Real-binary oracle for Bowtie 2 tie placement in repeat families (R10-WP18, F862): bowtie2 2.5.2 (apt: bowtie2 2.5.2-1).

Reference: 12 kb random sequence with four repeat families (unit 40-150 bases planted 2, 3, 5 and 9 times, copies diverged 0-3 %).  Reads (36-150 bases, FASTA so every
quality is 'I') are drawn from the copies with 0-3 substitutions, both strands, and run end-to-end and --local.  The frozen fields (POS, CIGAR, AS, XS, MAPQ, strand) are
those of bowtie2_real_oracle.py, so the same C# comparison applies.  Usage: bowtie2_real_repeats_oracle.py OUT.jsonl   (run with python3 -I from this directory)."""
import json, os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bowtie2_real_oracle import rc, rnd_seq, mutate, run_bowtie2


def main():
    rng = random.Random(20262201)
    ref = list(rnd_seq(rng, 12000))
    copies = []
    pos = 400
    for copies_n, unit_len in ((2, 150), (3, 90), (5, 60), (9, 40)):
        unit = rnd_seq(rng, unit_len)
        for c in range(copies_n):
            div = rng.choice([0.0, 0.0, 0.01, 0.03])
            s = mutate(rng, unit, int(unit_len * div)) if div else unit
            ref[pos:pos + len(s)] = s
            copies.append((pos, len(s)))
            pos += len(s) + rng.randint(200, 700)
    ref = ''.join(ref)[:12000]
    reads = []
    for i in range(500):
        p0, ln = rng.choice(copies)
        L = rng.choice([36, 50, 75, 100, 150])
        st = max(0, min(len(ref) - L, p0 + rng.randint(-20, max(0, ln - L + 20))))
        s = mutate(rng, ref[st:st + L], rng.choice([0, 1, 1, 2, 3]))
        if rng.random() < 0.5: s = rc(s)
        reads.append((f'E{i}_{L}', s))
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(sys.argv[1], 'w') as fo:
        fo.write(json.dumps({'set': 'E', 'ref': ref, 'binary': ver}) + '\n')
        for mode in ('local', 'end-to-end'):
            with tempfile.TemporaryDirectory() as w:
                real = run_bowtie2(ref, reads, mode, w)
            for n, s in reads:
                fo.write(json.dumps({'set': 'E', 'mode': mode, 'name': n, 'read': s, 'real': real[n]}) + '\n')


if __name__ == '__main__':
    main()
