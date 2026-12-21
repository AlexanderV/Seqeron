#!/usr/bin/env python3
"""R20b (F1873): real MUMmer 3.23 `show-tiling -R` (random placement of repeat contigs; `rand()` seeded by `srand(time(NULL))`).

usage:  python3 mummer_r20b_random_oracle.py <seed> <cases> <runs-per-case> OUT.jsonl     (needs `mummer` on PATH; imports mummer_r19c_real_oracle)
Per case (a nucmer --maxmatch delta of contigs of a reference with repeated segments and contigs that match several copies) every run records the arguments, the stdout,
the -p file and the wall clock seconds [t0, t1] around the process: the seed is time(NULL) of some second in that window, so the C# port (GlibcRandom with
RandomSeed = t) must reproduce the output for one of the seeds t0..t1. Consecutive runs are 1.1 s apart so that the seeds differ.
"""
import json, os, random, sys, tempfile, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mummer_r19c_real_oracle as r19
import mummer_suite_real_oracle as ms


def repeat_case(rng):
    """A reference with a 100-200 bp repeat in 3-4 copies (and a second one in 2-3 copies) and contigs: unique pieces, the repeats themselves (some reverse-complemented)."""
    reps = [ms.rnd(rng, rng.randint(100, 200)), ms.rnd(rng, rng.randint(100, 200))]
    copies = [rng.randint(3, 4), rng.randint(2, 3)]
    parts = []
    for r, c in zip(reps, copies):
        parts += [r] * c
    rng.shuffle(parts)
    g = ''.join(ms.rnd(rng, rng.randint(150, 400)) + p for p in parts) + ms.rnd(rng, 300)
    qrys = [('qrep0', reps[0] if rng.random() < .6 else ms.revcomp(reps[0])), ('qrep1', reps[1])]
    cut, i = 0, 0
    while cut < len(g) - 200 and i < 6:
        ln = rng.randint(300, 800)
        qrys.append(('q%d' % i, g[cut:cut + ln]))
        cut += ln - rng.randint(0, 60)
        i += 1
    rng.shuffle(qrys)
    return [('r0', g)], qrys


def main():
    seed, n, runs, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    done = 0
    with open(outp, 'w') as out, tempfile.TemporaryDirectory() as wd:
        while done < n:
            refs, qrys = repeat_case(rng) if done % 2 else r19.tiling_case(rng, wd)
            if done % 2 == 0 and not any(q[0] == 'qrep' for q in qrys):
                continue
            delta = ms.real_nucmer(wd, refs, qrys, {'mode': 'maxmatch'})  # the default --mumreference finds no alignment for a repeated reference segment
            row = dict(refs=refs, qrys=qrys, delta=delta, runs=[])
            for k in range(runs):
                args = [['-R'], ['-R', '-a'], ['-R', '-V', '40'], ['-R', '-g', '-1']][k % 4]
                extra = ['-p', 'pseudo.fa', '-t', 'tigr.txt']
                for f in ('pseudo.fa', 'tigr.txt'):
                    if os.path.exists(os.path.join(wd, f)): os.remove(os.path.join(wd, f))
                t0 = int(time.time())
                r = ms.tool(['show-tiling'] + args + extra + ['out.delta'], wd)
                t1 = int(time.time())
                files = {f: (open(os.path.join(wd, f)).read() if os.path.exists(os.path.join(wd, f)) else None) for f in ('pseudo.fa', 'tigr.txt')}
                row['runs'].append(dict(args=args + extra, t0=t0, t1=t1, files=files, **r))
                time.sleep(1.1)
            out.write(json.dumps(row) + '\n')
            done += 1
    print('wrote', done)


if __name__ == '__main__':
    main()
