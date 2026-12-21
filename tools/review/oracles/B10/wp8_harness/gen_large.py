import random, json, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import musket_oracle as m, musket_cutoff_oracle as o
seed = int(sys.argv[1]); n = int(sys.argv[2]); out = sys.argv[3]
rng = random.Random(seed)
cases = []; exp = []
for i in range(n):
    k = rng.choice([9, 11, 13, 15])
    G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(3000, 12000)))
    cov = rng.choice([10, 20, 30, 50]); err = rng.choice([0.005, 0.01, 0.02])
    L = 50; nreads = len(G) * cov // L
    reads = []
    for _ in range(nreads):
        s = rng.randint(0, len(G) - L); r = list(G[s:s + L])
        if rng.random() < 0.5: r = list(m.rc(''.join(r)))
        for j in range(L):
            if rng.random() < err: r[j] = rng.choice('ACGT')
        reads.append(''.join(r))
    hist = o.histogram(reads, k, True); cut, oob = o.find_watershed(hist)
    # the 100-bin lower bound path: any bin >= 100 between valley and peak
    cases.append(dict(reads=reads, k=k, canonical=True, w=None, iters=2, maxerr=0, exact=False))
    exp.append(dict(hist=hist, cutoff=cut, oob=oob, corrected=m.correct_all([o.fold(r) for r in reads], k, cut, True, 2, 0), auto=True))
json.dump(cases, open(out + '.cases.json', 'w')); json.dump(exp, open(out + '.exp.json', 'w'))
