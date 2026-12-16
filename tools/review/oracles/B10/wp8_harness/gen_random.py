import random, json, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import musket_oracle as m, musket_cutoff_oracle as o
seed = int(sys.argv[1]); n = int(sys.argv[2]); out = sys.argv[3]
rng = random.Random(seed)
cases = []; exp = []
for i in range(n):
    exact = rng.random() < 0.5
    k = rng.randint(2, 12)
    G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(max(k + 5, 30), 250)))
    cov = rng.choice([1, 2, 3, 5, 8, 15, 30, 60])
    err = rng.choice([0.0, 0.005, 0.01, 0.03, 0.08])
    nreads = max(1, int(len(G) * cov / 40))
    reads = []
    for _ in range(nreads):
        L = rng.randint(min(len(G), max(k, 20)), min(len(G), 40))
        if exact and rng.random() < 0.05:
            L = min(len(G), rng.randint(250, 300))  # >255 only if G long enough
        s = rng.randint(0, len(G) - L); r = list(G[s:s + L])
        if rng.random() < 0.5:
            r = list(m.rc(''.join(r)))
        for j in range(L):
            if rng.random() < err: r[j] = rng.choice('ACGT')
        if rng.random() < 0.02: r[rng.randrange(L)] = 'N'
        reads.append(''.join(r))
    canonical = rng.random() < 0.8
    iters = rng.choice([1, 2, 3, 10]); maxerr = rng.choice([0, 1, 2, 4])
    explicit = rng.random() < 0.4
    w = rng.choice([1, 2, 3, 4]) if explicit else None
    if exact and explicit and rng.random() < 0.25: w = 0
    # oracle works on folded reads (Musket encodes non-ACGT as A; output keeps symbols -> compare via folded positions)
    freds = [o.fold(r) for r in reads]
    hist = o.histogram(reads, k, canonical)
    cut, oob = o.find_watershed(hist)
    use = w if w is not None else cut
    got = m.correct_all(freds, k, use, canonical, iters, maxerr, fix_quirks=not exact, exact=exact)
    # restore the original symbols of non-ACGT positions that no stage assigned: compare on folded form
    cases.append(dict(reads=reads, k=k, canonical=canonical, w=w, iters=iters, maxerr=maxerr, exact=exact))
    exp.append(dict(hist=hist, cutoff=cut, oob=oob, corrected=got, auto=w is None))
json.dump(cases, open(out + '.cases.json', 'w')); json.dump(exp, open(out + '.exp.json', 'w'))
