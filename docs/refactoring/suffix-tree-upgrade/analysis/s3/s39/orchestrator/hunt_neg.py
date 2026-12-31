import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import random, sys, time
from mg import *
r = random.Random(int(sys.argv[1])); n = int(sys.argv[2])
bad = 0; tot_m = 0; trimmed = 0; t0 = time.time()
for it in range(n):
    c = r.choice([1, 2, 5]); s = r.choice([5, 20, 90]); d = r.choice([0, 1, 2, 5]); f = r.choice([0.0, 0.12, 0.5])
    m = []
    k = r.randint(2, 14)
    for _ in range(k):
        ln = r.randint(1, 60); q = r.randint(0, 100); diag = r.randint(-8, 12)
        rr = q - diag + 100
        m.append((rr, q, ln))
    ch = mgaps(m, c, s, d, f)
    for chain in ch:
        for (a1, a2, l, ov) in chain:
            tot_m += 1
            if ov: trimmed += 1
            if l <= 0:
                bad += 1
                if bad < 4: print("NEG", c, s, d, f, m, chain)
print("cases", n, "matches", tot_m, "trimmed", trimmed, "length<=0:", bad, "t=%.0fs" % (time.time() - t0))
