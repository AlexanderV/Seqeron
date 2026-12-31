import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import random, sys, copy
import mg
from mg import mgaps
# mutated _tie: the last `return True` of the equal-length branch becomes `return False`
orig_tie = mg._tie
def tie_mut(i, j, olap):
    if i.ln < j.ln:
        if olap >= i.ln // 2:
            i.good = False; return True
    elif j.ln < i.ln:
        if olap >= j.ln // 2: j.good = False
    elif olap >= i.ln // 2:
        j.tent = True
        if i.tent:
            i.good = False; return False
    return False
r = random.Random(int(sys.argv[1])); n = int(sys.argv[2]); found = 0; shown = 0
for it in range(n):
    k = r.randint(4, 9); L = r.choice([6, 8, 10, 12])
    ms = []
    for _ in range(k):
        s1 = r.choice([0, 3, 5, 7, 9]) ; s2 = r.choice([0, 2, 4, 5, 7]); ms.append((s1, s2, L if r.random() < 0.85 else L + r.choice([-2, 2, 4])))
    c, s, d, f = r.choice([1, 5]), 90, 5, 0.12
    mg._tie = orig_tie; a = mgaps(ms, c, s, d, f)
    mg._tie = tie_mut; b = mgaps(ms, c, s, d, f)
    mg._tie = orig_tie
    if a != b:
        found += 1
        if shown < 3: shown += 1; print("DIFF", ms, c, s, d, f, "\n base", a, "\n mut ", b)
print("cases", n, "differences", found)
