import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys, random, time
from lib39 import *
from gen_anchor import gen_case
seed0, ncases, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
r = random.Random(seed0)
SH = [(0, 0), ((1 << 31) - 1, 0), (1 << 31, (1 << 32) + 5), ((1 << 32) + 5, (1 << 31)), ((1 << 40) + 7, (1 << 50) + 3), ((1 << 50) + 3, (1 << 40) + 7), (0, (1 << 50) + 3)]
SC = [1 << 23, 1 << 28, 1 << 31, 1 << 40]
tot = dict(cases=0, bad=0, exc=0, mism=0, maxoff=0)
cs = []
for i in range(ncases):
    k = gen_case(r, str(i))
    k1, k2 = r.choice(SH[1:])
    # shift: references move by k1 (documents get k1 more letters at the front), queries by k2
    lens = [L + k1 for L in k.lengths]
    an = [(d, rf + k1, q + k2, l, st) for (d, rf, q, l, st) in k.anchors]
    cs.append(Case("S%d" % i, 'D', k.c, k.s, k.f, k.d, lens, an)); cs.append(Case("S%dP" % i, 'P', k.c, k.s, k.f, k.d, lens, an))
    sc = r.choice(SC)
    # scaled: all numbers times sc, thresholds times sc, factor unchanged (double product is exact enough: both sides IEEE)
    lens2 = [L * sc for L in k.lengths]
    an2 = [(d, rf * sc, q * sc, l * sc, st) for (d, rf, q, l, st) in k.anchors]
    cs.append(Case("Z%d" % i, 'D', k.c * sc, k.s * sc, k.f, k.d * sc, lens2, an2)); cs.append(Case("Z%dP" % i, 'P', k.c * sc, k.s * sc, k.f, k.d * sc, lens2, an2))
path = WORK + '/%s.cases' % tag
write_cases(path, cs)
run('prod', path, path + '.prod')
prod, mism = parse_out(path + '.prod'); tot['mism'] = len(mism)
for k in cs:
    exp = model_case(k); pr = prod[k.id]
    tot['cases'] += 1
    if pr[0] == 'X': tot['exc'] += 1; print("EXC", k.id, pr, k.lengths[:3], k.anchors[:2]); continue
    gp = [(doc, st, [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]) for (doc, st, n, nums, ext) in pr[1]]
    if gp != exp:
        tot['bad'] += 1
        if tot['bad'] < 4: print("DIFF", k.id, k.c, k.s, k.f, k.d, "\n got", gp[:2], "\n exp", exp[:2])
    mo = max([m[0] + m[2] for c in exp for m in c[2]] + [0]); tot['maxoff'] = max(tot['maxoff'], mo)
print("TOTAL", tot)
