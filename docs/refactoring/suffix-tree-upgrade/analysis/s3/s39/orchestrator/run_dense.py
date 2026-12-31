import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys, random, time
from lib39 import *
seed0, ncases, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
r = random.Random(seed0)
cs = []
for i in range(ncases):
    k = r.randint(3, 14); L = r.choice([4, 6, 8, 10, 12, 20]); win = r.choice([6, 10, 16, 30])
    lens = {}; anchors = []
    ndocs = r.choice([1, 1, 1, 2, 3]); st_choice = r.choice([[0], [0], [0, 1]])
    for _ in range(k):
        s1 = r.randrange(win); s2 = r.randrange(win); d = r.randrange(ndocs); st = r.choice(st_choice)
        key = (d, st, s1, s2)
        if key not in lens: lens[key] = L if r.random() < 0.8 else L + r.choice([-3, -2, 2, 3, 6])
        anchors.append((d, s1, s2, lens[key], st))
    lengths = [win + 40 for _ in range(ndocs)]
    c, s, dd, f = r.choice([1, 5, 12]), r.choice([0, 5, 90]), r.choice([0, 2, 5]), r.choice([0.0, 0.12, 0.3])
    k1 = Case("d%d" % i, 'D', c, s, f, dd, lengths, anchors); cs += [k1, Case("d%dP" % i, 'P', c, s, f, dd, lengths, anchors)]
path = WORK + '/%s.cases' % tag
write_cases(path, cs); run('prod', path, path + '.prod'); run('geno', path, path + '.geno')
prod, mism = parse_out(path + '.prod'); geno, _ = parse_out(path + '.geno')
bp = bg = exc = 0; withcl = 0; tot = 0
for k in cs:
    exp = model_case(k); pr = prod[k.id]; tot += 1
    if pr[0] == 'X': exc += 1; continue
    gp = [(doc, st, [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]) for (doc, st, n, nums, ext) in pr[1]]
    if gp != exp: bp += 1; print("PRODUCT DIFF", k.id) if bp < 4 else None
    if exp: withcl += 1
    ge = geno[k.id]
    if ge[0] == 'X': continue
    gg = [(doc, st, [tuple(nums[i:i+3]) for i in range(0, len(nums), 3)]) for (doc, st, n, nums, ext) in ge[1]]
    ee = [(doc, st, [x[:3] for x in cl]) for (doc, st, cl) in exp]
    if gg != ee:
        bg += 1
        if bg < 4: print("GENOMICS DIFF", k.id, k.c, k.s, k.f, k.d, k.lengths, "\n anchors", sorted(k.anchors), "\n got", gg[:2], "\n exp", ee[:2])
print("cases", tot, "with clusters", withcl, "product diffs vs model", bp, "genomics diffs vs model", bg, "exceptions", exc, "form mismatches", len(mism))
