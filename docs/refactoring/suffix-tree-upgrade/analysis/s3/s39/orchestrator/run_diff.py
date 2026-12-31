import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys, random, time
from lib39 import *
from gen_anchor import gen_case
seed0, ncases, batch = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); tag = sys.argv[4]
r = random.Random(seed0)
tot = dict(cases=0, anchors=0, clusters=0, matches=0, withcl=0, multidoc=0, trimmed=0, docpool_differ=0, bad_prod=0, bad_geno=0, bad_ext=0, mism=0, exc=0, empty=0)
t0 = time.time(); done = 0
while done < ncases:
    cs = []
    for i in range(min(batch, ncases - done)):
        k = gen_case(r, "%d" % (done + i)); k2 = Case(k.id + "P", 'P', k.c, k.s, k.f, k.d, k.lengths, k.anchors)
        cs += [k, k2]
    path = WORK + '/%s.cases' % tag
    write_cases(path, cs)
    run('prod', path, path + '.prod'); run('geno', path, path + '.geno')
    prod, mism = parse_out(path + '.prod'); geno, _ = parse_out(path + '.geno')
    tot['mism'] += len(mism)
    modelD = {}
    for k in cs:
        exp = model_case(k)
        pr = prod[k.id]
        if pr[0] == 'X': tot['exc'] += 1; print("PRODUCT EXCEPTION", k.id, pr); tot['bad_prod'] += 1; continue
        gp = [(doc, st, [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]) for (doc, st, n, nums, ext) in pr[1]]
        if gp != exp:
            tot['bad_prod'] += 1
            if tot['bad_prod'] < 4: print("PRODUCT DIFF", k.id, k.c, k.s, k.f, k.d, k.lengths, "\n anchors", k.anchors[:12], "\n got", gp[:3], "\n exp", exp[:3])
        for (doc, st, n, nums, ext) in pr[1]:
            ms = [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]
            if ext != [min(m[0] for m in ms), max(m[0]+m[2] for m in ms), min(m[1] for m in ms), max(m[1]+m[2] for m in ms), sum(m[2] for m in ms)]: tot['bad_ext'] += 1
        ge = geno[k.id]
        if ge[0] == 'X': print("GENOMICS EXC", k.id, ge); tot['bad_geno'] += 1
        else:
            gg = [(doc, st, [tuple(nums[i:i+3]) for i in range(0, len(nums), 3)]) for (doc, st, n, nums, ext) in ge[1]]
            ee = [(doc, st, [x[:3] for x in cl]) for (doc, st, cl) in exp]
            if gg != ee:
                tot['bad_geno'] += 1
                if tot['bad_geno'] < 4: print("GENOMICS DIFF", k.id, k.c, k.s, k.f, k.d, k.lengths, "\n got", gg[:2], "\n exp", ee[:2])
        tot['cases'] += 1; tot['anchors'] += len(k.anchors)
        tot['clusters'] += len(exp); tot['matches'] += sum(len(c[2]) for c in exp)
        if exp: tot['withcl'] += 1
        else: tot['empty'] += 1
        tot['trimmed'] += sum(1 for c in exp for m in c[2] if m[3] != 0)
        if k.mode == 'D': modelD[k.id] = exp
        else:
            if modelD.get(k.id[:-1]) != exp: tot['docpool_differ'] += 1
            if len({c[0] for c in exp}) > 1: tot['multidoc'] += 1
    done += min(batch, ncases - done)
    print("progress", done, "of", ncases, "t=%.0fs" % (time.time() - t0), flush=True)
print("TOTAL", tot)
