import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
from lib39 import *
prod, mism = parse_out(WORK + '/mut/cases.base')
cases = {}
import re
# re-read the cases through the writer's format is not needed: regenerate with the same seed
import random
from gen_anchor import gen_case
r = random.Random(4242); bad = 0; n = 0
for i in range(2500):
    k = gen_case(r, "m%d" % i)
    for kk in (k, Case(k.id + "P", 'P', k.c, k.s, k.f, k.d, k.lengths, k.anchors)):
        exp = model_case(kk); pr = prod[kk.id]
        gp = [(doc, st, [tuple(nums[j:j+6]) for j in range(0, len(nums), 6)]) for (doc, st, nn, nums, ext) in pr[1]]
        n += 1
        if pr[0] == 'X' or gp != exp: bad += 1
print("baseline cases", n, "differences vs my model", bad, "form mismatches", len(mism))
