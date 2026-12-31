import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys, ast
from lib39 import *
rows = load_corpus(REPO + '/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/mummer_suite_mgaps_real_oracle.jsonl.gz')
cases = []; expect = {}
for ri, r in enumerate(rows):
    a = r['args']; ms = parse_mummer(r['mummer']); exp = parse_mgaps(r['mgaps'])
    reflen = sum(len(x[1]) for x in r['refs']); assert len(r['refs']) == 1
    anchors = [(0, m[0], m[1], m[2], st) for (st, lst) in ms for m in lst]
    for mode in ('D', 'P'):
        cid = "%d%s" % (ri, mode)
        cases.append(Case(cid, mode, a['c'], a['s'], a['f'], a['d'], [reflen], anchors))
        # expected from the recorded text: forward clusters then reverse
        e = []
        for strand in (0, 1):
            for (st, cls) in exp:
                if st == strand:
                    for cl in cls: e.append((0, st, cl))
        expect[cid] = e
write_cases(WORK + '/corpus.cases', cases)
run('prod', WORK + '/corpus.cases', WORK + '/corpus.prod')
run('geno', WORK + '/corpus.cases', WORK + '/corpus.geno')
prod, mism = parse_out(WORK + '/corpus.prod'); geno, _ = parse_out(WORK + '/corpus.geno')
print("form mismatches (list/lazy/perm/rev/stream):", len(mism))
bp = bg = bm = 0; ncl = nl = 0
for k in cases:
    e = expect[k.id]
    # product, full 6 fields
    got = [(d, st, [tuple(x[0][i:i+6]) for i in range(0, len(x[0]), 6)]) for (d, st, n, nums, ext) in [(a, b, c, [nums], dd) for (a, b, c, nums, dd) in prod[k.id][1]]] if False else None
    gp = []
    for (doc, strand, n, nums, ext) in prod[k.id][1]:
        gp.append((doc, strand, [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]))
    if gp != e: bp += 1; print("PRODUCT DIFF", k.id) if bp < 4 else None
    mo = model_case(k)
    if mo != e: bm += 1
    gg = []
    for (doc, strand, n, nums, ext) in geno[k.id][1]:
        gg.append((doc, strand, [tuple(nums[i:i+3]) for i in range(0, len(nums), 3)]))
    ee = [(d, st, [x[:3] for x in cl]) for (d, st, cl) in e]
    if gg != ee: bg += 1
    if k.mode == 'D':
        ncl += len(e); nl += sum(len(c[2]) for c in e)
    # extents check of the product
    for (doc, strand, n, nums, ext) in prod[k.id][1]:
        ms = [tuple(nums[i:i+6]) for i in range(0, len(nums), 6)]
        if ext != [min(m[0] for m in ms), max(m[0]+m[2] for m in ms), min(m[1] for m in ms), max(m[1]+m[2] for m in ms), sum(m[2] for m in ms)]: print("EXTENT DIFF", k.id); bp += 1
print("cases", len(cases), "(200 rows x 2 models)  product-vs-recorded diffs", bp, " own-model-vs-recorded", bm, " Genomics-vs-recorded", bg, " clusters (D)", ncl, "lines (D)", nl)
