import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys
from mg import *
rows = load_corpus(REPO + '/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/mummer_suite_mgaps_real_oracle.jsonl.gz')
bad = 0; tot_cl = 0; tot_lines = 0; trimmed = 0; fwd = rev = 0; byMode = {}
for ri, r in enumerate(rows):
    a = r['args']; c, s, d, f = a['c'], a['s'], a['d'], a['f']
    ms = parse_mummer(r['mummer']); exp = parse_mgaps(r['mgaps'])
    got = []
    for (strand, anchors) in ms:
        chains = mgaps([(x[0], x[1], x[2]) for x in anchors], c, s, d, f)
        got.append((strand, [lines_of2(ch) for ch in chains]))
    # strands without clusters are printed as header only; compare headers + clusters
    ok = (got == exp)
    # headers can be absent for a strand with no mummer matches: compare ignoring empty
    if not ok:
        g2 = [x for x in got if x[1]]; e2 = [x for x in exp if x[1]]
        ok = (g2 == e2)
    if not ok:
        bad += 1
        if bad <= 3: print("DIFF row", ri, r['mode'], a); print(got); print(exp)
    byMode[r['mode']] = byMode.get(r['mode'], 0) + 1
    for (st, cls) in exp:
        for cl in cls:
            tot_cl += 1; tot_lines += len(cl); trimmed += sum(1 for l in cl if l[3] != 0)
            if st: rev += len(cl)
            else: fwd += len(cl)
print("rows", len(rows), "bad", bad, "clusters", tot_cl, "lines", tot_lines, "trimmed-lines", trimmed, "fwd", fwd, "rev", rev, byMode)
