import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import random, math
from lib39 import Case

def pick_opts(r):
    c = r.choice([1, 2, 3, 5, 10, 20, 40, 65, 66, 100, 200])
    s = r.choice([0, 1, 2, 5, 10, 25, 30, 60, 90, 91, 150])
    f = r.choice([0.0, 0.01, 0.05, 0.12, 0.2, 0.3, 0.5, 1.0, 2.0])
    d = r.choice([0, 1, 2, 5, 6, 10, 12])
    return c, s, f, d

def gen_case(r, cid):
    c, s, f, d = pick_opts(r)
    ndocs = r.choice([1, 1, 1, 2, 3, 4, 6])
    lengths = [r.choice([0, 1, 2, 30, 100, 300, 600, 1500, 3000]) if r.random() < 0.25 else r.randint(150, 4000) for _ in range(ndocs)]
    live = [i for i, L in enumerate(lengths) if L >= 1]
    if not live: lengths[0] = 500; live = [0]
    anchors = []
    mk = r.choice(['chains', 'chains', 'chains', 'noise', 'ties', 'mixed'])
    nstr = r.choice([1, 1, 2])
    def add(doc, ref, qry, ln, st):
        L = lengths[doc]
        if ln < 1 or ref < 0 or qry < 0 or ref + ln > L: return
        anchors.append((doc, ref, qry, ln, st))
    def chain(doc, st):
        L = lengths[doc]
        k = r.choice([1, 2, 3, 5, 8, 15, 30])
        q = r.randint(0, 200); diag = r.randint(-(L // 2), L // 2) if L else 0
        prev_end = q
        for _ in range(k):
            ln = r.choice([1, 2, 3, 8, 15, 20, 30, 50, 80, 120]) if r.random() < 0.9 else r.randint(1, 400)
            gap = r.choice([-ln + 1 if ln > 1 else 0, -3, -1, 0, 0, 1, 2, 5, s - 1, s, s, s + 1, r.randint(0, max(s, 1) + 5)])
            qq = max(0, prev_end + gap)
            g = max(0, qq - prev_end)
            lim = r.choice([d, d + 1, int(f * g), int(f * g) + 1, r.randint(0, d + 6), 0])
            nd = diag + r.choice([-1, 1]) * lim if r.random() < 0.85 else diag
            rr = qq - nd
            if rr < 0: rr = r.randint(0, max(0, L - ln)); nd = qq - rr
            add(doc, rr, qq, ln, st)
            diag = nd; prev_end = qq + ln
    nchains = r.choice([1, 2, 3, 6, 10, 25])
    for _ in range(nchains):
        chain(r.choice(live), r.randrange(nstr) if nstr == 2 else r.choice([0, 1]))
    if mk in ('noise', 'mixed'):
        for _ in range(r.choice([5, 20, 60])):
            doc = r.choice(live); L = lengths[doc]; ln = r.choice([1, 2, 5, 10, 25, 70])
            if L - ln < 0: continue
            win = r.choice([30, 120]); base = r.randint(0, max(0, L - ln - win)) if L > ln + win else 0
            add(doc, base + r.randint(0, min(win, L - ln - base)), r.randint(0, 150), ln, r.randint(0, 1))
    if mk in ('ties', 'mixed') and anchors:
        for _ in range(r.choice([2, 6, 12])):
            doc, rf, q, ln, st = r.choice(anchors); t = r.choice(['dup', 'sameref', 'sameq', 'len', 'shift'])
            if t == 'dup': anchors.append((doc, rf, q, ln, st))
            elif t == 'sameref': add(doc, rf, q + r.randint(1, max(2, ln)), r.randint(1, 2 * ln), st)
            elif t == 'sameq': add(doc, rf + r.randint(1, max(2, ln)), q, r.randint(1, 2 * ln), st)
            elif t == 'len': add(doc, rf, q, r.randint(1, 2 * ln), st)
            else: add(doc, rf + r.randint(-3, 3), q + r.randint(-3, 3), ln, st)
    r.shuffle(anchors)
    return Case(cid, 'D', c, s, f, d, lengths, anchors)
