import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import sys, random, time, bisect
from lib39 import *
seed0, ncases, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
r = random.Random(seed0)
COMP = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(COMP)[::-1]
def rnd(n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(s):
    s = list(s)
    for _ in range(r.choice([0, 0, 1, 3, 8])):
        if not s: break
        i = r.randrange(len(s)); t = r.random()
        if t < 0.5: s[i] = r.choice('ACGT')
        elif t < 0.75: del s[i]
        else: s.insert(i, r.choice('ACGT'))
    return ''.join(s)
def gen(i):
    nref = r.choice([1, 1, 2, 3, 4, 6])
    pool = [rnd(r.randint(30, 220)) for _ in range(4)]
    refs = []
    for _ in range(nref):
        parts = []
        for _ in range(r.randint(1, 6)):
            if r.random() < 0.55: parts.append(rnd(r.randint(20, 300)))
            else:
                p = r.choice(pool); parts.append(mutate(p) if r.random() < 0.5 else p)
            if r.random() < 0.15 and parts: parts.append(parts[-1])   # tandem repeat
        refs.append(''.join(parts) or 'A')
    qparts = []
    for _ in range(r.randint(1, 8)):
        t = r.random()
        if t < 0.25: qparts.append(rnd(r.randint(10, 150)))
        else:
            src = r.choice(refs + pool); a = r.randrange(len(src)); b = min(len(src), a + r.randint(15, 260)); seg = mutate(src[a:b])
            qparts.append(rc(seg) if r.random() < 0.4 else seg)
    q = ''.join(qparts) or 'A'
    minc = r.choice([1, 15, 30, 65, 100]); kmer = r.choice([3, 6, 10, 12, 15, 20]); mg = r.choice([0, 20, 90, 150]); f = r.choice([0.0, 0.12, 0.12, 0.3]); dd = r.choice([0, 5, 5, 12]); u = r.choice([0, 1])
    return i, refs, q, minc, kmer, mg, f, dd, u
cases = [gen(i) for i in range(ncases)]
path = WORK + '/%s.e2e' % tag
with open(path, 'w') as w:
    for (i, refs, q, minc, kmer, mg_, f, dd, u) in cases:
        w.write("S %d %d %d %d %r %d %d %d\n" % (i, minc, kmer, mg_, f, dd, u, len(refs)))
        for s in refs: w.write("R %s\n" % s)
        w.write("Q %s\n" % q)
t0 = time.time()
run('e2e', path, path + '.out', WORK + '/e2ework')
print("driver time %.0fs" % (time.time() - t0))
# parse
res = {}; cur = None
for line in open(path + '.out'):
    t = line.rstrip('\n').split(' ')
    if t[0] == 'S': cur = int(t[1]); res[cur] = dict(G=[], A=[], B=[], PK=[], DK=[], X=None)
    elif t[0] == 'G': res[cur]['G'].append((int(t[1]), int(t[2]), int(t[3]), int(t[5]), int(t[6]), int(t[7])))
    elif t[0] == 'A': res[cur]['A'].append(tuple(map(int, t[1:6])))
    elif t[0] == 'B': res[cur]['B'].append((int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6])))
    elif t[0] == 'PK': res[cur]['PK'].append(line[3:].rstrip('\n'))
    elif t[0] == 'DK': res[cur]['DK'].append(line[3:].rstrip('\n'))
    elif t[0] in ('GX', 'PX'): res[cur]['X'] = line.strip()
tot = dict(cases=0, withblocks=0, blocks=0, anchors=0, bad_blocks=0, bad_model_pooled=0, bad_model_doc=0, exc=0, multiref=0, rev=0, doc_ne_pool=0)
for (i, refs, q, minc, kmer, mg_, f, dd, u) in cases:
    R = res[i]; tot['cases'] += 1
    if R['X']: tot['exc'] += 1; print("EXC", i, R['X']); continue
    n = len(q)
    # product blocks as Genomics orders them
    def blocks(lst):
        b = [(doc, rs, re, s2, e2, inv) for (doc, rs, re, s2, e2, inv) in lst]
        return sorted(b, key=lambda x: (x[0], x[1], x[3], 0, x[5]))
    G = sorted(R['G'], key=lambda x: (x[0], x[1], x[3], 0, x[5]))
    Bp = blocks(R['B'])
    tot['anchors'] += len(R['A']); tot['blocks'] += len(G)
    if G: tot['withblocks'] += 1
    if len(refs) > 1: tot['multiref'] += 1
    tot['rev'] += sum(1 for b in G if b[5])
    if G != Bp:
        tot['bad_blocks'] += 1
        if tot['bad_blocks'] < 4: print("BLOCK DIFF", i, "\n genomics", G[:3], "\n product ", Bp[:3])
    # my model on the product's walk anchors (pooled and per-document), compared with the product's clusters
    k = Case("e", 'P', minc, mg_, f, dd, [len(s) for s in refs], R['A'])
    exp = model_case(k)
    # product clusters PK lines: "doc strand n | matches ; || ext"
    def parse_k(lines):
        out = []
        for ln in lines:
            head, _, rest = ln.partition('|'); body, _, ext = rest.partition('||')
            doc, st, nn = map(int, head.split()[:3]); nums = list(map(int, body.replace(';', ' ').split()))
            out.append((doc, st, [tuple(nums[j:j+6]) for j in range(0, len(nums), 6)]))
        return out
    if parse_k(R['PK']) != exp:
        tot['bad_model_pooled'] += 1
        if tot['bad_model_pooled'] < 3: print("MODEL(P) DIFF", i)
    kd = Case("e", 'D', minc, mg_, f, dd, [len(s) for s in refs], R['A'])
    expd = model_case(kd)
    if parse_k(R['DK']) != expd:
        tot['bad_model_doc'] += 1
        if tot['bad_model_doc'] < 3: print("MODEL(D) DIFF", i)
    if expd != exp: tot['doc_ne_pool'] += 1
print("TOTAL", tot)
