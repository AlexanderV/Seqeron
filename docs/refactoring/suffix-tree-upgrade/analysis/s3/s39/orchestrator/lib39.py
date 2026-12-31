import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import subprocess, os, sys, random
from mg import *
DRV = ['dotnet', WORK + '/drv39/bin/Release/net10.0/drv39.dll']
ENV = dict(os.environ, PATH=DOTNET + ':' + os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_gcServer='0')

class Case:
    def __init__(self, cid, mode, c, s, f, d, lengths, anchors):
        self.id, self.mode, self.c, self.s, self.f, self.d = cid, mode, c, s, f, d
        self.lengths, self.anchors = lengths, anchors     # anchors: (doc, ref, qry, len, strand)

def write_cases(path, cases):
    with open(path, 'w') as w:
        for k in cases:
            w.write("C %s %s %d %d %r %d\n" % (k.id, k.mode, k.c, k.s, k.f, k.d))
            w.write("L %d %s\n" % (len(k.lengths), ' '.join(map(str, k.lengths))))
            for a in k.anchors: w.write("A %d %d %d %d %d\n" % a)

def parse_out(path):
    """-> dict id -> ('X', name, param) | ('K', [ (doc, strand, [match tuples...] , extents or None) ]) ; plus mismatch lines"""
    res = {}; cur = None; mism = []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('C '): cur = line[2:]; res[cur] = ('K', []); continue
        if line.startswith('MISMATCH'): mism.append((cur, line)); continue
        if line.startswith('X '):
            t = line.split(); res[cur] = ('X', t[1], t[2]); continue
        if line.startswith('K '):
            head, _, rest = line.partition('|')
            doc, strand, n = map(int, head.split()[1:4])
            body, _, ext = rest.partition('||')
            nums = list(map(int, body.replace(';', ' ').split()))
            w = 6 if ext or 'prod' else 3
            res[cur][1].append((doc, strand, n, nums, list(map(int, ext.split())) if ext else None))
    return res, mism

def run(cmd, *a):
    r = subprocess.run(DRV + [cmd] + list(a), env=ENV, capture_output=True, text=True)
    if r.returncode: print(r.stdout[-500:], r.stderr[-1500:]); raise SystemExit("driver failed")
    return r.stdout

def model_case(k):
    """my model's expected output for a case: list of (doc, strand, [ (ref,qry,len,ov,rg,qg) ]) in output order"""
    out = []
    if k.mode == 'D':
        groups = {}
        for (doc, r, q, l, st) in k.anchors: groups.setdefault((st, doc), []).append((r, q, l))
        for (st, doc) in sorted(groups):
            for ch in mgaps(groups[(st, doc)], k.c, k.s, k.d, k.f):
                out.append((doc, st, lines_of2(ch)))
    else:
        starts = []; at = 0
        for L in k.lengths: starts.append(at); at += L + 1
        groups = {}
        for (doc, r, q, l, st) in k.anchors: groups.setdefault(st, []).append((r + starts[doc], q, l))
        import bisect
        for st in sorted(groups):
            for ch in mgaps(groups[st], k.c, k.s, k.d, k.f):
                i = 0
                while i < len(ch):
                    rec = bisect.bisect_right(starts, ch[i][0]) - 1
                    j = i + 1
                    while j < len(ch) and bisect.bisect_right(starts, ch[j][0]) - 1 == rec: j += 1
                    part = [(m[0] - starts[rec], m[1], m[2], m[3]) for m in ch[i:j]]
                    out.append((rec, st, lines_of2(part))); i = j
    return out

def flat(ms): return [x for m in ms for x in m]
