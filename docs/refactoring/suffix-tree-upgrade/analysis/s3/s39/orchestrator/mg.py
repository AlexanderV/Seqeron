import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
"""Orchestrator's own model of MUMmer mgaps clustering (S3.9 verification).
Written from the definition of mgaps (Filter_Matches, Cluster_each, Process_Cluster, Use_Extents=false),
validated against the 200 recorded real mgaps outputs (own parse of the text), NOT against the product."""
import gzip, json, math

class M:
    __slots__ = ("s1", "s2", "ln", "score", "frm", "adj", "cid", "good", "tent")
    def __init__(self, s1, s2, ln):
        self.s1, self.s2, self.ln = s1, s2, ln
        self.score = 0; self.frm = -1; self.adj = 0; self.cid = 0; self.good = True; self.tent = False

def _find(uf, a):
    if uf[a] < 0: return a
    i = a
    while uf[i] > 0: i = uf[i]
    j = a
    while uf[j] != i:
        k = uf[j]; uf[j] = i; j = k
    return i

def _union(uf, a, b):
    if a == b: return
    if uf[a] < uf[b]:
        uf[a] += uf[b]; uf[b] = a
    else:
        uf[b] += uf[a]; uf[a] = b

def _tie(i, j, olap):
    if i.ln < j.ln:
        if olap >= i.ln // 2:
            i.good = False; return True
    elif j.ln < i.ln:
        if olap >= j.ln // 2: j.good = False
    elif olap >= i.ln // 2:
        j.tent = True
        if i.tent:
            i.good = False; return True
    return False

def _trunc(x):
    # (long)(double): saturating truncation toward zero
    if x != x: return 0
    if x >= 9.223372036854775807e18: return (1 << 63) - 1
    if x <= -9.223372036854775808e18: return -(1 << 63)
    return int(x)

def mgaps(matches, c, s, d, f):
    """matches: list of (start1, start2, len) in one coordinate system.  Returns chains: list of list of
    (start1_trimmed, start2_trimmed, len_trimmed, overlap).  c=min cluster length, s=max gap, d=fixed diag diff, f=factor."""
    n = len(matches)
    if n == 0: return []
    a = [None] + [M(*m) for m in sorted(matches, key=lambda m: (m[1], m[0], m[2]))]
    # Filter_Matches
    for i in range(1, n):
        if not a[i].good: continue
        idiag = a[i].s2 - a[i].s1
        iend = a[i].s2 + a[i].ln
        j = i + 1
        while j <= n and a[j].s2 <= iend:
            if a[j].good:
                jdiag = a[j].s2 - a[j].s1
                if idiag == jdiag:
                    jext = a[j].ln + a[j].s2 - a[i].s2
                    if jext > a[i].ln:
                        a[i].ln = jext; iend = a[i].s2 + jext
                    a[j].good = False
                elif a[i].s1 == a[j].s1:
                    if _tie(a[i], a[j], a[i].s2 + a[i].ln - a[j].s2): break
                elif a[i].s2 == a[j].s2:
                    if _tie(a[i], a[j], a[i].s1 + a[i].ln - a[j].s1): break
            j += 1
    b = [None] + [x for x in a[1:] if x.good]
    n = len(b) - 1
    a = b
    uf = [-1] * (n + 1)
    for i in range(1, n):
        iend = a[i].s2 + a[i].ln
        idiag = a[i].s2 - a[i].s1
        for j in range(i + 1, n + 1):
            sep = a[j].s2 - iend
            if sep > s: break
            dd = abs(a[j].s2 - a[j].s1 - idiag)
            if dd <= max(d, _trunc(f * sep)):
                _union(uf, _find(uf, i), _find(uf, j))
    for i in range(1, n + 1):
        a[i].cid = _find(uf, i); a[i].good = False
    srt = sorted(a[1:], key=lambda m: (m.cid, m.s2, m.s1, m.ln))
    out = []
    i = 0
    while i < len(srt):
        j = i + 1
        while j < len(srt) and srt[j].cid == srt[i].cid: j += 1
        comp = srt[i:j]
        while comp:
            k = len(comp)
            for x in range(k):
                comp[x].score = comp[x].ln; comp[x].adj = 0; comp[x].frm = -1
                for y in range(x):
                    o1 = comp[y].s1 + comp[y].ln - comp[x].s1
                    o2 = comp[y].s2 + comp[y].ln - comp[x].s2
                    ol = max(max(0, o1), o2)
                    pen = ol + abs(comp[x].s2 - comp[x].s1 - (comp[y].s2 - comp[y].s1))
                    if comp[y].score + comp[x].ln - pen > comp[x].score:
                        comp[x].frm = y; comp[x].score = comp[y].score + comp[x].ln - pen; comp[x].adj = ol
            best = 0
            for x in range(1, k):
                if comp[x].score > comp[best].score: best = x
            total = 0
            x = best
            while x >= 0:
                comp[x].good = True; total += comp[x].ln; x = comp[x].frm
            if total >= c:
                out.append([(m.s1 + m.adj, m.s2 + m.adj, m.ln - m.adj, m.adj) for m in comp if m.good])
            comp = [m for m in comp if not m.good]
        i = j
    return out

def lines_of(chain):
    """chain of (s1,s2,len,ov) -> list of (s1,s2,len,ov,rg,qg) with the gap columns of the corpus (0,0 for the first)"""
    res = []; prev = None
    for (s1, s2, ln, ov) in chain:
        if prev is None: res.append((s1, s2, ln, ov, 0, 0))
        else: res.append((s1, s2, ln, ov, s1 - (prev[0] + prev[2]), s2 - (prev[1] + prev[2 - 1 + 1 - 1 + 0] if False else prev[2])))
        prev = (s1, s2, ln)
    return res

def lines_of2(chain):
    res = []; prev = None
    for (s1, s2, ln, ov) in chain:
        if prev is None: res.append((s1, s2, ln, ov, 0, 0))
        else: res.append((s1, s2, ln, ov, s1 - (prev[0] + prev[2]), s2 - (prev[1] + prev[2])))
        prev = (s1, s2, ln)
    return res

# ---------------- corpus parsing (own) ----------------
def parse_mummer(text):
    """-> list of (strand, [(ref0, qry0, len)])  0-based; strand 0 forward, 1 reverse (as printed under '> q Reverse')"""
    res = []; cur = None
    for ln in text.splitlines():
        if ln.startswith('>'):
            cur = (1 if 'Reverse' in ln else 0, []); res.append(cur)
        elif ln.strip():
            r, q, l = map(int, ln.split())
            cur[1].append((r - 1, q - 1, l))
    return res

def parse_mgaps(text):
    """-> list of (strand, [cluster]) where cluster = [(ref0, qry0, len, ov, rg, qg)] ov: 0 for 'none', N for '-N'; first line gaps 0"""
    res = []; cur = None; cl = None
    for ln in text.splitlines():
        if ln.startswith('>'):
            cur = (1 if 'Reverse' in ln else 0, []); res.append(cur); cl = None
        elif ln.startswith('#'):
            cl = None
        elif ln.strip():
            t = ln.split()
            r, q, l = int(t[0]), int(t[1]), int(t[2])
            ov = 0 if t[3] == 'none' else -int(t[3])
            rg = 0 if t[4] == '-' else int(t[4]); qg = 0 if t[5] == '-' else int(t[5])
            if t[4] == '-':
                cl = []; cur[1].append(cl)
            cl.append((r - 1, q - 1, l, ov, rg, qg))
    return res

def load_corpus(path):
    return [json.loads(l) for l in gzip.open(path, 'rt')]
