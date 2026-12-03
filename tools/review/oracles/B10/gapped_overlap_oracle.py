"""R1-WP18 oracle: gapped overlap alignment.

Ports (line by line, EMBOSS 6.6.0 nucleus/embaln.c embAlignPathCalc + embAlignWalkNWMatrix, emboss/merger.c
merger_Merge; ABySS Align/smith_waterman.cpp alignOverlap/Backtrack) plus a Biopython PairwiseAligner score check.
Usage (run with -I is fine; imports numpy/Bio only):
  python3 -I gapped_overlap_oracle.py gen <seed> <n> <out_prefix>   -> <out_prefix>.cases.json, <out_prefix>.exp.json
The C# harness (gapped_overlap_harness.cs.txt) writes <out_prefix>.got.json; compare with `compare <out_prefix>`.
"""
import json, random, sys, warnings
warnings.simplefilter("ignore")

# --- EDNAFULL (EMBOSS 6.6.0 data file) -----------------------------------------------------------
LAB = "ATGCSWRYKMBVHDNU"
ED = [
 [5,-4,-4,-4,-4,1,1,-4,-4,1,-4,-1,-1,-1,-2,-4],[-4,5,-4,-4,-4,1,-4,1,1,-4,-1,-4,-1,-1,-2,5],
 [-4,-4,5,-4,1,-4,1,-4,1,-4,-1,-1,-4,-1,-2,-4],[-4,-4,-4,5,1,-4,-4,1,-4,1,-1,-1,-1,-4,-2,-4],
 [-4,-4,1,1,-1,-4,-2,-2,-2,-2,-1,-1,-3,-3,-1,-4],[1,1,-4,-4,-4,-1,-2,-2,-2,-2,-3,-3,-1,-1,-1,1],
 [1,-4,1,-4,-2,-2,-1,-4,-2,-2,-3,-1,-3,-1,-1,-4],[-4,1,-4,1,-2,-2,-4,-1,-2,-2,-1,-3,-1,-3,-1,1],
 [-4,1,1,-4,-2,-2,-2,-2,-1,-4,-1,-3,-3,-1,-1,1],[1,-4,-4,1,-2,-2,-2,-2,-4,-1,-3,-1,-1,-3,-1,-4],
 [-4,-1,-1,-1,-1,-3,-3,-1,-1,-3,-1,-2,-2,-2,-1,-1],[-1,-4,-1,-1,-1,-3,-1,-3,-3,-1,-2,-1,-2,-2,-1,-4],
 [-1,-1,-4,-1,-3,-1,-3,-1,-3,-1,-2,-2,-1,-2,-1,-1],[-1,-1,-1,-4,-3,-1,-1,-3,-1,-3,-2,-2,-2,-1,-1,-1],
 [-2,-2,-2,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2],[-4,5,-4,-4,-4,1,-4,1,1,-4,-1,-4,-1,-1,-2,5]]
def ednafull(x, y): return ED[LAB.index(x.upper())][LAB.index(y.upper())]

# --- EMBOSS embAlignPathCalc + embAlignWalkNWMatrix ---------------------------------------------
LEFT, DOWN = 1, 2
def emboss_align(a, b, gapopen, gapext, sub=ednafull):
    lena, lenb = len(a), len(b)
    path = [[0.0]*lenb for _ in range(lena)]; comp = [[0]*lenb for _ in range(lena)]
    for i in range(lena): path[i][0] = sub(a[i], b[0])
    maxa = [path[i][0]-gapopen for i in range(lena)]
    for j in range(lenb): path[0][j] = sub(a[0], b[j])
    for xpos in range(1, lenb):
        maxb = path[0][xpos]-gapopen
        for ypos in range(1, lena):
            mscore = path[ypos-1][xpos-1] + sub(a[ypos], b[xpos])
            comp[ypos][xpos] = 0; path[ypos][xpos] = mscore
            maxa[ypos] -= gapext
            fnew = path[ypos][xpos-1]-gapopen
            if fnew > maxa[ypos]: maxa[ypos] = fnew
            if maxa[ypos] > mscore:
                mscore = maxa[ypos]; path[ypos][xpos] = mscore; comp[ypos][xpos] = LEFT
            maxb -= gapext
            fnew = path[ypos-1][xpos]-gapopen
            if fnew > maxb: maxb = fnew
            if maxb > mscore:
                mscore = maxb; path[ypos][xpos] = mscore; comp[ypos][xpos] = DOWN
    ret = -1e30
    for i in range(lenb): ret = max(ret, path[lena-1][i])
    for j in range(lena): ret = max(ret, path[j][lenb-1])
    # walk
    pmax = -2147483647; xpos = ypos = 0
    for i in range(lenb):
        if path[lena-1][i] >= pmax: pmax = path[lena-1][i]; xpos = i; ypos = lena-1
    for j in range(lena):
        if path[j][lenb-1] > pmax: pmax = path[j][lenb-1]; xpos = lenb-1; ypos = j
    m, n = [], []
    while xpos >= 0 and ypos >= 0:
        c = comp[ypos][xpos]
        if c == 0:
            m.append(a[ypos]); n.append(b[xpos]); ypos -= 1; xpos -= 1
        elif c == LEFT:
            score = path[ypos][xpos]; gapcnt = 0; ix = xpos-1
            while True:
                bimble = path[ypos][ix]-gapopen-gapcnt*gapext
                if not ix or abs(score-bimble) < 0.01: break
                ix -= 1; gapcnt += 1
            for _ in range(gapcnt+1): m.append('-'); n.append(b[xpos]); xpos -= 1
        else:
            score = path[ypos][xpos]; gapcnt = 0; iy = ypos-1
            while True:
                bimble = path[iy][xpos]-gapopen-gapcnt*gapext
                if not iy or abs(score-bimble) < 0.01: break
                iy -= 1; gapcnt += 1
            for _ in range(gapcnt+1): m.append(a[ypos]); n.append('-'); ypos -= 1
    start1, start2 = ypos+1, xpos+1
    return ret, ''.join(reversed(m)), ''.join(reversed(n)), start1, start2

# --- merger_Merge (see emboss_merger_port.py for the quality functions) --------------------------
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from emboss_merger_port import bestquality

def merger_merge(a0, b0, m, n, start1, start2):
    a, b = a0.lower(), b0.lower()
    ms = []
    if start1 > start2: ms.append(a[:start1])
    elif start2 > start1: ms.append(b[:start2])
    elif start1 and start2: ms.append(a[:start1])
    apos, bpos = start1, start2
    for pc, qc in zip(m, n):
        p = pc.lower(); q = qc.lower()
        if p == '-' or q == '-':
            if bestquality(a, b, apos, bpos):
                if p != '-': ms.append(p.upper())
            else:
                if q != '-': ms.append(q.upper())
        elif p == 'n': ms.append(q.upper())
        elif q == 'n': ms.append(p.upper())
        elif p != q: ms.append(p.upper() if bestquality(a, b, apos, bpos) else q.upper())
        else: ms.append(p)
        if p != '-': apos += 1
        if q != '-': bpos += 1
    alen, blen = len(a)-apos, len(b)-bpos
    if alen > blen: ms.append(a[apos:])
    if blen > alen: ms.append(b[bpos:])
    elif alen and blen: ms.append(a[apos:])
    return ''.join(ms).upper()

# --- ABySS alignOverlap -----------------------------------------------------------------------
MATCH, MISMATCH, GOPEN, GEXT = 5, -4, -12, -4
AMB = {'A':1,'C':2,'G':4,'T':8,'R':5,'Y':10,'S':6,'W':9,'K':12,'M':3,'B':14,'D':13,'H':11,'V':7,'N':15}
def is_match(a, b):
    a, b = a.upper(), b.upper()
    if a == b or a == 'N' or b == 'N': return True
    x, y = AMB[a], AMB[b]
    return (x & y) == x or (x & y) == y
def abyss_overlap(a, b):
    NA, NB = len(a), len(b); NEG = -1e300
    H = [[0.0]*(NB+1) for _ in range(NA+1)]
    Ii = [[0]*(NB+1) for _ in range(NA+1)]; Ij = [[0]*(NB+1) for _ in range(NA+1)]
    V = [[False]*(NB+1) for _ in range(NA+1)]
    for i in range(NA+1): Ii[i][0] = i-1; V[i][0] = True
    for j in range(NB+1): Ij[0][j] = j-1; V[0][j] = False
    V[0][0] = True
    for i in range(1, NA+1):
        for j in range(1, NB+1):
            sc = [H[i-1][j-1] + (MATCH if is_match(a[i-1], b[j-1]) else MISMATCH) if V[i-1][j-1] else NEG,
                  H[i-1][j] + (GEXT if Ij[i-1][j] == j else GOPEN) if V[i-1][j] else NEG,
                  H[i][j-1] + (GEXT if Ii[i][j-1] == i else GOPEN) if V[i][j-1] else NEG]
            k = max(range(3), key=lambda t: (sc[t], -t))  # std::max_element = first max
            H[i][j] = sc[k]
            if k == 0: Ii[i][j], Ij[i][j] = i-1, j-1
            elif k == 1: Ii[i][j], Ij[i][j] = i-1, j
            else: Ii[i][j], Ij[i][j] = i, j-1
            V[i][j] = H[i][j] != NEG
    best = None
    for j in range(1, NB+1):
        if H[NA][j] == 0: continue
        r = backtrack(NA, j, Ii, Ij, a, b)
        if r is None: continue
        score = H[NA][j]
        if best is None or score > best[0]: best = (score,) + r
    return best  # (score, matches, alnA, alnB, startA, endB)
def backtrack(i_max, j_max, Ii, Ij, a, b):
    ci, cj = i_max, j_max; ni, nj = Ii[ci][cj], Ij[ci][cj]
    ca, cb = [], []; matches = 0
    while (ci != ni or cj != nj) and nj != 0 and ni != 0:
        if ni == ci: ca.append('-'); cb.append(b[cj-1])
        else:
            ca.append(a[ci-1])
            if nj == cj: cb.append('-')
            else:
                cb.append(b[cj-1])
                if is_match(a[ci-1], b[cj-1]): matches += 1
        ci, cj = ni, nj; ni, nj = Ii[ci][cj], Ij[ci][cj]
    if cj > 1: return None
    ca.append(a[ci-1]); cb.append(b[cj-1])
    if is_match(a[ci-1], b[cj-1]): matches += 1
    if not matches: return None
    return matches, ''.join(reversed(ca)), ''.join(reversed(cb)), ci-1, j_max

# --- Biopython ends-free score ----------------------------------------------------------------
def biopython_allfree(a, b, go, ge):
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner(mode='global'); al.match_score = 5; al.mismatch_score = -4
    al.open_gap_score = -go; al.extend_gap_score = -ge
    al.target_end_gap_score = 0; al.query_end_gap_score = 0
    return al.score(a, b)
def biopython_sp(a, b):
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner(mode='global'); al.match_score = 5; al.mismatch_score = -4
    al.open_gap_score = -12; al.extend_gap_score = -4
    al.query_left_gap_score = 0       # leading overhang of A (target) free
    al.target_right_gap_score = 0     # trailing overhang of B free
    al.target_left_gap_score = -1e9; al.query_right_gap_score = -1e9
    return al.score(a, b)

def mutate(rnd, s, rate):
    out = []
    for ch in s:
        r = rnd.random()
        if r < rate/3: out.append(rnd.choice('ACGT'))
        elif r < 2*rate/3: pass
        elif r < rate: out.append(ch); out.append(rnd.choice('ACGT'))
        else: out.append(ch)
    return ''.join(out) or 'A'

def gen(seed, n, prefix):
    rnd = random.Random(seed); cases = []; exp = []
    for _ in range(n):
        g = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(30, 90)))
        kind = rnd.random()
        if kind < 0.6:   # suffix/prefix overlap
            s2 = rnd.randint(len(g)//4, len(g)//2); a = g[:rnd.randint(s2+8, len(g))]; b = g[s2:]
        elif kind < 0.8:  # containment
            s2 = rnd.randint(1, len(g)//3); a = g; b = g[s2:s2+rnd.randint(8, len(g)//2)]
        else:             # unrelated-ish
            a = g[:rnd.randint(8, 40)]; b = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(8, 40)))
        a = mutate(rnd, a, rnd.choice([0, 0.03, 0.08])); b = mutate(rnd, b, rnd.choice([0, 0.03, 0.08]))
        if rnd.random() < 0.15: a = a.replace(a[rnd.randrange(len(a))], 'N', 1)
        sc, m, nn, s1, s2 = emboss_align(a, b, 50, 5)
        merged = merger_merge(a, b, m, nn, s1, s2)
        ab = abyss_overlap(a, b)
        cases.append({"a": a, "b": b})
        exp.append({"emboss_score": sc, "emboss_a": m, "emboss_b": nn, "start1": s1, "start2": s2, "merged": merged,
                    "bio_allfree": biopython_allfree(a, b, 50, 5), "abyss": list(ab) if ab else None,
                    "bio_sp": biopython_sp(a, b)})
    json.dump(cases, open(prefix + ".cases.json", "w")); json.dump(exp, open(prefix + ".exp.json", "w"))


# --- ABySS MergeContigs mergeContigs() for one negative-gap join (exact consensus, then overlap alignment) ----
def abyss_union(a, b):
    m = AMB[a] | AMB[b]
    return "-ACMGRSVTWYHKDBN"[m]
def abyss_cons_char(a, b):
    if a == b: return a
    if a.upper() == b.upper(): return a.lower() if a.islower() or b.islower() else a
    if a in 'nN': return b
    if b in 'nN': return a
    return abyss_union(a.upper(), b.upper())
def abyss_gapped_consensus(aa, bb):
    out = []
    for x, y in zip(aa, bb):
        if x == '-': out.append(y.lower())
        elif y == '-': out.append(x.lower())
        else: out.append(abyss_cons_char(x, y))
    return ''.join(out)
def scaffold2(c1, c2, gap, unknown=100, min_ov=20, min_id=0.9):
    """Oracle for Scaffold([c1,c2],[(0,1,gap)]) with forward contigs (exact collapse, ABySS gapped fallback, N-gap)."""
    if gap > 0: return c1 + 'N'*gap + c2
    ov = -gap
    if gap == 0 or ov > min(len(c1), len(c2)): return c1 + 'N'*unknown + c2
    ao, bo = c1[len(c1)-ov:], c2[:ov]
    if all(x.upper() == y.upper() or x.upper() == 'N' or y.upper() == 'N' for x, y in zip(ao, bo)):
        return c1[:len(c1)-ov] + ''.join(y if x.upper() == 'N' else x for x, y in zip(ao, bo)) + c2[ov:]
    r = abyss_overlap(ao, bo)
    if r is not None:
        score, matches, la, lb, tpos, hend = r
        cons = abyss_gapped_consensus(la, lb)
        if matches >= min_ov and matches / len(cons) >= min_id:
            return c1[:len(c1)-ov+tpos] + cons + c2[hend:]
    return c1 + 'N'*unknown + c2

def gen_scaffold(seed, n, prefix):
    rnd = random.Random(seed); cases = []; exp = []
    for _ in range(n):
        g = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(120, 180)))
        ov = rnd.randint(18, 45); p = rnd.randint(30, len(g) - ov - 20)
        c1 = g[:p+ov]; c2 = g[p:]
        c2 = mutate(rnd, c2[:ov], rnd.choice([0.02, 0.05, 0.1])) + c2[ov:]
        gap = -(ov + rnd.choice([0, 0, 0, 1, -1, 2]))
        cases.append({"c1": c1, "c2": c2, "gap": gap}); exp.append(scaffold2(c1, c2, gap))
    json.dump(cases, open(prefix + ".scases.json", "w")); json.dump(exp, open(prefix + ".sexp.json", "w"))

def compare(prefix):
    cases = json.load(open(prefix + ".cases.json")); exp = json.load(open(prefix + ".exp.json")); got = json.load(open(prefix + ".got.json"))
    st = dict(n=len(cases), emboss_score=0, emboss_aln=0, merged=0, bio_allfree_ge=0, bio_allfree_eq=0,
              abyss_score_eq=0, abyss_aln_eq=0, abyss_cs_lt=0, abyss_none_both=0, bio_sp_eq=0, abyss_cs_gt=0)
    bad = []
    for c, e, g in zip(cases, exp, got):
        if abs(g["score"] - e["emboss_score"]) < 1e-6: st["emboss_score"] += 1
        else: bad.append(("emboss_score", c, e["emboss_score"], g["score"]))
        if g["alnA"] == e["emboss_a"] and g["alnB"] == e["emboss_b"] and g["startA"] == e["start1"] and g["startB"] == e["start2"]: st["emboss_aln"] += 1
        if g["merged"].upper() == e["merged"]: st["merged"] += 1
        elif g["alnA"] == e["emboss_a"] and g["alnB"] == e["emboss_b"]: bad.append(("merged-same-aln", c))
        if e["bio_allfree"] >= g["score"] - 1e-6: st["bio_allfree_ge"] += 1
        if abs(e["bio_allfree"] - g["score"]) < 1e-6: st["bio_allfree_eq"] += 1
        ab = e["abyss"]
        if ab is None and g["sp"] is None: st["abyss_none_both"] += 1
        elif ab is not None and g["sp"] is not None:
            if abs(ab[0] - g["sp"]["score"]) < 1e-6: st["abyss_score_eq"] += 1
            elif g["sp"]["score"] > ab[0]: st["abyss_cs_gt"] += 1
            else: st["abyss_cs_lt"] += 1; bad.append(("abyss_cs_lt", c, ab[0], g["sp"]["score"]))
            if ab[2] == g["sp"]["alnA"] and ab[3] == g["sp"]["alnB"]: st["abyss_aln_eq"] += 1
        noN = 'N' not in c['a'] and 'N' not in c['b']   # Biopython scores N as an ordinary mismatch (EDNAFULL/ABySS do not)
        if noN:
            st['noN'] = st.get('noN', 0) + 1
            if abs(e['bio_allfree'] - g['score']) < 1e-6: st['noN_bio_allfree_eq'] = st.get('noN_bio_allfree_eq', 0) + 1
            # Biopython's free-overhang model also admits the empty overlap (score 0): expected = max(0, score)
            if g['spStrict'] is not None and abs(e['bio_sp'] - max(0.0, g['spStrict'])) < 1e-6: st['noN_bio_sp_eq'] = st.get('noN_bio_sp_eq', 0) + 1
            elif g['spStrict'] is None and e['bio_sp'] == 0: st['noN_bio_sp_eq'] = st.get('noN_bio_sp_eq', 0) + 1
    print(st); print(len(bad), "flagged"); [print(b) for b in bad[:8]]

if __name__ == "__main__":
    if sys.argv[1] == "sgen": gen_scaffold(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == "gen": gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else: compare(sys.argv[2])
