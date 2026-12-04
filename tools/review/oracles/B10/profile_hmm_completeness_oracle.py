#!/usr/bin/env python3
"""Independent oracle for B10 R1-WP22b (A11-1): Plan7 domain HMM coordinates + BUSCO hmmer.py classification.

Pure Python (no numpy / pyhmmer / HMMER binary). Part 1 re-derives, from a HMMER3 text profile, the unihit Forward /
Backward (log space, HMMER local-entry parameterisation), posterior decoding and the optimal-accuracy (OA) alignment
(generic_optacc.c semantics) of a given envelope and returns hmm from/to + ali from/to. Part 2 is a transcription of
BUSCO busco_tools/hmmer.py (parse_hmmer_output, sum_hmm_len, _sort_matches odb10, _remove_duplicates,
_remove_low_scoring_matches, consolidate_busco_lists) operating on plain dicts exactly as the Python original.
"""
import json, math, sys
from collections import defaultdict

AA = "ACDEFGHIKLMNPQRSTVWY"
BG = [0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
      0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
      0.0540687, 0.0673417, 0.0114135, 0.0304133]
NEG = float("-inf")
FLT_MIN = 1.17549435e-38


def lse(a, b):
    if a == NEG: return b
    if b == NEG: return a
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def parse_hmm(text):
    lines = text.splitlines()
    M = int([l for l in lines if l.startswith("LENG")][0].split()[1])
    i = next(n for n, l in enumerate(lines) if l.startswith("HMM "))
    i += 2
    if lines[i].split()[0] == "COMPO": i += 1
    num = lambda t: NEG if t == "*" else -float(t)  # -ln p; '*' = p 0
    trans = [None] * (M + 1); mat = [None] * (M + 1)
    i += 1  # insert-0 emission line
    trans[0] = [num(t) for t in lines[i].split()[:7]]; i += 1
    for k in range(1, M + 1):
        f = lines[i].split(); assert int(f[0]) == k
        mat[k] = [num(t) for t in f[1:21]]
        trans[k] = [num(t) for t in lines[i + 2].split()[:7]]
        i += 3
    return M, mat, trans


def local_entry(M, trans):
    occ = [0.0] * (M + 1)
    occ[1] = math.exp(trans[0][1]) + math.exp(trans[0][0])
    for k in range(2, M + 1):
        occ[k] = occ[k - 1] * (math.exp(trans[k - 1][0]) + math.exp(trans[k - 1][1])) + (1 - occ[k - 1]) * math.exp(trans[k - 1][5])
    z = sum(occ[k] * (M - k + 1) for k in range(1, M + 1))
    return [NEG] + [math.log(occ[k] / z) for k in range(1, M + 1)]


def oa_alignment(text, env_seq, config_len):
    """Unihit Forward/Backward over env_seq (model length config_len), posteriors, OA fill + traceback."""
    M, mat, tr = parse_hmm(text)
    bm = local_entry(M, tr)
    L = len(env_seq)
    x = [AA.index(c) for c in env_seq]
    emis = lambda k, a: mat[k][a] - math.log(BG[a])
    pmove = 2.0 / (config_len + 2.0)
    xl, xm = math.log(1 - pmove), math.log(pmove)
    F = lambda: [[NEG] * (M + 2) for _ in range(L + 2)]
    fM, fI, fD, bM, bI, bD = F(), F(), F(), F(), F(), F()
    fN = [NEG] * (L + 2); fB = [NEG] * (L + 2); fC = [NEG] * (L + 2); fE = [NEG] * (L + 2)
    bN = [NEG] * (L + 2); bB = [NEG] * (L + 2); bC = [NEG] * (L + 2); bE = [NEG] * (L + 2)
    fN[0] = 0.0; fB[0] = xm
    for i in range(1, L + 1):
        e = NEG
        for k in range(1, M + 1):
            pred = NEG
            if k > 1:
                pred = lse(pred, fM[i-1][k-1] + tr[k-1][0]); pred = lse(pred, fI[i-1][k-1] + tr[k-1][3]); pred = lse(pred, fD[i-1][k-1] + tr[k-1][5])
            pred = lse(pred, fB[i-1] + bm[k])
            fM[i][k] = pred + emis(k, x[i-1])
            if k < M:
                fI[i][k] = lse(fM[i-1][k] + tr[k][1], fI[i-1][k] + tr[k][4])
            if k > 1:
                fD[i][k] = lse(fM[i][k-1] + tr[k-1][2], fD[i][k-1] + tr[k-1][6])
            e = lse(e, fM[i][k]); e = lse(e, fD[i][k])
        fE[i] = e; fC[i] = lse(fC[i-1] + xl, e); fN[i] = fN[i-1] + xl; fB[i] = fN[i] + xm
    total = fC[L] + xm
    bC[L] = xm; bE[L] = bC[L]
    for k in range(M, 0, -1):
        bM[L][k] = bE[L]; bD[L][k] = bE[L]
        if k < M:
            bM[L][k] = lse(bE[L], bD[L][k+1] + tr[k][2]); bD[L][k] = lse(bE[L], bD[L][k+1] + tr[k][6])
    for i in range(L - 1, 0, -1):
        b = NEG
        for k in range(1, M + 1): b = lse(b, bM[i+1][k] + bm[k] + emis(k, x[i]))
        bB[i] = b; bC[i] = bC[i+1] + xl; bE[i] = bC[i]; bN[i] = lse(bN[i+1] + xl, b + xm)
        for k in range(M, 0, -1):
            if k == M: bM[i][k] = bE[i]; bD[i][k] = bE[i]; continue
            m1 = emis(k + 1, x[i])
            bM[i][k] = lse(lse(bM[i+1][k+1] + tr[k][0] + m1, bI[i+1][k] + tr[k][1]), lse(bE[i], bD[i][k+1] + tr[k][2]))
            bI[i][k] = lse(bM[i+1][k+1] + tr[k][3] + m1, bI[i+1][k] + tr[k][4])
            bD[i][k] = lse(bM[i+1][k+1] + tr[k][5] + m1, lse(bD[i][k+1] + tr[k][6], bE[i]))
    pp = lambda f, b: 0.0 if f + b == NEG else math.exp(f + b - total)
    # OA
    ppM = [[pp(fM[i][k], bM[i][k]) for k in range(M + 2)] for i in range(L + 2)]
    ppI = [[pp(fI[i][k], bI[i][k]) if k < M else 0.0 for k in range(M + 2)] for i in range(L + 2)]
    ppN = [0.0] + [pp(fN[i-1] + xl, bN[i]) for i in range(1, L + 1)]
    ppC = [0.0] + [pp(fC[i-1] + xl, bC[i]) for i in range(1, L + 1)]
    td = lambda k, t: FLT_MIN if tr[k][t] == NEG else 1.0
    mul = lambda t, v: v if t == 1.0 else t * v
    oM, oI, oD = F(), F(), F()
    xN = [NEG] * (L + 2); xB = [NEG] * (L + 2); xE = [NEG] * (L + 2); xC = [NEG] * (L + 2)
    xN[0] = 0.0; xB[0] = 0.0
    for i in range(1, L + 1):
        for k in range(1, M + 1):
            c = [mul(td(k-1, 0), oM[i-1][k-1] + ppM[i][k]), mul(td(k-1, 3), oI[i-1][k-1] + ppM[i][k]),
                 mul(td(k-1, 5), oD[i-1][k-1] + ppM[i][k]), xB[i-1] + ppM[i][k]]
            oM[i][k] = max(max(c[0], c[1]), max(c[2], c[3]))
            if k < M:
                xE[i] = max(xE[i], oM[i][k])
                oI[i][k] = max(mul(td(k, 1), oM[i-1][k] + ppI[i][k]), mul(td(k, 4), oI[i-1][k] + ppI[i][k]))
            oD[i][k] = max(mul(td(k-1, 2), oM[i][k-1]), mul(td(k-1, 6), oD[i][k-1]))
        xE[i] = max(xE[i], max(oM[i][M], oD[i][M]))
        xC[i] = max(xC[i-1] + ppC[i], xE[i]); xN[i] = xN[i-1] + ppN[i]; xB[i] = xN[i]
    # traceback
    tr_ = [("C", 0, L)]; i, k, sp = L, 0, "C"
    while sp != "S":
        if sp == "M":
            p = [mul(td(k-1, 0), oM[i-1][k-1]), mul(td(k-1, 3), oI[i-1][k-1]), mul(td(k-1, 5), oD[i-1][k-1]), xB[i-1]]
            sc = "MIDB"[max(range(4), key=lambda j: (p[j], -j))]; k -= 1; i -= 1
        elif sp == "D":
            sc = "M" if mul(td(k-1, 2), oM[i][k-1]) >= mul(td(k-1, 6), oD[i][k-1]) else "D"; k -= 1
        elif sp == "I":
            sc = "M" if mul(td(k, 1), oM[i-1][k]) >= mul(td(k, 4), oI[i-1][k]) else "I"; i -= 1
        elif sp == "N": sc = "S" if i == 0 else "N"
        elif sp == "C": sc = "C" if xC[i-1] + ppC[i] > xE[i] else "E"
        elif sp == "E":
            mx, sc, km = NEG, None, -1
            for kk in range(1, M + 1):
                if oM[i][kk] >= mx: mx, sc, km = oM[i][kk], "M", kk
                if oD[i][kk] > mx: mx, sc, km = oD[i][kk], "D", kk
            k = km
        elif sp == "B": sc = "N"
        tr_.append((sc, k, i))
        if sc in "NC" and sc == sp: i -= 1
        sp = sc
    tr_.reverse()
    ms = [t for t in tr_ if t[0] == "M"]
    return {"ali_from": ms[0][2], "ali_to": ms[-1][2], "hmm_from": ms[0][1], "hmm_to": ms[-1][1],
            "states": "".join(t[0] for t in tr_[tr_.index(ms[0]):len(tr_) - tr_[::-1].index(ms[-1])] if t[0] in "MID")}


# ---------------- BUSCO hmmer.py transcription (dict based) ----------------
def sum_hmm_len(hmm_coords):
    used = []
    for region in sorted(hmm_coords, key=lambda r: r[0]):
        for u in used:
            if u[0] <= region[0] <= u[1]:
                if region[1] > u[1]: u[1] = region[1]
                break
        else:
            used.append(list(region))
    return sum(r[1] - r[0] + 1 for r in used)


def get_gene_id(target, proteins):
    if proteins: return target
    parts = target.split("|")
    return "|".join(parts[1:-1]) if len(parts) > 2 else parts[-2]


def check_overlap(matched, gene2):
    c2, co2 = gene2.rsplit(":", 1)
    for g1 in matched:
        c1, co1 = g1.rsplit(":", 1)
        if c1 != c2: continue
        s1, e1 = map(int, co1.split("-")); s2, e2 = map(int, co2.split("-"))
        if e2 - s2 > e1 - s1: s1, e1, s2, e2 = s2, e2, s1, e1
        if s1 <= s2 <= e1 or s1 <= e2 <= e1: return True
    return False


def parse_rows(rows, cut, proteins):
    by = defaultdict(list)
    for r in rows: by[r["target"]].append(r)
    lens, scs = {}, {}
    for t, l in by.items():
        mx = max(r["score"] for r in l)
        lens[t] = sum_hmm_len([(r["hf"], r["ht"]) for r in l if r["score"] == mx]); scs[t] = mx
    order = sorted(sorted(by), key=lambda x: (-lens[x], -scs[x]))
    records, matched, processed = {}, [], []
    for t in order:
        hits = by[t]; gid = get_gene_id(t, proteins); score = hits[0]["score"]
        if not proteins and t not in processed and check_overlap(matched, gid): continue
        if score < cut["score"]: continue
        records.setdefault(gid, []).append({"hml": lens[t], "score": score, "orig": t})
        if gid not in matched: matched.append(gid); processed.append(t)
    return records


def sort_matches(records, cut):
    comp, vl, fr, mc, mv, mf = {}, {}, {}, {}, {}, {}
    for gid, rec in records.items():
        for orig in dict.fromkeys(r["orig"] for r in rec):
            sub = [r for r in rec if r["orig"] == orig]
            zeta = (cut["length"] - sub[0]["hml"]) / cut["sigma"]
            if -2 <= zeta <= 2: d, m = comp, mc
            elif zeta < -2: d, m = vl, mv
            else: d, m = fr, mf
            d.setdefault(gid, []).append({"bitscore": sub[0]["score"]})
            m.setdefault(gid, []).append("Q")
    return comp, vl, fr, mc, mv, mf


class Busco:
    def __init__(self): 
        self.c, self.v, self.f = {}, {}, {}; self.mc, self.mv, self.mf = {}, {}, {}; self.used = set()
    def add(self, q, res):
        comp, vl, fr, mc, mv, mf = res
        if comp: self.c[q] = comp
        if vl: self.v[q] = vl
        if fr: self.f[q] = fr
        for big, small in ((self.mc, mc), (self.mv, mv), (self.mf, mf)):
            for g, l in small.items(): big.setdefault(g, []).extend([q] * len(l))
    def upd(self, d):
        for e in d.values():
            for g in e: self.used.add(g)
    def lower(self, d, matched, higher):
        for b in list(d):
            matches = d[b]
            if b in higher:
                d.pop(b)
                for g in matches:
                    matched[g] = [x for x in matched[g] if x != b]
                    if not matched[g]: matched.pop(g)
                continue
            for g in list(matches):
                if g in self.used:
                    d[b].pop(g); matched[g] = [x for x in matched[g] if x != b]
                    if not d[b]: d.pop(b)
                    if not matched[g]: matched.pop(g)
    def remaining(self, d, matched):
        rm = []
        for g, buscos in matched.items():
            if len(buscos) > 1:
                bs, bm = [], []
                for b in buscos:
                    if b not in bm:
                        for m in d[b][g]: bs.append(m["bitscore"])
                        bm.append(b)
                if len(set(buscos)) == 1: continue
                bi = max(range(len(bs)), key=bs.__getitem__)
                bl = [x for x in buscos if x != bm[bi]]
                for dup in list(set(bl)):
                    d[dup].pop(g)
                    if not d[dup]: d.pop(dup)
                    rm.append((g, dup))
        for g, b in rm:
            matched[g].remove(b)
            if not matched[g]: matched.pop(g)
    def low(self, d, matched):
        empty = []
        for b, matches in d.items():
            if len(matches) > 1:
                mx = max(m["bitscore"] for ms in matches.values() for m in ms)
                for g in list(matches):
                    mi = matches[g]
                    for ind in sorted([i for i, m in enumerate(mi) if m["bitscore"] < 0.85 * mx], reverse=True): del mi[ind]
                    if not mi: empty.append((b, g))
        for b, g in empty:
            d[b].pop(g); matched[g].remove(b)
            if not matched[g]: matched.pop(g)


def busco_classify(per_profile, cutoffs, all_ids, proteins):
    s = Busco()
    for q, rows in per_profile: s.add(q, sort_matches(parse_rows(rows, cutoffs[q], proteins), cutoffs[q]))
    s.upd(s.c); s.lower(s.v, s.mv, set(s.c)); s.upd(s.v); s.lower(s.f, s.mf, set(s.c) | set(s.v))
    s.remaining(s.c, s.mc); s.remaining(s.v, s.mv); s.remaining(s.f, s.mf)
    s.low(s.c, s.mc); s.low(s.v, s.mv); s.low(s.f, s.mf)
    single, multi, frag = {}, {}, {}
    for d in (s.c, s.v):
        for b, g in d.items():
            (single if len(g) == 1 else multi)[b] = g
    for b, g in s.f.items(): frag[b] = g
    return {"single": sorted(single), "duplicated": sorted(multi), "fragmented": sorted(frag),
            "missing": sorted(set(all_ids) - set(single) - set(multi) - set(frag))}


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "oa":   # stdin: jsonl {seq, env_from, env_to, n}; argv[2] = hmm file
        text = open(sys.argv[2]).read()
        for line in sys.stdin:
            c = json.loads(line)
            sub = c["seq"][c["env_from"] - 1:c["env_to"]]
            r = oa_alignment(text, sub, len(c["seq"]))
            r["ali_from"] += c["env_from"] - 1; r["ali_to"] += c["env_from"] - 1
            print(json.dumps({**c, **r}))
    elif cmd == "busco":  # stdin jsonl {profiles:[{id,rows,score,length,sigma}], proteins:bool}
        for line in sys.stdin:
            c = json.loads(line)
            cut = {p["id"]: {"score": p["score"], "length": p["length"], "sigma": p["sigma"]} for p in c["profiles"]}
            print(json.dumps({**c, "expect": busco_classify([(p["id"], p["rows"]) for p in c["profiles"]], cut, [p["id"] for p in c["profiles"]], c["proteins"])}))
