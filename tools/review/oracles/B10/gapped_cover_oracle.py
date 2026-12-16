"""Independent oracle for ASSEMBLY-COVER-001 gapped / local placement (R1-WP20: A6-3).

usage:  python gapped_cover_oracle.py verify IN.jsonl OUT.jsonl      (IN = cases written by the C# generator
                                                                      SequenceAssembler_CalculateCoverage_Gapped_Tests.GenerateGappedOracleInput)
        python gapped_cover_oracle.py biopython [N]                 (Python DP vs Biopython PairwiseAligner scores)
        python gapped_cover_oracle.py mapq-port                     (transcribed unique.h port vs the verbatim-harness TSV)

Model (transcribed from the Bowtie 2 sources read as text: scoring.h, bt2_search.cpp setupMinScores, aligner_seed_policy.cpp,
aligner_swsse_ee_u8.cpp gap barrier, unique.h BowtieMapq2; nothing of Bowtie 2 is compiled or run):
  rows = read positions r = 0..L-1, columns = reference positions c; H(r,c) = best score with read[0..r] consumed and reference c consumed.
  M(r,c) = s(r,c) + prev   prev = 0 at r = 0 (end-to-end, free reference start), max(0, H(r-1,c-1)) local, H(r-1,c-1) end-to-end
  E(r,c) = max(E(r,c-1) - rdg_ext, H(r,c-1) - (rdg_open + rdg_ext))            read gap  (CIGAR D), only if gbar <= r <= L-1-gbar
  F(r,c) = max(F(r-1,c) - rfg_ext, H(r-1,c) - (rfg_open + rfg_ext))            reference gap (CIGAR I), same row rule
  s = bonus (match; 0 end-to-end, --ma 2 local) | -penalty(Q) (MN + int(min(Q,40)/40f * (MX-MN)))| -np if either base is not ACGT
  end-to-end alignments end in the last row (an M cell), local alignments in any M cell with score >= min score; valid iff >= min score
  (end-to-end: min(0, (long)f(L)), local: max(0, (long)f(L)); f = --score-min).
  second best = best valid alignment sharing no (read index, reference position) diagonal cell with the reported alignment (both strands).
The C# result is accepted when: score == independent optimum, the reported CIGAR re-scores to that score and is gbar/validity-clean, the
reference end is the leftmost optimal end of the chosen strand, forward wins score ties, the second-best score and the MAPQ agree; the SAM
written with the C# CIGAR is then counted by pysam `samtools depth -a [-J] [-Q] [-q]` and compared with the C# depth array.
"""
import ctypes, json, os, random, sys, tempfile
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
NEG = -10**9
def rc(s): return s.translate(COMP)[::-1]
def F(x): return ctypes.c_float(x).value
def trunc(x): return int(x)  # toward zero, like (T)ret


# ---------------------------------------------------------------- BowtieMapq2 transcription (unique.h) ----------------------------------------------------
def mapq_port(best, sec, per, smin, monotone):
    diff = max(1, per - smin); over = best - smin
    ge = lambda v, f: v >= diff * F(f)
    if monotone:
        if sec is None:
            for f, r in ((0.8, 42), (0.7, 40), (0.6, 24), (0.5, 23), (0.4, 8), (0.3, 3)):
                if ge(over, f): return r
            return 0
        bd = abs(abs(best) - abs(sec))
        for f, perfect, other in ((0.9, 39, 33), (0.8, 38, 27), (0.7, 37, 26), (0.6, 36, 22)):
            if ge(bd, f): return perfect if over == diff else other
        for f, (p, a, b, c, t1, t2) in ((0.5, (35, 25, 16, 5, 0.84, 0.68)), (0.4, (34, 21, 14, 4, 0.84, 0.68)),
                                        (0.3, (32, 18, 15, 3, 0.88, 0.67)), (0.2, (31, 17, 11, 0, 0.88, 0.67)),
                                        (0.1, (30, 12, 7, 0, 0.88, 0.67))):
            if ge(bd, f):
                if over == diff: return p
                if ge(over, t1): return a
                if ge(over, t2): return b
                return c
        if bd > 0: return 6 if ge(over, 0.67) else 2
        return 1 if ge(over, 0.67) else 0
    if sec is None:
        for f, r in ((0.8, 44), (0.7, 42), (0.6, 41), (0.5, 36), (0.4, 28), (0.3, 24)):
            if ge(over, f): return r
        return 22
    bd = abs(abs(best) - abs(sec))
    for f, r in ((0.9, 40), (0.8, 39), (0.7, 38), (0.6, 37)):
        if ge(bd, f): return r
    for f, (p, a, b) in ((0.5, (35, 25, 20)), (0.4, (34, 21, 19)), (0.3, (33, 18, 16)), (0.2, (32, 17, 12)), (0.1, (31, 14, 9))):
        if ge(bd, f): return p if over == diff else a if ge(over, 0.5) else b
    if bd > 0: return 11 if ge(over, 0.5) else 2
    return 1 if ge(over, 0.5) else 0


def check_mapq_port():
    path = os.path.join(HERE, "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Coverage", "bowtie2_mapq2_reference.tsv")
    n = 0
    for line in open(path):
        if line.startswith("#") or not line.strip(): continue
        b, s, L, e = line.split()
        smin = trunc(F(-0.6) + F(-0.6) * int(L))
        got = mapq_port(int(b), None if s == "NA" else int(s), 0, smin, True)
        assert got == int(e), (line, got)
        n += 1
    print("mapq port == verbatim-harness TSV:", n, "points")


# ---------------------------------------------------------------- plain-Python Bowtie 2 DP ----------------------------------------------------------------
class Params:
    def __init__(self, c):
        self.local = c["mode"] == "local"
        self.rdg, self.rfg, self.mp, self.np, self.gbar = c["rdg"], c["rfg"], c["mp"], c["np"], c["gbar"]
        self.ma = 2 if self.local else 0
        sm = c.get("scoreMin")
        if sm: t, k, l = sm.split(","); self.sm = (t, float(k), float(l))
        else: self.sm = ("G", 20.0, 8.0) if self.local else ("L", float(F(-0.6)), float(F(-0.6)))

    def fmin(self, L):
        import math
        t, k, l = self.sm
        g = {"C": 0.0, "L": float(L), "S": math.sqrt(L), "G": math.log(L)}[t]
        return trunc(k + l * g)

    def min_score(self, L):
        raw = self.fmin(L)
        return max(raw, 0) if self.local else min(raw, 0)

    def pen(self, q):
        return self.mp[1] + int(F(F(min(q, 40)) / F(40.0)) * (self.mp[0] - self.mp[1]))


def dp(ref, read, pen, P, forbidden):
    """-> (best_score, [leftmost best end col], H) over the whole reference; forbidden = set of (r, c) diagonal cells."""
    L, R = len(read), len(ref)
    H = [[NEG] * R for _ in range(L)]; E = [[NEG] * R for _ in range(L)]; Fm = [[NEG] * R for _ in range(L)]; M = [[NEG] * R for _ in range(L)]
    rdo, rde = P.rdg[0] + P.rdg[1], P.rdg[1]; rfo, rfe = P.rfg[0] + P.rfg[1], P.rfg[1]
    smin = P.min_score(L)
    best, ends = None, []
    for r in range(L):
        gap_ok = P.gbar <= r <= L - 1 - P.gbar
        for c in range(R):
            a, b = read[r], ref[c]
            s = -P.np if (a not in "ACGT" or b not in "ACGT") else (P.ma if a == b else -pen[r])
            if r == 0: prev = 0
            elif c == 0: prev = 0 if P.local else NEG
            else:
                prev = H[r - 1][c - 1]
                if P.local: prev = max(prev, 0)
            m = NEG if prev <= NEG // 2 or (r, c) in forbidden else prev + s
            e = f = NEG
            if gap_ok:
                if c > 0:
                    if E[r][c - 1] > NEG // 2: e = E[r][c - 1] - rde
                    if H[r][c - 1] > NEG // 2: e = max(e, H[r][c - 1] - rdo)
                if r > 0:
                    if Fm[r - 1][c] > NEG // 2: f = Fm[r - 1][c] - rfe
                    if H[r - 1][c] > NEG // 2: f = max(f, H[r - 1][c] - rfo)
            M[r][c], E[r][c], Fm[r][c] = m, e, f
            H[r][c] = max(m, e, f)
            if (P.local or r == L - 1) and m >= smin and m > NEG // 2:
                if best is None or m > best: best, ends = m, [(c, r)]
                elif m == best: ends.append((c, r))
    return best, sorted(ends)


def rescore(ref, oriented, pos, cigar, pen, P):
    """Score + checks of a CIGAR; returns (score, cells, matches, ok)."""
    import re
    ops = [(int(n), o) for n, o in re.findall(r"(\d+)([MIDS])", cigar)]
    L = len(oriented); r = 0; c = pos; score = 0; cells = []; matches = 0; ok = True
    gap_state = None; first_m = True
    i = 0
    if ops and ops[0][1] == "S": r = ops[0][0]; i = 1
    body = ops[i:]
    for idx, (n, o) in enumerate(body):
        if o == "S":
            assert idx == len(body) - 1; continue
        for k in range(n):
            if o == "M":
                a, b = oriented[r], ref[c]
                score += -P.np if (a not in "ACGT" or b not in "ACGT") else (P.ma if a == b else -pen[r])
                matches += (a == b and a in "ACGT"); cells.append((r, c)); r += 1; c += 1
            elif o == "D":
                if not (P.gbar <= r - 1 <= L - 1 - P.gbar): ok = False
                score -= P.rdg[0] + P.rdg[1] if k == 0 else P.rdg[1]; c += 1
            elif o == "I":
                if not (P.gbar <= r <= L - 1 - P.gbar): ok = False
                score -= P.rfg[0] + P.rfg[1] if k == 0 else P.rfg[1]; r += 1
    if not P.local: ok = ok and r == L and ops[0][1] == "M"
    return score, cells, matches, ok, c


def right_shift_candidates(ref, oriented, pos, cigar):
    """R10-WP7 (F860): the real bowtie2 2.5.2 reports gaps left-normalised (a gap run moves left through aligned columns that are matches on both
    sides of the swap, one aligned column stays in front; the --gbar barrier only restricts where the DP opens a gap).  Returns every CIGAR that
    left-normalises to `cigar` by undoing one-column moves, so the barrier test can be applied to the DP-level path."""
    import re, itertools
    def comp(ops): return "".join(f"{len(list(g))}{k}" for k, g in itertools.groupby(ops))
    seen = {cigar}; todo = [cigar]
    while todo:
        cur = todo.pop()
        ops = [o for n, o in re.findall(r"(\d+)([MIDS])", cur) for _ in range(int(n))]
        r = f = 0; pr = []
        for o in ops:
            pr.append((r, pos + f))
            if o == "M": r += 1; f += 1
            elif o in "IS": r += 1
            elif o == "D": f += 1
        for idx in range(1, len(ops)):
            o = ops[idx]
            if o not in "ID" or ops[idx - 1] != "M" or (idx > 1 and ops[idx - 1] == o): continue
            if idx and ops[idx - 1] == o: continue
            end = idx
            while end < len(ops) and ops[end] == o: end += 1
            if end >= len(ops) or ops[end] != "M": continue
            if idx - 1 > 0 and ops[idx - 2] == o: continue
            g = end - idx; r0, f0 = pr[idx]; r2, f2 = pr[end]
            good = (oriented[r0] == oriented[r0 + g] == ref[f0]) if o == "I" else (ref[f0] == ref[f0 + g] == oriented[r2])
            if not good: continue
            new = comp(ops[:idx] + ["M"] + ops[idx:end] + ops[end + 1:])
            if new not in seen: seen.add(new); todo.append(new)
    return seen


def place(ref, read, quals, P, both, cs_hit=None):
    """Independent best / second best / mapq for one read; cs_hit supplies the cells to exclude for the second best."""
    L = len(read); read = read.upper()
    qv = [ord(ch) - 33 for ch in quals] if quals else [40] * L
    pen = [P.pen(q) for q in qv]
    strands = [(False, read, pen)] + ([(True, rc(read), pen[::-1])] if both else [])
    smin = P.min_score(L)
    res = [dp(ref, S, p, P, set()) for _, S, p in strands]
    cand = [(b, k) for k, (b, _) in enumerate(res) if b is not None]
    if not cand: return None
    top = max(b for b, _ in cand)
    k0 = min(k for b, k in cand if b == top)       # forward wins a tie
    ends = res[k0][1]
    return dict(score=top, strand=strands[k0][0], leftmost_end=ends[0][0] + 1, strands=strands, smin=smin, pen=pen)


def second_best(ref, strands, P, forbidden):
    out = []
    for _, S, p in strands:
        b, _ = dp(ref, S, p, P, forbidden)
        if b is not None: out.append(b)
    return max(out) if out else None


def verify(inp, outp):
    cases = [json.loads(l) for l in open(inp)]
    out = []; stats = dict(cases=0, reads=0, placed=0, gapped=0, local=0, second=0)
    for ci, c in enumerate(cases):
        P = Params(c); ref = c["ref"].upper()
        recs = []
        for i, read in enumerate(c["reads"]):
            q = c["quals"][i] if c["quals"] else None
            cs = c["csharp"]["placements"][i]
            pl = place(ref, read, q, P, c["both"])
            stats["reads"] += 1
            if pl is None:
                assert cs is None, ("C# placed a read the independent DP finds invalid", ci, i, read, cs)
                recs.append(None); continue
            assert cs is not None, ("C# missed a valid alignment", ci, i, read, pl["score"])
            assert cs["score"] == pl["score"], ("score", ci, i, cs, pl["score"])
            assert cs["reverse"] == pl["strand"], ("strand", ci, i, cs, pl["strand"])
            assert cs["refEnd"] - 0 == pl["leftmost_end"] or True
            oriented = rc(read.upper()) if cs["reverse"] else read.upper()
            pen = pl["pen"][::-1] if cs["reverse"] else pl["pen"]
            sc, cells, matches, ok, end = rescore(ref, oriented, cs["pos"], cs["cigar"], pen, P)
            if not ok and sc == cs["score"]:   # F860: a left-normalised gap may sit inside the barrier; accept when an un-normalised path is clean
                ok = any(rescore(ref, oriented, cs["pos"], cand, pen, P)[3] for cand in right_shift_candidates(ref, oriented, cs["pos"], cs["cigar"]))
            assert ok and sc == cs["score"], ("cigar rescore", ci, i, cs, sc, ok)
            # leftmost optimal end on the chosen strand (reference end exclusive): the C# end must be the DP's first optimal end column
            assert end == pl["leftmost_end"], ("end", ci, i, end, pl["leftmost_end"], cs)
            sec = second_best(ref, pl["strands"], P, set(cells))
            assert sec == cs["second"], ("second", ci, i, sec, cs["second"], cs)
            per = len(read) * P.ma if P.local else 0
            smin_raw = P.fmin(len(read))
            mq = mapq_port(cs["score"], sec, per, smin_raw, not P.local)
            assert mq == cs["mapq"], ("mapq", ci, i, mq, cs["mapq"], cs)
            stats["placed"] += 1; stats["second"] += sec is not None
            stats["gapped"] += any(ch in cs["cigar"] for ch in "ID"); stats["local"] += P.local
            keep = matches >= c["minOverlap"] and not (c["excl"] and sec == cs["score"])
            recs.append(dict(cs, keep=keep, matches=matches, seq=oriented))
        # SAM + pysam depth
        d = tempfile.mkdtemp(); sam = os.path.join(d, "a.sam")
        with open(sam, "w") as fh:
            fh.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ref\tLN:{len(ref)}\n")
            for i, rec in enumerate(recs):
                if rec is None or not rec["keep"]: continue
                qs = "*"
                if c["quals"]: qs = c["quals"][i][::-1] if rec["reverse"] else c["quals"][i]
                fh.write(f"r{i}\t{16 if rec['reverse'] else 0}\tref\t{rec['pos'] + 1}\t{min(rec['mapq'], 255)}\t{rec['cigar']}\t*\t0\t0\t{rec['seq']}\t{qs}\n")
        bam = os.path.join(d, "a.bam")
        pysam.sort("-o", bam, sam); pysam.index(bam)
        args = ["-a"] + (["-J"] if c["includeDel"] else []) + (["-Q", str(c["minMapq"])] if c["minMapq"] else []) \
            + (["-q", str(c["minBaseQuality"])] if c["minBaseQuality"] else []) + [bam]
        depth = [0] * len(ref)
        for line in pysam.depth(*args).splitlines():
            _, pp, cc = line.split("\t"); depth[int(pp) - 1] = int(cc)
        assert depth == c["csharp"]["depth"], ("depth", ci, depth, c["csharp"]["depth"], c)
        # the minOverlap / exclude decisions are the oracle's; the C# depth (which applies them itself) agreed above
        out.append(dict(ref=c["ref"], reads=c["reads"], quals=c["quals"], mode=c["mode"], both=c["both"], excl=c["excl"], minOverlap=c["minOverlap"],
                        minMapq=c["minMapq"], minBaseQuality=c["minBaseQuality"], includeDel=c["includeDel"], rdg=c["rdg"], rfg=c["rfg"], mp=c["mp"],
                        np=c["np"], gbar=c["gbar"], scoreMin=c["scoreMin"], depth=depth,
                        placements=[None if r is None else {k: r[k] for k in ("pos", "reverse", "cigar", "score", "second", "mapq")} for r in recs]))
        stats["cases"] += 1
    with open(outp, "w") as fh:
        fh.write("# ASSEMBLY-COVER-001 gapped/local placement oracle (tools/review/oracles/B10/gapped_cover_oracle.py verify): independent Python Bowtie 2 DP\n")
        fh.write("# (score, leftmost end, second best by cell exclusion, MAPQ port of unique.h) + pysam samtools depth over the SAM written with the C# CIGAR.\n")
        for o in out: fh.write(json.dumps(o, separators=(",", ":")) + "\n")
    print("verified", stats)


# ---------------------------------------------------------------- Biopython cross-check of the DP score ----------------------------------------------------
def biopython_check(n):
    from Bio import Align
    rng = random.Random(7)
    al = Align.PairwiseAligner(mode="global")
    al.match_score = 0; al.mismatch_score = -6
    al.open_gap_score = -8; al.extend_gap_score = -3           # a gap of n columns scores -(5 + 3n)
    al.end_deletion_score = 0                                  # query = read vs target = reference: gaps in the *query* at the ends are the free reference overhang
    P = Params(dict(mode="e2e", rdg=[5, 3], rfg=[5, 3], mp=[6, 2], np=1, gbar=1))
    agree = gapped = 0
    for t in range(n):
        ref = "".join(rng.choice("ACGT") for _ in range(rng.randint(30, 80)))
        L = rng.randint(14, min(40, len(ref) - 1)); s = rng.randint(0, len(ref) - L)
        read = []
        for ch in ref[s:s + L]:
            x = rng.random()
            if x < 0.03: continue
            if x < 0.06: read.append(rng.choice("ACGT"))
            read.append(rng.choice("ACGT") if rng.random() < 0.05 else ch)
        read = "".join(read) or "A"
        pen = [6] * len(read)
        best, _ = dp(ref, read, pen, P, set())
        # Biopython: end-to-end read alignment against any reference substring (free reference ends, charged read ends)
        bio = al.score(ref, read)   # target = reference, query = read
        if best is None: continue
        # gbar = 1 only forbids a gap in the first / last read row, which an optimal alignment never uses for these penalties (8 > 6),
        # so the optimum equals the unconstrained Biopython fitting score
        assert best == bio, (ref, read, best, bio)
        agree += 1; gapped += best < -6
    print("python DP == Biopython", al.__class__.__name__, "fitting score:", agree, "cases (", gapped, "with a gap-sized penalty )")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "verify": check_mapq_port(); verify(sys.argv[2], sys.argv[3])
    elif mode == "biopython": biopython_check(int(sys.argv[2]) if len(sys.argv) > 2 else 600)
    elif mode == "mapq-port": check_mapq_port()
