"""Independent oracle for ASSEMBLY-COVER-001 (A6-1 both strands, F19-F22; R1-WP6: A6-2 minMapq, A6-4 base-quality -q).

Placement (legacy, minMapq == 0): Bowtie2-style end-to-end ungapped (no soft clip), min Hamming, leftmost, forward kept
on ties, optional --norc off (both strands); excludeMultiMapped -> MAPQ 0 when the best distance is attained at >1
distinct locus (SAM MAPQ 0/42, samtools depth -Q 2).

Placement (minMapq > 0): Bowtie 2 end-to-end score model (scoring.h/bt2_search.cpp defaults): match 0, mismatch
MN + (int)(min(Q,40)/40f * (MX-MN)) with --mp 6,2 (Q = Phred of the read base, 40 = 'I' for FASTA/no qualities),
N (either side, even N==N) penalty 1 (--np 1), valid iff score >= (int)(-0.6f + -0.6f*L) and #N positions <=
(int)(0.15f*L) (--n-ceil L,0,0.15). Best = max score (forward first, leftmost); second best = best score at another
start. MAPQ = BowtieMapq2 (unique.h, unpaired end-to-end) computed by the VERBATIM C++ harness bowtie2_mapq_ref.cpp
(compiled with g++ at start-up) and written into the SAM; pysam's `samtools depth -Q minMapq -q minBaseQuality` then
filters by itself. QUAL is written Phred+33 (reverse-strand reads: SEQ reverse-complemented, QUAL reversed).
Depth: real samtools depth (pysam) -a.
"""
import ctypes, json, os, random, subprocess, sys, tempfile
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
def rc(s): return s.translate(COMP)[::-1]
def ham(a, b): return sum(x != y for x, y in zip(a, b))
def F(x): return ctypes.c_float(x).value

def mapq_batch(queries):
    """queries: [(best, secbest, hasSec, readLen)] -> MAPQ list from the verbatim unique.h harness."""
    exe = os.path.join(tempfile.mkdtemp(), "mapq_ref")
    subprocess.run(["g++", "-O1", "-o", exe, os.path.join(HERE, "bowtie2_mapq_ref.cpp")], check=True)
    inp = "".join(f"{b} {s} {int(h)} {l}\n" for b, s, h, l in queries)
    out = subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split()
    return [int(x) for x in out]

# ---------------- legacy placement (minMapq == 0) ----------------
def hits(ref, q):
    return [(ham(ref[p:p+len(q)], q), p) for p in range(len(ref) - len(q) + 1)]

def place_legacy(ref, read, minov, both):
    R, Q = ref.upper(), read.upper()
    if not R or not Q or len(Q) > len(R): return None
    f = hits(R, Q); bf = min(f)
    best, strand = bf, 0
    r = hits(R, rc(Q)) if both else []
    if r:
        br = min(r)
        if br[0] < bf[0]: best, strand = br, 16
    if len(Q) - best[0] < minov: return None
    loci = {p for d, p in f if d == best[0]} | {p for d, p in r if d == best[0]}
    return best[1], strand, len(loci) > 1, None

# ---------------- Bowtie 2 end-to-end score model (minMapq > 0) ----------------
def mm_pen(q):
    return 2 + int(F(F(min(q, 40)) / F(40.0)) * 4)          # scoring.h initPens, float arithmetic
def score_min(L): return int(F(-0.6) + F(-0.6) * L)           # SimpleFunc::f<TAlScore>, C = L = (double)-0.6f
def n_ceil(L): return int(0.0 + F(0.15) * L)

def eval_window(R, Q, pen, p):
    sc = 0; n = 0; match = 0
    for j, c in enumerate(Q):
        r = R[p + j]
        if c in "ACGT" and r in "ACGT":
            if c == r: match += 1
            else: sc -= pen[j]
        else:
            sc -= 1; n += 1
    return sc, n, match

def place_scored(ref, read, quals, minov, both):
    R, Q = ref.upper(), read.upper()
    if not R or not Q or len(Q) > len(R): return None
    L = len(Q); qv = quals if quals is not None else [40] * L
    pf = [mm_pen(q) for q in qv]
    strands = [(0, Q, pf)] + ([(16, rc(Q), pf[::-1])] if both else [])
    smin, nc = score_min(L), n_ceil(L)
    best = None; locus = {}
    for flag, S, pen in strands:
        for p in range(len(R) - L + 1):
            sc, n, m = eval_window(R, S, pen, p)
            if sc < smin or n > nc: continue
            if p not in locus or sc > locus[p]: locus[p] = sc
            if best is None or sc > best[0]: best = (sc, p, flag, m)
    if best is None: return None
    if best[3] < minov: return None
    others = [s for p, s in locus.items() if p != best[1]]
    sec = max(others) if others else None
    return best[1], best[2], sec, (best[0], L)

def plan(case):
    """-> list of (pos, flag, mapq_query_or_legacy_mapq, read_index)"""
    ref, reads, quals = case["reference"], case["reads"], case.get("quals")
    plc = []
    for i, read in enumerate(reads):
        q = [ord(c) - case.get("offset", 33) for c in quals[i]] if quals else None
        if case["minMapq"] == 0:
            pl = place_legacy(ref, read, case["minOverlap"], case["rc"])
            if pl is None: plc.append(None); continue
            pos, flag, multi, _ = pl
            plc.append((pos, flag, 0 if multi else 42, None))
        else:
            pl = place_scored(ref, read, q, case["minOverlap"], case["rc"])
            if pl is None: plc.append(None); continue
            pos, flag, sec, (best, L) = pl
            if case["excl"] and sec is not None and sec == best: plc.append(None); continue
            plc.append((pos, flag, None, (best, -10**6 if sec is None else sec, sec is not None, L)))
    return plc

def run(cases):
    plans = [plan(c) for c in cases]
    queries = [x[3] for p in plans for x in p if x and x[3]]
    mq = iter(mapq_batch(queries)) if queries else iter([])
    tied_ok = True
    for c, p in zip(cases, plans):
        d = tempfile.mkdtemp(); sam = os.path.join(d, "a.sam"); ref = c["reference"]
        with open(sam, "w") as fh:
            fh.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ref\tLN:{len(ref)}\n")
            for i, (read, x) in enumerate(zip(c["reads"], p)):
                if x is None: continue
                pos, flag, legacy_mapq, q = x
                m = legacy_mapq if q is None else next(mq)
                if q is not None and q[2] and q[0] == q[1] and m > 1: tied_ok = False
                seq = read.upper() if flag == 0 else rc(read.upper())
                if c.get("quals"):
                    qs = "".join(chr(33 + ord(ch) - c.get("offset", 33)) for ch in c["quals"][i])
                    if flag: qs = qs[::-1]
                else: qs = "*"
                fh.write(f"r{i}\t{flag}\tref\t{pos+1}\t{m}\t{len(read)}M\t*\t0\t0\t{seq}\t{qs}\n")
        bam = os.path.join(d, "a.bam")
        try: pysam.sort("-o", bam, sam)
        except Exception: print(open(sam).read()); raise
        pysam.index(bam)
        Qm = 2 if (c["excl"] and c["minMapq"] == 0) else c["minMapq"]
        args = ["-a"] + (["-Q", str(Qm)] if Qm else []) + (["-q", str(c["minBaseQuality"])] if c["minBaseQuality"] else []) + [bam]
        depth = [0] * len(ref)
        for line in pysam.depth(*args).splitlines():
            _, pp, cc = line.split("\t"); depth[int(pp) - 1] = int(cc)
        c["depth"] = depth
    print("every equal-best/second-best (tie) read has BowtieMapq2 <= 1:", tied_ok)
    return cases

def mk(ref, reads, mo, b, e, mmq=0, quals=None, mbq=0, off=33):
    return dict(reference=ref, reads=reads, minOverlap=mo, rc=b, excl=e, minMapq=mmq, quals=quals,
                minBaseQuality=mbq, offset=off)

if __name__ == "__main__":
    hand = [
        mk("ACGTACGTAC", ["ACGTA", "GTACG"], 5, False, False),
        mk("ACGTACGTAC", ["ACGTA", "GTACG"], 5, False, True),
        mk("ACGGTCAATGCC", ["TTGACC"], 6, False, False),
        mk("ACGGTCAATGCC", ["TTGACC"], 6, True, False),
        mk("ACGGTCAATGCC", ["ttgacc", "GGTCAA"], 6, True, False),
        mk("TTACGTTT", ["ACGT"], 4, True, True),
        mk("AAAAAAAAAA", ["AAAAA"], 5, False, True),
        mk("AAAAAAAAAA", ["AAAAA"], 5, False, False),
        mk("GATTACAGATTACA", ["GATTAC"], 6, True, True),
        mk("CCCCAGGTCTTTT", ["AGGTCT"], 5, True, False),
        mk("CCCCAGGTCTTTT", ["AGCTCT"], 5, False, False),
        mk("CCCCAGGTCTTTT", ["AGCTCT"], 6, False, False),
        mk("ACGTTGCAAT", ["ACGTT", "TTGCA", "GCAAT"], 5, True, False),
        mk("GGGAAACCC", ["TTTCC"], 4, True, True),
        # A6-2: minMapq (BowtieMapq2 in the SAM, samtools depth -Q)
        mk("ACGTACGTAC", ["ACGTA", "GTACG"], 5, False, False, 2),
        mk("ACGTACGTAC", ["ACGTA", "GTACG"], 5, True, False, 2),
        mk("ACGTACGTAC", ["ACGTA", "GTACG"], 5, True, False, 1),
        mk("ACGGTCAATGCC", ["TTGACC", "GGTCAA"], 6, True, False, 42),
        mk("ACGGTCAATGCC", ["TTGACC", "GGTCAA"], 6, True, False, 1),
        mk("TTGACCAGTCCATGGACTAGCAT", ["GACCAGTCCATGGACTAGCA", "GACCAGTCCATGGACTAGGA", "GACCAGTCCATGGACTAGGG"], 15, False, False, 30),
        mk("TTGACCAGTCCATGGACTAGCAT", ["GACCAGTCCATGGACTAGCA", "GACCAGTCCATGGACTAGGA", "GACCAGTCCATGGACTAGGG"], 15, False, False, 39),
        # A6-4: base-quality -q (strictly <), reverse read reversed, Phred+64
        mk("ACGGTCAATGCC", ["GGTCAA"], 6, True, False, 0, ["I#I#I#"], 6),
        mk("ACGGTCAATGCC", ["TTGACC"], 6, True, False, 0, ["I#I#I#"], 6),
        mk("ACGGTCAATGCC", ["TTGACC", "GGTCAA"], 6, True, False, 0, ["+++III", "III+++"], 11),
        mk("ACGGTCAATGCC", ["GGTCAA"], 6, False, False, 0, ["hhhTTT"], 20, 64),
        mk("ACGGTCAATGCC", ["GGTCAA"], 6, False, False, 0, ["hhh@@@"], 20, 64),
        mk("ACGGTCAATGCC", ["GGTCAA"], 6, False, False, 0, ["IIIIII"], 41),
        mk("ACGGTCAATGCC", ["GGTCAA"], 6, False, False, 0, ["+++III"], 10),   # boundary: Q == q is kept (strict <)
        # both: -Q and -q together; the quality also drives the mismatch penalty (Q<=10 -> 3)
        mk("TTGACCAGTCCATGGACTAGCAT", ["GACCAGTCCATGGACTAGGA"], 15, False, False, 20, ["IIIIIIIIIIIIIIIIII+I"], 0),
        mk("TTGACCAGTCCATGGACTAGCAT", ["GACCAGTCCATGGACTAGGA"], 15, False, False, 40, ["IIIIIIIIIIIIIIIIII+I"], 0),
        mk("TTGACCAGTCCATGGACTAGCAT", ["GACCAGTCCATGGACTAGGA"], 15, False, False, 20, ["IIIIIIIIIIIIIIIIII+I"], 11),
    ]
    rng = random.Random(2026)
    cases = list(hand)
    for t in range(int(sys.argv[2]) if len(sys.argv) > 2 else 400):
        g = rng.randint(1, 24); ref = "".join(rng.choice("ACGT") for _ in range(g))
        mmq = rng.choice([0, 0, 0, 1, 2, 3, 10, 20, 30, 40, 42])
        reads = []
        for _ in range(rng.randint(0, 5)):
            L = rng.randint(1, g + 2)
            if rng.random() < 0.6 and L <= g:
                s = rng.randint(0, g - L); rd = ref[s:s+L]
                if rng.random() < 0.4: rd = rc(rd)
                rd = "".join(c if rng.random() > 0.1 else rng.choice("ACGT") for c in rd)
            else:
                rd = "".join(rng.choice("ACGT") for _ in range(L))
            if mmq and rng.random() < 0.15 and rd:
                k = rng.randrange(len(rd)); rd = rd[:k] + "N" + rd[k+1:]
            if rng.random() < 0.2: rd = rd.lower()
            reads.append(rd)
        mo = rng.randint(1, 6); b = rng.random() < 0.5; e = rng.random() < 0.5
        quals = None; mbq = 0; off = rng.choice([33, 64])
        if rng.random() < 0.5:
            quals = ["".join(chr(off + rng.randint(0, 41)) for _ in r) for r in reads]
            mbq = rng.choice([0, 0, 5, 10, 20, 30, 41])
        cases.append(mk(ref, reads, mo, b, e, mmq, quals, mbq, off))
    run(cases)
    json.dump(cases, open(sys.argv[1], "w"))
    for c in cases[:len(hand)]:
        print(c["reference"], c["reads"], c["minOverlap"], c["rc"], c["excl"], c["minMapq"], c["quals"], c["minBaseQuality"], c["offset"], c["depth"])
