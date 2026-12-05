"""Independent transcription oracle for the Bowtie 2 heuristic read search (R4-WP10; ASSEMBLY-COVER-001).

usage:  python bowtie2_heuristic_oracle.py gen OUT.jsonl [N]     (simulate genomes/reads, write inputs + expected results)
        python bowtie2_heuristic_oracle.py selftest              (RandomSource / seed-derivation known values)

Everything here is a transcription of Bowtie 2 master read as TEXT from raw.githubusercontent.com (nothing of Bowtie 2 is compiled or run):
  random_source.h  RandomSource (LCG a=1664525 c=1013904223; nextU32 = (last>>16) ^ next last; nextU64; nextFloat; nextBool lastOff)
  pat.cpp          genRandSeed(read, qualities, name, --seed)        read.h seed field
  random_util.h/.cpp Random1toN (SWAPLIST_THRESH 128, CONVERSION_THRESH 16), ds.h EList::shufflePortion (nextSizeT = nextU64)
  simple_func.h    SimpleFunc f<T> (truncation)
  aligner_seed.cpp SeedAligner::instantiateSeeds / instantiateSeq   (nseeds = 1 + (len-off-L)/per, rc seed = rc of the window)
  aligner_seed.h   SeedResults::rankSeedHits (nextBool + nextU32 draws), hitsByRank, averageHitsPerSeed, sort1mmEe
  aligner_sw_driver.cpp/.h  eeSaTups, prioritizeSATupsRands, RowSampler, SwDriver::extend (nlex/nrex), extendSeeds
  dp_framer.cpp    DynProgFramer::frameSeedExtensionRect, DPRect::initIval (dp_framer.h)
  scoring.cpp      maxReadGaps / maxRefGaps / nFilterPair / scoreFilter
  aln_sink.cpp/.h  AlnSinkWrap::report (best / second-best per mate), finishRead, selectByScore, ReportingState (-M mhits 50), AlnSetSumm
  aligner_result.cpp RedundantAlns (cell overlap)
  unique.h         BowtieMapq2 (V2)
  bt2_search.cpp   multiseedSearchWorker: defaults -D 15 -R 2 -L 22 -i S,1,1.15 -N 0, seedBoostThresh 300, tighten 3, exact / 1-mismatch up front

Deviations (documented, not hidden): the dynamic programming inside the framed rectangle is an exact Gotoh DP with the repository's tie rules (Bowtie 2
breaks ties between equally good backtraces with the random source in SwAligner::nextAlignment, which is not transcribed); the 1-mismatch up-front hits
are enumerated per (strand, position, substituted base) in that order (Bowtie 2's oneMmSearch order is not transcribed); only end-to-end mode.
"""
import ctypes, json, math, random, re, sys

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
M32 = 0xFFFFFFFF
M64 = 0xFFFFFFFFFFFFFFFF
NEG = -10 ** 9


def rc(s):
    return s.translate(COMP)[::-1]


def f32(x):
    return ctypes.c_float(x).value


# ------------------------------------------------------------------ RandomSource (random_source.h)
class RandomSource:
    A = 1664525
    C = 1013904223

    def __init__(self):
        self.last = 0
        self.last_off = 30

    def init(self, seed=0):
        self.last = seed & M32
        self.last_off = 30

    def u32(self):
        self.last = (self.A * self.last + self.C) & M32
        ret = self.last >> 16
        self.last = (self.A * self.last + self.C) & M32
        ret ^= self.last
        self.last_off = 0
        return ret & M32

    def u64(self):
        first = self.u32()
        second = self.u32()
        return ((first << 32) | second) & M64

    def next_float(self):
        # (float)nextU32() / (float)0xffffffff, single precision
        return f32(f32(float(self.u32())) / f32(float(0xffffffff)))

    def next_bool(self):
        if self.last_off > 31:
            self.u32()
        ret = (self.last >> self.last_off) & 1
        self.last_off += 1
        return ret == 1


def gen_rand_seed(name, seq, qual, seed=0):
    """pat.cpp genRandSeed: seq = read letters (N -> 4), qual = Phred+33 string, name stops at '/'."""
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    rseed = ((seed + 101) * 59 * 61 * 67 * 71 * 73 * 79 * 83) & M32
    for i, ch in enumerate(seq):
        p = code.get(ch.upper(), 4)
        rseed ^= (p << ((i & 15) << 1)) & M32
    for i in range(len(seq)):
        p = ord(qual[i])
        rseed ^= (p << ((i & 3) << 3)) & M32
    for i, ch in enumerate(name):
        if ch == "/":
            break
        rseed ^= (ord(ch) << ((i & 3) << 3)) & M32
    return rseed & M32


# ------------------------------------------------------------------ Random1toN / shuffle (random_util.h, ds.h)
SWAPLIST_THRESH = 128
CONVERSION_THRESH = 16
CONVERSION_FRAC = f32(0.10)


class Random1toN:
    def __init__(self):
        self.reset()

    def reset(self):
        self.n = 0; self.cur = 0; self.swaplist = False; self.converted = False
        self.lst = []; self.seen = []; self.thresh = 0

    def init(self, n, without_replacement):
        self.n = n; self.converted = False
        self.swaplist = n < SWAPLIST_THRESH or without_replacement
        self.cur = 0; self.lst = []; self.seen = []
        self.thresh = max(CONVERSION_THRESH, int(f32(CONVERSION_FRAC * n)))

    def inited(self):
        return self.n > 0

    def done(self):
        return self.inited() and self.cur >= self.n

    def next(self, rnd):
        if self.cur == 0 and not self.converted:
            if self.n == 1:
                self.cur = 1
                return 0
            if self.swaplist:
                self.lst = list(range(self.n))
        if self.swaplist:
            r = self.cur + (rnd.u32() % (self.n - self.cur))
            if r != self.cur:
                self.lst[self.cur], self.lst[r] = self.lst[r], self.lst[self.cur]
            v = self.lst[self.cur]
            self.cur += 1
            return v
        again = True
        rn = 0
        seen_sz = len(self.seen)
        while again:
            rn = rnd.u32() % self.n
            again = rn in self.seen
        self.seen.append(rn)
        self.cur += 1
        if len(self.seen) >= self.thresh and self.cur < self.n:
            self.seen.sort()
            lst = []
            prev = 0
            for i in range(seen_sz + 1):
                for j in range(prev, self.seen[i]):
                    lst.append(j)
                prev = self.seen[i] + 1
            for j in range(prev, self.n):
                lst.append(j)
            self.seen = []
            self.cur = 0
            self.n = len(lst)
            self.lst = lst
            self.converted = True
            self.swaplist = True
        return rn


def shuffle_portion(lst, begin, num, rnd):
    if num < 2:
        return
    left = num
    for i in range(begin, begin + num - 1):
        rndi = rnd.u64() % left
        if rndi > 0:
            lst[i], lst[i + rndi] = lst[i + rndi], lst[i]
        left -= 1


def shuffle_ties(buf, key, rnd):
    """The streak loop shared by selectByScore and sort1mmEe (buf already sorted by descending key)."""
    streak = 0
    for i in range(1, len(buf)):
        if key(buf[i]) == key(buf[i - 1]):
            if streak == 0:
                streak = 1
            streak += 1
        else:
            if streak > 1:
                shuffle_portion(buf, i - streak, streak, rnd)
            streak = 0
    if streak > 1:
        shuffle_portion(buf, len(buf) - streak, streak, rnd)


# ------------------------------------------------------------------ parameters
class P:
    def __init__(self, **kw):
        self.seed_len = 22
        self.ival_c, self.ival_l = 1.0, 1.15       # -i S,1,1.15
        self.fail_streak = 15                      # -D
        self.rounds = 2                            # -R
        self.mhits = 50                            # -M (default mhits of bt2_search.cpp)
        self.max_iters = 400
        self.max_dp = 300
        self.maxhalf = 15
        self.tighten = 3
        self.seed_boost = 300
        self.rdg = (5, 3); self.rfg = (5, 3)
        self.mmp = (6, 2); self.np = 1; self.gbar = 4
        self.min_c, self.min_l = f32(-0.6), f32(-0.6)
        self.n_c, self.n_l = 2.0, f32(0.1)
        self.global_seed = 0
        self.nsm = 5
        self.__dict__.update(kw)

    def min_score(self, L):
        v = self.min_c + self.min_l * L
        s = int(v)                                  # (T)ret truncation toward zero
        return min(0, s)

    def pen(self, q):
        return self.mmp[1] + int(f32(f32(min(q, 40)) / f32(40.0)) * (self.mmp[0] - self.mmp[1]))

    def n_ceil(self, L):
        return min(int(max(0.0, min(1e300, self.n_c + self.n_l * L))), L)

    def interval(self, L, paired=False):
        v = int(max(1.0, self.ival_c + self.ival_l * math.sqrt(L)))   # SimpleFunc SQRT, I = 1
        if paired:
            v = int(v * 1.2 + 0.5)
        return max(v, 1)

    def max_gaps(self, minsc):
        sc, first, num = 0, True, 0
        while sc >= minsc:
            if first:
                first = False; sc -= self.rdg[0] + self.rdg[1]
            else:
                sc -= self.rdg[1]
            num += 1
        return num - 1


# ------------------------------------------------------------------ suffix array of the reference (lexicographic, "$" smallest)
class Index:
    def __init__(self, ref):
        self.text = ref.upper()
        self.n = len(self.text)
        self.sa = sorted(range(self.n), key=lambda i: self.text[i:])

    def range(self, s):
        """[lo, hi) rows of the suffixes starting with s (s contains only ACGT)."""
        lo, hi = 0, self.n
        a, b = 0, self.n
        t, sa = self.text, self.sa
        m = len(s)
        # lower bound
        while a < b:
            mid = (a + b) // 2
            if t[sa[mid]:sa[mid] + m] < s:
                a = mid + 1
            else:
                b = mid
        lo = a
        b = self.n
        while a < b:
            mid = (a + b) // 2
            if t[sa[mid]:sa[mid] + m] <= s:
                a = mid + 1
            else:
                b = mid
        return lo, a


def acgt(s):
    return all(c in "ACGT" for c in s)


# ------------------------------------------------------------------ DP of one framed rectangle (same recurrences as the repository's Gotoh)
def rect_dp(ref, ws, we, read, pen, p, minsc, forbidden):
    L, W = len(read), we - ws
    U = NEG
    size = (L + 1) * (W + 1)
    H = [U] * size; E = [U] * size; F = [U] * size; Mx = [U] * size
    stride = W + 1
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    best, brow, bcol = None, 0, 0
    for i in range(1, L + 1):
        r = i - 1
        gap_ok = p.gbar <= r <= L - 1 - p.gbar
        rc_ = read[r]
        racgt = rc_ in "ACGT"
        for j in range(1, W + 1):
            refpos = ws + j - 1
            fc = ref[refpos]
            s = -p.np if (not racgt or fc not in "ACGT") else (0 if rc_ == fc else -pen[r])
            prev = 0 if i == 1 else H[(i - 1) * stride + j - 1]
            m = U if prev <= U // 2 else prev + s
            if (r, refpos) in forbidden:
                m = U
            e = f = U
            if gap_ok:
                el, hl = E[i * stride + j - 1], H[i * stride + j - 1]
                if el > U // 2: e = el - rde
                if hl > U // 2: e = max(e, hl - rdo)
                if i > 1:
                    fu, hu = F[(i - 1) * stride + j], H[(i - 1) * stride + j]
                    if fu > U // 2: f = fu - rfe
                    if hu > U // 2: f = max(f, hu - rfo)
            idx = i * stride + j
            Mx[idx], E[idx], F[idx] = m, e, f
            H[idx] = max(m, e, f)
            if i == L and m >= minsc and m > U // 2 and (best is None or m > best or (m == best and j < bcol)):
                best, brow, bcol = m, i, j
    if best is None:
        return None

    def state_of(idx):
        if Mx[idx] == H[idx]: return "M"
        return "E" if E[idx] == H[idx] else "F"

    i, j, state, ops = brow, bcol, "M", []
    cells = []
    first_row = brow - 1
    first_col = bcol
    while True:
        idx = i * stride + j
        if state == "M":
            ops.append("M")
            r, refpos = i - 1, ws + j - 1
            cells.append((r, refpos))
            first_row, first_col = r, j
            if i == 1: break
            state = state_of(idx - stride - 1)
            i -= 1; j -= 1
        elif state == "E":
            ops.append("D")
            left = idx - 1
            state = "E" if E[left] > U // 2 and E[idx] == E[left] - rde else state_of(left)
            j -= 1
        else:
            ops.append("I")
            up = idx - stride
            state = "F" if F[up] > U // 2 and F[idx] == F[up] - rfe else state_of(up)
            i -= 1
    ops.reverse(); cells.reverse()
    cig = []
    for o in ops:
        if cig and cig[-1][0] == o: cig[-1][1] += 1
        else: cig.append([o, 1])
    ncols = sum(1 for (r, c) in cells if read[r] not in "ACGT" or ref[c] not in "ACGT")
    return dict(score=best, start=ws + first_col - 1, end=ws + bcol, cigar="".join(f"{n}{o}" for o, n in cig),
                cells=cells, ncols=ncols)


# ------------------------------------------------------------------ the search (bt2_search.cpp + aligner_sw_driver.cpp + aln_sink.cpp)
class Aln:
    def __init__(self, d, fw, minsc_params):
        self.__dict__.update(d)
        self.fw = fw
        self.cellset = set(d["cells"])


def mapq2(best, sec, per, smin, mono=True):
    diff = max(1, per - smin)
    over = best - smin
    def ge(v, fr): return v >= diff * f32(fr)
    if sec is None:
        if ge(over, 0.8): return 42
        if ge(over, 0.7): return 40
        if ge(over, 0.6): return 24
        if ge(over, 0.5): return 23
        if ge(over, 0.4): return 8
        if ge(over, 0.3): return 3
        return 0
    bd = abs(abs(best) - abs(sec))
    if ge(bd, 0.9): return 39 if over == diff else 33
    if ge(bd, 0.8): return 38 if over == diff else 27
    if ge(bd, 0.7): return 37 if over == diff else 26
    if ge(bd, 0.6): return 36 if over == diff else 22
    if ge(bd, 0.5):
        return 35 if over == diff else (25 if ge(over, 0.84) else (16 if ge(over, 0.68) else 5))
    if ge(bd, 0.4):
        return 34 if over == diff else (21 if ge(over, 0.84) else (14 if ge(over, 0.68) else 4))
    if ge(bd, 0.3):
        return 32 if over == diff else (18 if ge(over, 0.88) else (15 if ge(over, 0.67) else 3))
    if ge(bd, 0.2):
        return 31 if over == diff else (17 if ge(over, 0.88) else (11 if ge(over, 0.67) else 0))
    if ge(bd, 0.1):
        return 30 if over == diff else (12 if ge(over, 0.88) else (7 if ge(over, 0.67) else 0))
    if bd > 0:
        return 6 if ge(over, 0.67) else 2
    return 1 if ge(over, 0.67) else 0


class Search:
    def __init__(self, ref, p):
        self.ref = ref.upper()
        self.idx = Index(ref)
        self.p = p
        self.pair = None

    # ---- per-read state
    def align(self, read, name="r", qual=None):
        p, ref = self.p, self.ref
        read = read.upper()
        L = len(read)
        qv = [ord(c) - 33 for c in qual] if qual else [40] * L
        qasc = qual if qual else "I" * L
        pen_fw = [p.pen(q) for q in qv]
        pen_rc = pen_fw[::-1]
        minsc = p.min_score(L)
        perfect = 0
        ns = sum(1 for c in read if c not in "ACGT")
        if L < 2 or ns > p.n_ceil(L):
            return None
        seed = gen_rand_seed(name, read, qasc, p.global_seed)
        rnd = RandomSource(); rnd.init(seed)
        interval = p.interval(L)
        nrounds = min(p.rounds, interval)
        st = dict(minsc=minsc, perfect=perfect, rnd=rnd, alns=[], best=None, best2=None, seen=set(),
                  ex_iters=0, ex_dps=0, L=L, read=read, pen_fw=pen_fw, pen_rc=pen_rc, rc=rc(read),
                  exhausted=False, red_cells=set())
        self.st = st
        done = False
        # ---- exact end-to-end up front
        fwr = self.idx.range(read) if acgt(read) else (0, 0)
        rcr = self.idx.range(rc(read)) if acgt(read) else (0, 0)
        if (fwr[1] - fwr[0]) + (rcr[1] - rcr[0]) > 0:
            ret = self.extend_ee(exact=[(True, fwr), (False, rcr)], mm1=[])
            done = ret == "perfect" or ret == "hard" or (ret == "policy" and self.maxed())
        if not done and st["minsc"] == perfect:
            done = True
        # ---- 1-mismatch end-to-end up front
        if not done:
            mm1 = self.one_mm_hits() if acgt(read) else []
            if mm1:
                ret = self.extend_ee(exact=[], mm1=mm1)
                done = ret == "perfect" or ret == "hard" or (ret == "policy" and self.maxed())
                if not done and st["minsc"] == perfect:
                    done = True
        # ---- multiseed rounds
        for roundi in range(p.rounds):
            if done: break
            if roundi >= nrounds: continue
            if interval <= roundi: continue
            offset = (interval * roundi) // nrounds
            if offset > 0 and p.seed_len + offset > L: continue
            hits = self.seed_hits(offset, interval)
            if not hits:
                done = True
                break
            self.rank(hits, rnd)
            ret = self.extend_seeds(hits)
            if ret in ("perfect", "hard"): done = True
            elif ret == "policy" and self.maxed(): done = True
            if not done:
                nonz = len(hits); tot = sum(h["hi"] - h["lo"] for h in hits)
                avg = tot // nonz
                if avg < p.seed_boost: done = True
        return self.finish()

    # ---- seeds
    def seed_hits(self, off, per):
        p, st = self.p, self.st
        L, read = st["L"], st["read"]
        sl = p.seed_len
        nseeds = 1
        if L - off > sl:
            nseeds += (L - off - sl) // per
        out = []
        n = min(sl, L)
        for fwi in (0, 1):
            fw = fwi == 0
            for i in range(nseeds):
                depth = i * per + off
                w = read[depth:depth + n]
                if len(w) < n: continue
                seq = w if fw else rc(w)
                if not acgt(seq): continue
                lo, hi = self.idx.range(seq)
                if hi > lo:
                    out.append(dict(fw=fw, offidx=i, rdoff=depth, seedlen=n, lo=lo, hi=hi))
        return out

    def rank(self, hits, rnd):
        """SeedResults::rankSeedHits (non-'all' branch); reorders hits in rank order."""
        nonz = len(hits)
        numoffs = max(h["offidx"] for h in hits) + 1
        # note: numOffs_ is the number of seed offsets (nseeds), not the number of hit ones
        numoffs = self.nseeds_total
        byk = {(h["fw"], h["offidx"]): h for h in hits}
        sorted_ = set()
        ranked = []
        while len(ranked) < nonz:
            minsz = None; minidx = 0; minfw = True
            rb = rnd.next_bool()
            for fwi in (0, 1):
                fw = (fwi == (1 if rb else 0))
                i = rnd.u32() % numoffs
                for _ in range(numoffs):
                    h = byk.get((fw, i))
                    if h is not None and (fw, i) not in sorted_ and (minsz is None or h["hi"] - h["lo"] < minsz):
                        minsz = h["hi"] - h["lo"]; minidx = i; minfw = fw
                    i += 1
                    if i == numoffs: i = 0
            sorted_.add((minfw, minidx))
            ranked.append(byk[(minfw, minidx)])
        hits[:] = ranked

    # ---- reporting (AlnSinkWrap::report + ReportingState)
    def maxed(self):
        return len(self.st["alns"]) > self.p.mhits

    def report(self, aln):
        st = self.st
        st["alns"].append(aln)
        sc = aln.score
        if st["best"] is None or sc > st["best"]:
            st["best2"] = st["best"]; st["best"] = sc
        elif st["best2"] is None or sc > st["best2"]:
            st["best2"] = sc
        done = len(st["alns"]) > self.p.mhits
        if self.p.tighten > 0 and st["best2"] is not None:
            minsc, perfect = st["minsc"], st["perfect"]
            b, b2 = st["best"], st["best2"]
            if self.p.tighten == 1:
                if b >= minsc:
                    minsc = b
                    if minsc < perfect and b == b2: minsc += 1
            elif self.p.tighten == 2:
                if b2 >= minsc:
                    minsc = b2
                    if minsc < perfect: minsc += 1
            else:
                diff = b - b2
                bot = b2 + (diff * 3) // 4 if diff >= 0 else b2 - ((-diff * 3) // 4)
                if bot >= minsc:
                    minsc = bot
                    if minsc < perfect: minsc += 1
            st["minsc"] = minsc
        return done

    def red_overlap(self, aln):
        return any(c in self.st["red_cells"] for c in aln.cells)

    # ---- end-to-end hits (eeSaTups + the eeMode part of extendSeeds)
    def one_mm_hits(self):
        """All 1-mismatch end-to-end SA ranges (per strand, position, substituted base) with score >= minsc."""
        st, p = self.st, self.p
        out = []
        read, L = st["read"], st["L"]
        for fw in (True, False):
            q = read if fw else rc(read)
            pens = st["pen_fw"] if fw else st["pen_rc"]
            for i in range(L):
                sc = -pens[i]
                if sc < st["minsc"]: continue
                for b in "ACGT":
                    if b == q[i]: continue
                    s = q[:i] + b + q[i + 1:]
                    lo, hi = self.idx.range(s)
                    if hi > lo:
                        out.append(dict(fw=fw, lo=lo, hi=hi, score=sc))
        return out

    def extend_ee(self, exact, mm1):
        p, st = self.p, self.st
        rnd = st["rnd"]
        L = st["L"]
        maxelt = p.max_iters
        satpos = []                    # (fw, lo, hi(range), score, rand)
        nelt = 0
        done = False
        tot = sum(r[1] - r[0] for _, r in exact)
        if tot > 0:
            rn = rnd.u32() % tot
            fw_first = not (rn >= (exact[0][1][1] - exact[0][1][0]))
            for fwi in (0, 1):
                if done: break
                fw = (fwi == 0) == fw_first
                hit = exact[0][1] if fw else exact[1][1]
                if hit[1] <= hit[0]: continue
                tops, bots = [hit[0], 0], [hit[1], 0]
                width = hit[1] - hit[0]
                if nelt + width > maxelt:
                    trim = (nelt + width) - maxelt
                    rn2 = rnd.u32() % width
                    newwidth = width - trim
                    if hit[0] + rn2 + newwidth > hit[1]:
                        tops[0] = hit[0] + rn2; bots[0] = hit[1]
                        tops[1] = hit[0]; bots[1] = hit[0] + newwidth - (bots[0] - tops[0])
                    else:
                        tops[0] = hit[0] + rn2; bots[0] = tops[0] + newwidth
                for k in range(2):
                    if done or bots[k] <= tops[k]: break
                    w = bots[k] - tops[k]
                    r = Random1toN(); r.init(w, False)
                    satpos.append(dict(fw=fw, top=tops[k], width=w, score=0, rand=r))
                    nelt += w
                    if nelt >= maxelt: done = True
        if not done and mm1:
            # sort1mmEe: descending score, ties shuffled
            lst = sorted(mm1, key=lambda h: -h["score"])
            shuffle_ties(lst, lambda h: h["score"], rnd)
            for hit in lst:
                if done: break
                tops, bots = [hit["lo"], 0], [hit["hi"], 0]
                width = hit["hi"] - hit["lo"]
                if nelt + width > maxelt:
                    trim = (nelt + width) - maxelt
                    rn2 = rnd.u32() % width
                    newwidth = width - trim
                    if hit["lo"] + rn2 + newwidth > hit["hi"]:
                        tops[0] = hit["lo"] + rn2; bots[0] = hit["hi"]
                        tops[1] = hit["lo"]; bots[1] = hit["lo"] + newwidth - (bots[0] - tops[0])
                    else:
                        tops[0] = hit["lo"] + rn2; bots[0] = tops[0] + newwidth
                for k in range(2):
                    if done or bots[k] <= tops[k]: break
                    w = bots[k] - tops[k]
                    r = Random1toN(); r.init(w, False)
                    satpos.append(dict(fw=hit["fw"], top=tops[k], width=w, score=hit["score"], rand=r))
                    nelt += w
                    if nelt >= maxelt: done = True
        # ---- loop of extendSeeds in eeMode (one pass; the second pass has nonz == 0 -> exhausted)
        for sp in satpos:
            if sp["score"] < st["minsc"]:
                return "perfect"
            first = True
            while not sp["rand"].done():
                if st["minsc"] == st["perfect"]:
                    if sp["score"] < st["perfect"]:
                        return "perfect"
                elif sp["score"] < st["minsc"]:
                    break
                if st["ex_dps"] >= p.max_dp or st["ex_iters"] >= p.max_iters:
                    return "hard"
                st["ex_iters"] += 1
                first = False
                elt = sp["rand"].next(rnd)
                toff = self.idx.sa[sp["top"] + elt]
                refoff = toff
                fw = sp["fw"]
                diag = (fw, refoff)
                if self.diag_seen(fw, refoff):
                    continue
                self.add_diag(fw, refoff, refoff)
                read = st["read"] if fw else st["rc"]
                if toff + L > len(self.ref): continue
                refseg = self.ref[toff:toff + L]
                pens = st["pen_fw"] if fw else st["pen_rc"]
                score = 0; cells = []
                for r in range(L):
                    a, b = read[r], refseg[r]
                    if a != b:
                        score -= p.np if (a not in "ACGT" or b not in "ACGT") else pens[r]
                    cells.append((r, toff + r))
                aln = Aln(dict(score=score, start=toff, end=toff + L, cigar=f"{L}M", cells=cells, ncols=0), fw, None)
                if self.red_overlap(aln):
                    continue
                st["red_cells"].update(aln.cells)
                if self.pair is not None:
                    if self.pair.anchor(self, aln) is True: return "policy"
                    continue
                if self.report(aln):
                    return "policy"
        return "exhausted"

    # ---- seed diagonals (seenDiags1_)
    def diag_seen(self, fw, d):
        for (f, lo, hi) in self.st["seen"]:
            if f == fw and lo <= d < hi:
                return True
        return False

    def add_diag(self, fw, lo, d, width=1):
        self.st["seen"].add((fw, lo, lo + width))

    # ---- extendSeeds (seed branch)
    def extend_seeds(self, hits):
        p, st = self.p, self.st
        rnd = st["rnd"]
        L = st["L"]
        nsm = p.nsm
        maxelt = p.max_iters
        # prioritizeSATupsRands (seedmms = -1: no covered-range skipping)
        sat = []
        nelt_total = 0
        for h in hits:
            size = h["hi"] - h["lo"]
            nelt_total += size
            nlex, nrex = self.extend_len(h)
            sat.append(dict(h, size=size, nlex=nlex, nrex=nrex))
        sat.sort(key=lambda s: (s["size"], s["lo"], s["offidx"], s["rdoff"], s["seedlen"], 0 if s["fw"] else 1))
        nsmall = sum(1 for s in sat if s["size"] <= nsm)
        satpos, rands = [], []
        nadded = 0
        for j in range(nsmall):
            if nadded >= maxelt: break
            s = sat[j]
            satpos.append(dict(s, row0=0, n=s["size"]))
            r = Random1toN(); r.init(s["size"], False)
            rands.append(r)
            nadded += s["size"]
        if not (nadded >= maxelt or nsmall == len(sat)):
            masses = []
            for s in sat[nsmall:]:
                num = float(s["nlex"] + s["nrex"] + 1)
                num *= num
                den = float(s["size"]) ** 2
                masses.append(num / den)
            mass = 0.0
            for m in masses: mass += m
            elim = [False] * len(masses)
            rands2 = [Random1toN() for _ in sat]
            while nadded < maxelt and nadded < nelt_total:
                # RowSampler::next
                rd = float(rnd.next_float()) * mass
                sofar = 0.0
                last = None
                ri = None
                for i in range(len(masses)):
                    if not elim[i]:
                        last = i
                        sofar += masses[i]
                        if rd < sofar:
                            ri = i; break
                if ri is None: ri = last
                ri2 = ri + nsmall
                if not rands2[ri2].inited():
                    rands2[ri2].init(sat[ri2]["size"], False)
                r = rands2[ri2].next(rnd)
                if rands2[ri2].done():
                    elim[ri] = True
                    mass -= masses[ri]
                satpos.append(dict(sat[ri2], row0=r, n=1))
                r1 = Random1toN(); r1.init(1, False)
                rands.append(r1)
                nadded += 1
        neltleft = nadded
        # extendSeeds loop
        st_dp_fail = 0
        mate_streaks = [0] * len(satpos)
        while True:
            if neltleft == 0: break
            if st["minsc"] == st["perfect"]: return "perfect"
            for i, sp in enumerate(satpos):
                is_small = sp["n"] < nsm
                first = True
                riter = 0
                while (not rands[i].done()) and (first or is_small):
                    if self.pair is not None:
                        if st_dp_fail >= p.fail_streak: return "soft"
                        if mate_streaks[i] >= 10:
                            rands[i].cur = rands[i].n      # setDone
                            break
                    riter += 1
                    if st["minsc"] == st["perfect"]:
                        return "perfect"
                    if st["ex_dps"] >= p.max_dp: return "hard"
                    if st["ex_iters"] >= p.max_iters: return "hard"
                    st["ex_iters"] += 1
                    first = False
                    elt = rands[i].next(rnd)
                    neltleft -= 1
                    toff = self.idx.sa[sp["lo"] + sp["row0"] + elt]
                    fw = sp["fw"]
                    rdoff = sp["rdoff"] if fw else L - sp["rdoff"] - sp["seedlen"]
                    refoff = toff - rdoff
                    if self.diag_seen(fw, refoff):
                        continue
                    minsc = st["minsc"]
                    gaps = p.max_gaps(minsc)
                    maxgap = min(gaps, p.maxhalf)
                    refl = refoff - 2 * maxgap
                    refr = refoff + (L - 1) + 2 * maxgap
                    reflen = len(self.ref)
                    triml = max(0, -refl)
                    trimr = max(0, refr - (reflen - 1))
                    rl, rr = refl + triml, refr - trimr
                    self.add_diag(fw, refoff, refoff)
                    if rr < rl:
                        continue
                    # DP over [rl, rr], all alignments in the rectangle in score order
                    self.add_diag(fw, refoff - maxgap, refoff, 2 * maxgap + 1)
                    read = st["read"] if fw else st["rc"]
                    pens = st["pen_fw"] if fw else st["pen_rc"]
                    forbidden = set()
                    st["ex_dps"] += 1
                    if self.pair is not None:
                        st_dp_fail += 1          # prm.nDpFail++ : failed until proven successful
                    found = False
                    results = []
                    while True:
                        res = rect_dp(self.ref, rl, rr + 1, read, pens, p, minsc, forbidden)
                        if res is None: break
                        if res["ncols"] > p.n_ceil(L):
                            forbidden.update(res["cells"]); continue
                        results.append(res)
                        forbidden.update(res["cells"])
                        if len(results) > 8 * L + 8: break
                    if self.pair is None:
                        if not results:
                            st_dp_fail += 1
                            if st_dp_fail >= p.fail_streak:
                                return "soft"
                            continue
                        st_dp_fail = 0
                    elif not results:
                        continue
                    found_conc = False
                    for res in results:
                        aln = Aln(res, fw, None)
                        if self.red_overlap(aln):
                            continue
                        st["red_cells"].update(aln.cells)
                        if self.pair is not None:
                            r = self.pair.anchor(self, aln)
                            found_conc = found_conc or self.pair.last_concordant
                            if r == "break": break
                            if r: return "policy"
                        elif self.report(aln):
                            return "policy"
                    if self.pair is not None:
                        if found_conc:
                            st_dp_fail = 0; mate_streaks[i] = 0
                        else:
                            mate_streaks[i] += 1
            # (no second pass is needed: neltLeft is exhausted or every rands is done)
            if all(r.done() for r in rands): break
        return "exhausted"

    def extend_len(self, h):
        """SwDriver::extend: seed hit range extends while the whole range keeps its size (same preceding / following char = read char)."""
        st = self.st
        L = st["L"]
        read = st["read"] if h["fw"] else st["rc"]
        # offsets within the oriented read
        off = h["rdoff"] if h["fw"] else L - h["rdoff"] - h["seedlen"]
        t = self.idx.text
        poss = [self.idx.sa[r] for r in range(h["lo"], h["hi"])]
        nl = nr = 0
        # left chain
        left = off
        n = 0
        while left > 0 and n < 255:
            c = read[off - 1 - n]
            if c not in "ACGT": break
            ok = all(q - 1 - n >= 0 and t[q - 1 - n] == c for q in poss)
            if not ok: break
            # the extended range must keep its size: all rows extend (checked above) -> size unchanged
            n += 1; left -= 1
            if n == 255 or left == 0: break
        nl = n
        right = L - h["seedlen"] - off
        n = 0
        while right > 0 and n < 255:
            c = read[off + h["seedlen"] + n]
            if c not in "ACGT": break
            ok = all(q + h["seedlen"] + n < len(t) and t[q + h["seedlen"] + n] == c for q in poss)
            if not ok: break
            n += 1; right -= 1
            if n == 255 or right == 0: break
        nr = n
        return nl, nr

    # ---- finishRead (unpaired)
    def finish(self):
        st, p = self.st, self.p
        alns = st["alns"]
        if not alns:
            return None
        rnd = st["rnd"]
        buf = sorted(range(len(alns)), key=lambda i: (-alns[i].score, -i))  # descending (score, index)
        shuffle_ties(buf, lambda i: alns[i].score, rnd)
        best = alns[buf[0]]
        second = alns[buf[1]].score if len(buf) > 1 else None
        L = st["L"]
        mq = mapq2(best.score, second, 0, p.min_score(L))
        return dict(pos=best.start, end=best.end, reverse=not best.fw, cigar=best.cigar, score=best.score,
                    second=second, mapq=mq, nalns=len(alns))


def _patch_nseeds():
    orig = Search.seed_hits

    def seed_hits(self, off, per):
        p, st = self.p, self.st
        L = st["L"]
        nseeds = 1
        if L - off > p.seed_len:
            nseeds += (L - off - p.seed_len) // per
        self.nseeds_total = nseeds
        return orig(self, off, per)
    Search.seed_hits = seed_hits


_patch_nseeds()


# ------------------------------------------------------------------ simulation
def mutate_read(rng, g, start, length, strand_rc, n_mm, n_ins, n_del):
    s = list(g[start:start + length])
    for _ in range(n_mm):
        i = rng.randrange(len(s)); s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    for _ in range(n_ins):
        i = rng.randrange(6, len(s) - 6); s.insert(i, rng.choice("ACGT"))
    for _ in range(n_del):
        i = rng.randrange(6, len(s) - 6); del s[i]
    s = "".join(s)
    return rc(s) if strand_rc else s


def make_genome(rng, n, repeats):
    g = [rng.choice("ACGT") for _ in range(n)]
    for _ in range(repeats):
        ln = rng.randrange(60, 200)
        a = rng.randrange(0, n - ln); b = rng.randrange(0, n - ln)
        seg = g[a:a + ln]
        if rng.random() < 0.5:
            seg = list(rc("".join(seg)))
        # diverge a little
        for _ in range(rng.randrange(0, 4)):
            seg[rng.randrange(ln)] = rng.choice("ACGT")
        g[b:b + ln] = seg
    return "".join(g)


def gen(out, n_cases, seed=20260705):
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([600, 900, 1400, 2200])
        g = make_genome(rng, gl, rng.choice([0, 2, 5, 8]))
        search = Search(g, P())
        for _ in range(8):
            if len(cases) >= n_cases: break
            L = rng.choice([30, 36, 50, 75, 100])
            st = rng.randrange(0, gl - L - 10)
            kind = rng.random()
            nmm = rng.choice([0, 0, 1, 2, 3, 5]) if kind < 0.75 else 0
            nins = 1 if 0.75 <= kind < 0.85 else 0
            ndel = 1 if 0.85 <= kind < 0.95 else 0
            read = mutate_read(rng, g, st, L, rng.random() < 0.5, nmm, nins, ndel)
            if rng.random() < 0.05:
                i = rng.randrange(len(read)); read = read[:i] + "N" + read[i + 1:]
            if kind >= 0.95:
                read = "".join(rng.choice("ACGT") for _ in range(L))
            name = f"sim{gi}_{len(cases)}"
            qual = None
            if rng.random() < 0.3:
                qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read)
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


def selftest():
    r = RandomSource(); r.init(0)
    a = [r.u32() for _ in range(3)]
    print("u32 seq seed0:", a)
    print("gen_rand_seed:", gen_rand_seed("read1/1", "ACGTACGT", "IIIIIIII", 0))


if __name__ == "__main__":
    if sys.argv[1] == "genpairs": pass
    elif sys.argv[1] == "gen":
        cs = gen(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200)
        al = sum(1 for c in cs if c["expected"])
        print(len(cs), "cases;", al, "aligned")
    else:
        selftest()


# ====================================================================== paired-end layer (pe.cpp, aligner_sw_driver.cpp extendSeedsPaired, aln_sink.cpp)
PE_FF, PE_RR, PE_FR, PE_RF = 1, 2, 3, 4
DISCORD, NORMAL, OVERLAP, CONTAIN, DOVETAIL = 0, 1, 2, 3, 4


def mate_dir(pol, is1, fw):
    """pePolicyMateDir -> (left, mfw)"""
    if pol == PE_FF: return (is1 != fw), fw
    if pol == PE_RR: return (is1 == fw), fw
    if pol == PE_FR: return (not fw), (not fw)
    return fw, (not fw)                                   # PE_RF


class PE:
    def __init__(self, pol=PE_FR, minfrag=0, maxfrag=500, dovetail=False, contain=True, olap=True, expand=True, flipping=False):
        self.pol, self.minfrag, self.maxfrag = pol, minfrag, maxfrag
        self.dovetail, self.contain, self.olap, self.expand, self.flipping = dovetail, contain, olap, expand, flipping
        self.mixed = True
        self.discord = True

    def classify(self, off1, len1, fw1, off2, len2, fw2):
        maxfrag = self.maxfrag
        if len1 > maxfrag and self.expand: maxfrag = len1
        if len2 > maxfrag and self.expand: maxfrag = len2
        minfrag = max(self.minfrag, 1)
        pol = self.pol
        if pol in (PE_FF, PE_RR):
            if fw1 != fw2: return DISCORD
            one_left = fw1 if pol == PE_FF else not fw1
        else:
            if fw1 == fw2: return DISCORD
            one_left = fw1 if pol == PE_FR else not fw1
        fraglo = min(off1, off2); fraghi = max(off1 + len1, off2 + len2)
        frag = fraghi - fraglo
        if frag > maxfrag or frag < minfrag: return DISCORD
        lo1, hi1 = off1, off1 + len1 - 1
        lo2, hi2 = off2, off2 + len2 - 1
        containment = (lo1 >= lo2 and hi1 <= hi2) or (lo2 >= lo1 and hi2 <= hi1)
        typ = NORMAL
        olap = False
        if (lo1 <= lo2 and hi1 >= lo2) or (lo1 <= hi2 and hi1 >= hi2) or containment:
            olap = True
            if not self.olap: return DISCORD
            typ = OVERLAP
        if not olap:
            if (one_left and lo2 < lo1) or ((not one_left) and lo1 < lo2): return DISCORD
        if containment:
            if not self.contain: return DISCORD
            typ = CONTAIN
        if (one_left and (hi1 > hi2 or lo2 < lo1)) or ((not one_left) and (hi2 > hi1 or lo1 < lo2)):
            if not self.dovetail: return DISCORD
            typ = DOVETAIL
        return typ

    def other_mate(self, is1, fw, off, maxalcols, reflen, len1, len2):
        oleft, ofw = mate_dir(self.pol, is1, fw)
        alen = len1 if is1 else len2          # note: Bowtie uses 'alen = is1 ? len1 : len2'
        maxfrag, minfrag = self.maxfrag, max(self.minfrag, 1)
        if len1 > maxfrag and self.expand: maxfrag = len1
        if len2 > maxfrag and self.expand: maxfrag = len2
        if not self.expand and (len1 > maxfrag or len2 > maxfrag): return None
        if oleft:
            oll = off + alen - maxfrag
            olr = off + alen - minfrag
            orl = oll
            orr = off + maxfrag - 1
            if not self.olap:
                orr = min(orr, off - 1)
                if orr < olr: olr = orr
            elif not self.dovetail:
                orr = min(orr, off + alen - 1)
            elif (not self.flipping) and maxalcols != -1:
                orr = min(orr, off + alen - 1 + (maxalcols - 1))
        else:
            orr = off + (maxfrag - 1)
            orl = off + (minfrag - 1)
            oll = off + alen - maxfrag
            olr = orr
            if not self.olap:
                oll = max(oll, off + alen)
                if oll > orl: orl = oll
            elif not self.dovetail:
                oll = max(oll, off)
            elif (not self.flipping) and maxalcols != -1:
                oll = max(oll, off - maxalcols + 1)
        return oleft, ofw, oll, olr, orl, orr


class PairCtx:
    """AlnSinkWrap state of a pair + extendSeedsPaired's anchor handling (one object per pair; .m = current anchor mate)."""
    def __init__(self, search, pe, reads, sts):
        self.s, self.pe, self.reads, self.sts = search, pe, reads, sts
        self.m = 0
        self.pairs = []                    # (aln1, aln2)
        self.unp = [[], []]
        self.best_pair = None; self.best2_pair = None
        self.red_mate = [set(), set()]
        self.last_concordant = False
        self.best_unp = [None, None]; self.best2_unp = [None, None]

    def done_concordant(self):
        return len(self.pairs) > self.s.p.mhits

    def report_unp(self, m, aln):
        self.unp[m].append(aln)
        sc = aln.score
        if self.best_unp[m] is None or sc > self.best_unp[m]:
            self.best2_unp[m] = self.best_unp[m]; self.best_unp[m] = sc
        elif self.best2_unp[m] is None or sc > self.best2_unp[m]:
            self.best2_unp[m] = sc
        return len(self.unp[m]) > self.s.p.mhits

    def tighten_ps(self, anchor_score_unused, perfect_pair):
        p = self.s.p
        if p.tighten > 0 and self.best2_pair is not None:
            bp, b2 = self.best_pair, self.best2_pair
            if p.tighten == 1: ps = bp
            elif p.tighten == 2: ps = b2
            else: ps = b2 + ((bp - b2) * 3) // 4
            if p.tighten == 1 and ps < perfect_pair and bp == b2: ps += 1
            if p.tighten >= 2 and ps < perfect_pair: ps += 1
            return ps
        return None

    def anchor(self, search, aln):
        """returns True (policy fulfilled), 'break', or False; sets last_concordant."""
        p = search.p
        m = self.m; o = 1 - m
        sts, st = self.sts, self.sts[m]
        ost = sts[o]
        self.last_concordant = False
        L1, L2 = sts[0]["L"], sts[1]["L"]
        ordlen = ost["L"]
        fw = aln.fw
        off = aln.start
        ominsc = ost["minsc_orig"]
        perfect_pair = 0
        ominsc_cur = ominsc
        ps = self.tighten_ps(None, perfect_pair)
        if ps is not None:
            nc = ps - aln.score
            if nc > ominsc_cur: ominsc_cur = nc
        oreadgaps = p.max_gaps(ominsc_cur)
        orefgaps = oreadgaps
        mate_found = True
        win = self.pe.other_mate(m == 0, fw, off, ordlen + oreadgaps, len(search.ref), L1, L2)
        did_anchor = False
        results = []
        if win is not None:
            oleft, ofw, oll, olr, orl, orr = win
            maxgap = max(oreadgaps, orefgaps, p.maxhalf)
            reflen = len(search.ref)
            if not oleft:   # anchor to the left -> FindMateAnchorLeft
                refl = orl - (ordlen - 1) - maxgap
                refr = orr + maxgap
            else:
                refl = oll - maxgap
                refr = olr + (ordlen - 1) + maxgap
            triml = max(0, -refl); trimr = max(0, refr - (reflen - 1))
            rl, rr = refl + triml, refr - trimr
            if rr >= rl:
                oread = ost["read"] if ofw else ost["rc"]
                opens = ost["pen_fw"] if ofw else ost["pen_rc"]
                forbidden = set()
                st["ex_dps"] += 0
                while True:
                    res = rect_dp(search.ref, rl, rr + 1, oread, opens, p, ominsc_cur, forbidden)
                    if res is None: break
                    forbidden.update(res["cells"])
                    if res["ncols"] > p.n_ceil(ordlen): continue
                    results.append(res)
                    if len(results) > 8 * ordlen + 8: break
        a_cells = None
        mates = []
        for res in results:
            oa = Aln(res, ofw, None)
            if not search.red_overlap_for(ost, oa):
                ost["red_cells"].update(oa.cells)
            mates.append(oa)
        stop = False
        minsc_break = False
        if not mates:
            # no mate alignment: report the anchor unpaired once
            if not self.red_mate_overlap(m, aln):
                self.red_mate[m].update(aln.cells)
                if self.report_unp(m, aln): return True
            return False
        for oa in mates:
            if self.done_concordant():
                # foundMate = false
                if not did_anchor:
                    did_anchor = True
                    if not self.red_mate_overlap(m, aln):
                        self.red_mate[m].update(aln.cells)
                        if self.report_unp(m, aln): return True
                continue
            a1 = aln if m == 0 else oa
            a2 = oa if m == 0 else aln
            pc = self.pe.classify(a1.start, a1.end - a1.start, a1.fw, a2.start, a2.end - a2.start, a2.fw)
            done_unp = False
            if m != 0 or not did_anchor:
                if m == 0: did_anchor = True
                if not self.red_mate_overlap(0, a1):
                    self.red_mate[0].update(a1.cells)
                    if self.report_unp(0, a1): done_unp = True
            if m == 0 or not did_anchor:
                if m != 0: did_anchor = True
                if not self.red_mate_overlap(1, a2):
                    self.red_mate[1].update(a2.cells)
                    if self.report_unp(1, a2): done_unp = True
            done_pair = False
            if pc != DISCORD:
                self.last_concordant = True
                done_pair = self.report_pair(a1, a2)
                if not done_pair:
                    ps = self.tighten_ps(None, perfect_pair)
                    if ps is not None:
                        nc = ps - perfect_pair
                        if nc > st["minsc"]:
                            st["minsc"] = nc
                            if st["minsc"] > aln.score:
                                return "break" if not (done_pair or done_unp) else True
            if done_pair or done_unp:
                return True
        return False

    def red_mate_overlap(self, m, aln):
        return any(c in self.red_mate[m] for c in aln.cells)

    def report_pair(self, a1, a2):
        self.pairs.append((a1, a2))
        sc = a1.score + a2.score
        if self.best_pair is None or sc > self.best_pair:
            self.best2_pair = self.best_pair; self.best_pair = sc
        elif self.best2_pair is None or sc > self.best2_pair:
            self.best2_pair = sc
        return len(self.pairs) > self.s.p.mhits


def _red_overlap_for(self, st, aln):
    return any(c in st["red_cells"] for c in aln.cells)


Search.red_overlap_for = _red_overlap_for


def init_state(search, read, name, qual, seed_override=None):
    p = search.p
    read = read.upper(); L = len(read)
    qv = [ord(c) - 33 for c in qual] if qual else [40] * L
    qasc = qual if qual else "I" * L
    pen_fw = [p.pen(q) for q in qv]
    minsc = p.min_score(L)
    st = dict(minsc=minsc, minsc_orig=minsc, perfect=0, rnd=None, alns=[], best=None, best2=None, seen=set(),
              ex_iters=0, ex_dps=0, L=L, read=read, pen_fw=pen_fw, pen_rc=pen_fw[::-1], rc=rc(read),
              exhausted=False, red_cells=set())
    st["seed"] = gen_rand_seed(name, read, qasc, p.global_seed)
    return st


def align_pair(search, r1, r2, n1, n2, q1, q2, pe):
    """Bowtie 2 paired-end search of one pair (both mates pass the N/length filters)."""
    p = search.p
    sts = [init_state(search, r1, n1, q1), init_state(search, r2, n2, q2)]
    for st in sts:
        if st["L"] < 2 or sum(1 for c in st["read"] if c not in "ACGT") > p.n_ceil(st["L"]):
            return None
    rnd = RandomSource(); rnd.init(sts[0]["seed"] ^ sts[1]["seed"])
    for st in sts: st["rnd"] = rnd
    ctx = PairCtx(search, pe, [r1, r2], sts)
    search.pair = ctx
    p_save = (p.fail_streak,)
    p.fail_streak = (p.fail_streak + 1) // 2          # streak[mate] = ceil(streak / 2)
    nr = (p.rounds + 1) // 2
    intervals = [p.interval(st["L"], paired=True) for st in sts]
    nrounds = [min(nr, iv) for iv in intervals]
    done = [False, False]
    matemap = [0, 1]
    nelt = [0, 0]
    exact = [None, None]
    try:
        for m in (0, 1):
            st = sts[m]
            acgt_ = acgt(st["read"])
            fwr = search.idx.range(st["read"]) if acgt_ else (0, 0)
            rcr = search.idx.range(st["rc"]) if acgt_ else (0, 0)
            exact[m] = [(True, fwr), (False, rcr)]
            nelt[m] = (fwr[1] - fwr[0]) + (rcr[1] - rcr[0])
        if nelt[0] > 0 and nelt[1] > 0 and nelt[0] > nelt[1]: matemap = [1, 0]
        for m in matemap:
            if nelt[m] == 0: continue
            ctx.m = m; search.st = sts[m]
            ret = search.extend_ee(exact=exact[m], mm1=[])
            if ret in ("perfect", "hard") or (ret == "policy" and ctx.done_concordant()): done[m] = True
            if not done[m] and sts[m]["minsc"] == sts[m]["perfect"]: done[m] = True
        nelt = [0, 0]
        mm1s = [None, None]
        for m in (0, 1):
            st = sts[m]
            if done[m]: continue
            search.st = st
            mm1s[m] = search.one_mm_hits() if acgt(st["read"]) else []
            nelt[m] = sum(h["hi"] - h["lo"] for h in mm1s[m])
        matemap = [0, 1]
        if nelt[0] > 0 and nelt[1] > 0 and nelt[0] > nelt[1]: matemap = [1, 0]
        for m in matemap:
            if nelt[m] == 0 or done[m]: continue
            ctx.m = m; search.st = sts[m]
            ret = search.extend_ee(exact=[], mm1=mm1s[m])
            if ret in ("perfect", "hard") or (ret == "policy" and ctx.done_concordant()): done[m] = True
            if not done[m] and sts[m]["minsc"] == sts[m]["perfect"]: done[m] = True
        for roundi in range(p.rounds):
            shs = [None, None]
            for m in matemap:
                if done[m]: continue
                if roundi >= nrounds[m]: continue
                if intervals[m] <= roundi: continue
                offset = (intervals[m] * roundi) // nrounds[m]
                if offset > 0 and p.seed_len + offset > sts[m]["L"]: continue
                search.st = sts[m]
                hits = search.seed_hits(offset, intervals[m])
                sts[m]["nseeds_total"] = search.nseeds_total
                if not hits:
                    done[m] = True; continue
                shs[m] = hits
            uniq = [0.0, 0.0]
            for m in (0, 1):
                if shs[m]:
                    nsd = sts[m]["nseeds_total"]
                    u = 0.0
                    for h in shs[m]:
                        n = h["hi"] - h["lo"]
                        u += 1.0 / float(n * n)
                    uniq[m] = u
            matemap = [0, 1]
            if shs[0] and shs[1] and uniq[1] > uniq[0]: matemap = [1, 0]
            for m in matemap:
                if done[m]: continue
                if not shs[m]: continue
                ctx.m = m; search.st = sts[m]; search.nseeds_total = sts[m]["nseeds_total"]
                search.rank(shs[m], rnd)
                ret = search.extend_seeds(shs[m])
                if ret in ("perfect", "hard"): done[m] = True
                elif ret == "policy" and ctx.done_concordant(): done[m] = True
            for m in (0, 1):
                hs = shs[m]
                if not done[m]:
                    avg = (sum(h["hi"] - h["lo"] for h in hs) // len(hs)) if hs else None
                    if hs and avg < p.seed_boost: done[m] = True
        return finish_pair(search, ctx, rnd, sts)
    finally:
        p.fail_streak = p_save[0]
        search.pair = None


def finish_pair(search, ctx, rnd, sts):
    p, pe = search.p, ctx.pe
    out = {}
    if ctx.pairs:
        buf = sorted(range(len(ctx.pairs)), key=lambda i: (-(ctx.pairs[i][0].score + ctx.pairs[i][1].score), -i))
        shuffle_ties(buf, lambda i: ctx.pairs[i][0].score + ctx.pairs[i][1].score, rnd)
        a1, a2 = ctx.pairs[buf[0]]
        best = a1.score + a2.score
        second = ctx.pairs[buf[1]][0].score + ctx.pairs[buf[1]][1].score if len(buf) > 1 else None
        scmin = p.min_score(sts[0]["L"]) + p.min_score(sts[1]["L"])
        mq = mapq2(best, second, 0, scmin)
        return pair_record(a1, a2, mq, "CP", ctx, second)
    if pe.discord and len(ctx.unp[0]) == 1 and len(ctx.unp[1]) == 1:
        a1, a2 = ctx.unp[0][0], ctx.unp[1][0]
        best = a1.score + a2.score
        scmin = p.min_score(sts[0]["L"]) + p.min_score(sts[1]["L"])
        mq = mapq2(best, None, 0, scmin)
        return pair_record(a1, a2, mq, "DP", ctx, None)
    res = []
    for m in (0, 1):
        al = ctx.unp[m]
        if not al:
            res.append(None); continue
        buf = sorted(range(len(al)), key=lambda i: (-al[i].score, -i))
        shuffle_ties(buf, lambda i: al[i].score, rnd)
        b = al[buf[0]]
        sec = al[buf[1]].score if len(buf) > 1 else None
        mq = mapq2(b.score, sec, 0, p.min_score(sts[m]["L"]))
        res.append(dict(pos=b.start, end=b.end, reverse=not b.fw, cigar=b.cigar, score=b.score, second=sec, mapq=mq))
    if res[0] is None and res[1] is None:
        return None
    return dict(kind="UP", mate1=res[0], mate2=res[1])


def pair_record(a1, a2, mq, kind, ctx, second):
    def one(a):
        return dict(pos=a.start, end=a.end, reverse=not a.fw, cigar=a.cigar, score=a.score)
    up1 = min(a1.start, a2.start)
    dn = max(a1.end, a2.end)
    frag = dn - up1
    # TLEN sign: AlnRes::setFragmentLength
    if a1.start == a2.start:
        up1_is_me = (a1.fw and a2.fw) or (a1.fw and not a2.fw)
    else:
        up1_is_me = a1.start < a2.start
    t1 = frag if up1_is_me else -frag
    # mate 2 perspective
    if a1.start == a2.start:
        if a2.fw and a1.fw and False: up2 = True
        elif a2.fw and not a1.fw: up2 = True
        else: up2 = False
    else:
        up2 = a2.start < a1.start
    t2 = frag if up2 else -frag
    def xs(m, a):
        best = None
        for u in ctx.unp[m]:
            if u.start == a.start and u.fw == a.fw: continue
            if best is None or u.score > best: best = u.score
        return best
    d1, d2 = one(a1), one(a2)
    d1["xs"] = xs(0, a1); d2["xs"] = xs(1, a2)
    return dict(kind=kind, mate1=d1, mate2=d2, mapq=mq, second=second, tlen1=t1, tlen2=t2)


def gen_pairs(out, n_cases, seed=20260706):
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([1500, 2500, 4000])
        g = make_genome(rng, gl, rng.choice([0, 3, 6, 10]))
        search = Search(g, P())
        pe = PE(PE_FR, 0, 500)
        for _ in range(8):
            if len(cases) >= n_cases: break
            L1 = rng.choice([36, 50, 75, 100]); L2 = rng.choice([36, 50, 75, 100])
            ins = rng.randrange(max(L1, L2) + 10, 480) if rng.random() < 0.85 else rng.randrange(520, 900)
            st = rng.randrange(0, gl - ins - 5)
            frag = g[st:st + ins]
            kind = rng.random()
            f1 = mutate_read(rng, frag, 0, L1, False, rng.choice([0, 0, 1, 2, 4]), 1 if 0.8 <= kind < 0.88 else 0, 1 if 0.88 <= kind < 0.95 else 0)
            f2 = mutate_read(rng, frag, ins - L2, L2, True, rng.choice([0, 0, 1, 2, 4]), 0, 0)
            if rng.random() < 0.15: f1, f2 = f2, f1                      # swapped / wrong orientation
            if rng.random() < 0.06:
                f2 = "".join(rng.choice("ACGT") for _ in range(L2))      # mate without a mapping
            name = f"pair{gi}_{len(cases)}"
            res = align_pair(search, f1, f2, name + "/1", name + "/2", None, None, pe)
            cases.append(dict(ref=g, read1=f1, read2=f2, name=name, minins=0, maxins=500, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "genpairs":
    cs = gen_pairs(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200)
    from collections import Counter
    print(Counter((c["expected"] or {}).get("kind", "none") for c in cs))
