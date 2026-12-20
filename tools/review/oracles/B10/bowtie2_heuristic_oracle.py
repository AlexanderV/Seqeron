"""Independent transcription oracle for the Bowtie 2 heuristic read search (R4-WP10; ASSEMBLY-COVER-001).

usage:  python bowtie2_heuristic_oracle.py gen OUT.jsonl [N]     (simulate genomes/reads, write inputs + expected results)
        python bowtie2_heuristic_oracle.py genpairs|gen_ties|gen_onemm OUT.jsonl [N]               (paired-end, repeat gaps, 1-mismatch neighbours)
        python bowtie2_heuristic_oracle.py gen_local|gen_local_ties|gen_local_onemm|gen_local_sat OUT.jsonl [N]   (--local, R5-WP1)
        python bowtie2_heuristic_oracle.py gen_ungapped|genpairs_ee OUT.jsonl [N]                  (default ungappedAlign path; paired ee streaks, R5-WP1)
        python bowtie2_heuristic_oracle.py selftest              (RandomSource / seed-derivation known values)
Run with `python3 -I` (the frozen files are the outputs of these commands with the default seeds and sizes 220 / 180 / 150 / 140 / 220 / 150 / 140 / 130 / 160 / 130).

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

Deviations (documented, not hidden): R4-WP14 transcribed SeedAligner::oneMmSearch order and the single-N rule, SwAligner::nextAlignment for the end-to-end
8/16-bit SSE case (gatherCellsNucleotidesEnd2EndSseU8 candidates sorted by DpBtCandidate::operator<, reportedThrough start skip, the reseed draw per attempt,
backtraceNucleotidesEnd2EndSseU8 as one deterministic path, overlappedCoreDiag from dp_framer.cpp, n-ceil rejection) and the lazy report loop of extendSeeds /
extendSeedsPaired. R5-WP1 (F660-F668) adds `--local` (P(local=True): fill_local / dp_alignments_local = alignNucleotidesLocalSseU8/I16 + gatherCellsNucleotidesLocalSseU8/I16
+ nextAlignment's local branch + backtraceNucleotidesLocalSseU8/I16; local oneMmSearch / exact hits; -L 20 -i S,1,0.75; Perfect = ma*len; mapq_local), the default
SwAligner::ungappedAlign path (bt2_search.cpp doUngapped = true), the strand-aware redundancy cells of RedundantAlns::makeRuns and the paired end-to-end streaks
(nEeFail, mateStreaks_) with the check order of extendSeedsPaired. Still not modelled: --local paired-end (mate-window local DP / otherMate with soft clips), the
--ignore-quals. R9-WP2 (F770-F779) adds the checkpointed backtrace for reads of >= 2000 bases (`ckpt_alignments`, `np_fill`, `Ckpt`, `Tracer`; `gen_ckpt`, `gen_ckpt_local`, `gen_ckpt_tri`, `gen_ckpt_tri_local`, `genpairs_ckpt`, `genpairs_ckpt_local`; `ckpt_selftest`).
"""
import ctypes, itertools, json, math, random, re, sys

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
def kw_local_min(p):
    return getattr(p, "lmin_c", 20.0), getattr(p, "lmin_l", 8.0)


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
        self.n_c, self.n_l = 0.0, f32(0.15)          # aligner_seed_policy.cpp parseString: nCeil.init(LINEAR, 0, DMAX, DEFAULT_N_CEIL_CONST 0.0f, DEFAULT_N_CEIL_LINEAR 0.15f) (R7-WP3: was the stale bt2_search.cpp static 2.0 / 0.1)
        self.n_type = 'L'; self.ignore_quals = False
        self.global_seed = 0
        self.nsm = 5
        self.local = bool(kw.get("local", False))
        self.ungapped = True                        # bt2_search.cpp resetOptions: doUngapped = true (`--no-ungapped` turns it off)
        self.max_ug = 300                           # maxUg
        self.cminlen = 2000; self.cpow2 = 4; self.tri = False   # bt2_search.cpp resetOptions: cminlen = 2000, cpow2 = 4, doTri = false (`--tri`)
        self.ma = 0
        if self.local:                              # --local: bt2_search.cpp ARG_LOCAL + presets.cpp `sensitive-local` + aligner_seed_policy.cpp defaults
            self.seed_len = 20                      # -L 20
            self.ival_c, self.ival_l = 1.0, 0.75    # -i S,1,0.75
            self.ma = 2                             # --ma 2
        self.__dict__.update(kw)
        if self.local and "ma" not in kw:
            self.ma = 2

    def min_score(self, L):
        if self.local:
            # --score-min G,20,8 (SimpleFunc LOG: I + S*log(x), (TAlScore) truncation); setupMinScores clamps a negative minimum to 0
            c, l = kw_local_min(self)
            v = c + l * math.log(L)
            return max(0, int(v))
        v = self.min_c + self.min_l * L
        s = int(v)                                  # (T)ret truncation toward zero
        return min(0, s)

    def scmin_raw(self, L):
        """scoreMin.f(rdlen) unclamped (BowtieMapq2 uses it directly)."""
        if self.local:
            c, l = kw_local_min(self)
            return int(c + l * math.log(L))
        return int(self.min_c + self.min_l * L)

    def perfect(self, L):
        return self.ma * L

    def pen(self, q):
        if self.ignore_quals:                        # --ignore-quals: penMmcType = COST_MODEL_CONSTANT, pens[i] = penMmcMax (scoring.h initPens)
            return self.mmp[0]
        return self.mmp[1] + int(f32(f32(min(q, 40)) / f32(40.0)) * (self.mmp[0] - self.mmp[1]))

    def n_ceil(self, L):
        """nCeil.f<int>(rdlen) (simple_func.h: max(I, min(X, C + L * g(x))), I = 0, X = DMAX; (int) truncation), then min(nceil, rdlen) (bt2_search.cpp)."""
        gx = {'C': 0.0, 'L': float(L), 'S': math.sqrt(L), 'G': math.log(L)}[self.n_type]
        ret = max(0.0, min(1.7976931348623157e308, self.n_c + self.n_l * gx))
        v = 2147483647 if ret >= 2147483647 else int(ret)
        return min(v, L)

    def interval(self, L, paired=False):
        v = int(max(1.0, self.ival_c + self.ival_l * math.sqrt(L)))   # SimpleFunc SQRT, I = 1
        if paired:
            v = int(v * 1.2 + 0.5)
        return max(v, 1)

    def max_gaps(self, minsc, L=0):
        """max(Scoring::maxReadGaps, Scoring::maxRefGaps) (scoring.cpp): the all-match score is turned into gaps until it falls below minsc; a reference gap also
        gives up the match bonus of the read character it replaces."""
        ma = self.ma
        sc, first, num = L * ma, True, 0
        while sc >= minsc:
            if first:
                first = False; sc -= self.rdg[0] + self.rdg[1]
            else:
                sc -= self.rdg[1]
            num += 1
        rd = num - 1
        sc, first, num = L * ma, True, 0
        while sc >= minsc:
            sc -= ma
            if first:
                first = False; sc -= self.rfg[0] + self.rfg[1]
            else:
                sc -= self.rfg[1]
            num += 1
        return max(rd, num - 1)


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


def dp_alignments(ref, ws, we, read, pen, p, minsc, rnd, n_ceil, cap, triml, corel, corer, minsc_now=None):
    """SwAligner::nextAlignment (end-to-end, monotone, 8/16-bit SSE; aligner_sw.cpp + aligner_swsse_ee_u8.cpp) as a lazy sequence.
    gatherCellsNucleotidesEnd2EndSseU8: the last-row cells with score >= minsc, sorted by DpBtCandidate::operator< (score descending, row descending,
    column descending). For every candidate: skip without a draw when its start cell was passed by an earlier backtrace (reportedThrough); else
    `uint32_t reseed = rnd.nextU32() + 1; rnd.init(reseed);` ... `rnd.init(reseed+1)` (8-bit DP while minsc >= -254) or `rnd.init(reseed)`.
    backtraceNucleotidesEnd2EndSseU8: ONE deterministic path (diag, H-up open, F-up extend, H-left open, E-left extend; open before extend in the E and F
    states): every visited cell is marked reported-through at once, and reaching a marked cell fails the attempt (the branch stack cannot help: a popped branch
    cell is marked, so it fails again); a path that touches no core diagonal (overlappedCoreDiag) or has more than n_ceil N columns is rejected; the rejected
    and failed attempts have drawn already and their cells stay marked."""
    if len(read) >= getattr(p, "cminlen", 2000):          # R9-WP2: checkpointed backtrace (aligner_sw.cpp `rdlen >= cperMinlen_`)
        yield from ckpt_alignments(ref, ws, we, read, pen, p, minsc, rnd, n_ceil, cap, triml, corel, corer, minsc_now)
        return
    d = fill_dp(ref, ws, we, read, pen, p)
    H, E, F, Mx, stride, L, W = d["H"], d["E"], d["F"], d["Mx"], d["stride"], d["L"], d["W"]
    U = NEG
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    cands = []
    for j in range(1, W + 1):
        sc = H[L * stride + j]
        if sc > U // 2 and sc >= minsc: cands.append((sc, j))
    cands.sort(key=lambda t: (-t[0], -t[1]))
    reported = set()
    n = 0
    for sc, j0 in cands:
        if sc < (minsc_now() if minsc_now else minsc): continue         # btncand_[cural_].score < minsc: FILT_SCORE, no draw (minsc = the caller's current value)
        if (L, j0) in reported: continue
        reseed = (rnd.u32() + 1) & M32
        rnd.init((reseed + 1) & M32 if minsc >= -254 else reseed)
        i, j, ct = L, j0, "H"
        ops, cells, visited = [], [], []
        ok = True
        while True:
            if (i, j) in reported:
                ok = False; break
            reported.add((i, j)); visited.append((i, j))
            r = i - 1
            gap_ok = p.gbar <= r <= L - 1 - p.gbar
            idx = i * stride + j
            if i == 1:
                ops.append("M"); cells.append((r, ws + j - 1))
                break
            if ct == "E":
                mask_open = H[idx - 1] > U // 2 and H[idx - 1] - rdo == E[idx]
                ops.append("D")
                j -= 1
                ct = "H" if mask_open else "E"
            elif ct == "F":
                mask_open = H[idx - stride] > U // 2 and H[idx - stride] - rfo == F[idx]
                ops.append("I")
                i -= 1
                ct = "H" if mask_open else "F"
            else:
                sc_cur = H[idx]
                mask = 0
                if gap_ok:
                    if H[idx - stride] > U // 2 and sc_cur == H[idx - stride] - rfo: mask |= 1
                    if H[idx - 1] > U // 2 and sc_cur == H[idx - 1] - rdo: mask |= 2
                    if F[idx - stride] > U // 2 and sc_cur == F[idx - stride] - rfe: mask |= 4
                    if E[idx - 1] > U // 2 and sc_cur == E[idx - 1] - rde: mask |= 8
                prev = H[idx - stride - 1] if i > 1 else 0
                if prev > U // 2 and sc_cur == prev + dscore(ref, ws, read, pen, p, i, j): mask |= 16
                if mask & 16:
                    ops.append("M"); cells.append((r, ws + j - 1)); i -= 1; j -= 1
                elif mask & 1: ops.append("I"); i -= 1
                elif mask & 4: ops.append("I"); i -= 1; ct = "F"
                elif mask & 2: ops.append("D"); j -= 1
                elif mask & 8: ops.append("D"); j -= 1; ct = "E"
                else:
                    ok = False; break                   # no way to backtrack from a valid cell cannot happen
        if not ok: continue
        if not any(corel <= (jj - ii + triml) <= corer for (ii, jj) in visited): continue
        ops.reverse(); cells.reverse()
        cig = []
        for o in ops:
            if cig and cig[-1][0] == o: cig[-1][1] += 1
            else: cig.append([o, 1])
        ncols = sum(1 for (r, c) in cells if read[r] not in "ACGT" or ref[c] not in "ACGT")
        if ncols > n_ceil: continue
        first_row, first_col = cells[0][0], cells[0][1] - ws + 1
        res = dict(score=sc, start=ws + first_col - 1, end=ws + j0, cigar="".join(f"{k}{o}" for o, k in cig), cells=cells, ncols=ncols)
        n += 1
        yield res
        if n > cap: return


# ------------------------------------------------------------------ --local: SwAligner (aligner_sw.cpp, aligner_swsse_loc_u8.cpp / _i16.cpp)
def _mask(c):
    i = "ACGT".find(c)
    return 16 if i < 0 else 1 << i


def _code(c):
    i = "ACGT".find(c)
    return 4 if i < 0 else i


STATS = dict(dp=0, sat16=0, ug_ok=0, ug_fail=0, ug_defer=0, skip_start=0, dominated=0, bt_ok=0, bt_fail_reported=0, bt_fail_empty=0, rej_core=0, rej_n=0)


def local_score(p, readc, refc, pen):
    """Scoring::score(rdc, refm, q): -N penalty when the read or the reference character is N, +match bonus on a match, -mismatch penalty otherwise."""
    if readc not in "ACGT" or refc not in "ACGT":
        return -p.np
    return p.ma if readc == refc else -pen


def local_bias(p, read, pen):
    """buildQueryProfileLocalSseU8: bias = - (the most negative score of the query profile over the five reference characters A C G T N)."""
    b = 0
    for refc in "ACGTN":
        for i, rc_ in enumerate(read):
            sc = local_score(p, rc_, refc, pen[i])
            if sc < 0 and sc < -b: b = -sc
    return b


def fill_local(ref, ws, we, read, pen, p):
    """H, E, F of the local DP of one framed rectangle (rows = read characters, columns = reference ws..we-1), floor 0 everywhere (unsigned SSE arithmetic).
    H = max(0, H[i-1][j-1] + s, E, F); E[i][j] = max(E[i][j-1] - rdgExt, H[i][j-1] - rdgOpen); F[i][j] = max(F[i-1][j] - rfgExt, H[i-1][j] - rfgOpen); the
    gap barrier vetoes both in the first and last gbar rows (gbarWords 0xff)."""
    L, W = len(read), we - ws
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    H = [[0] * W for _ in range(L)]; E = [[0] * W for _ in range(L)]; F = [[0] * W for _ in range(L)]
    for j in range(W):
        fc = ref[ws + j]
        for i in range(L):
            s = local_score(p, read[i], fc, pen[i])
            dprev = H[i - 1][j - 1] if (i > 0 and j > 0) else 0
            h = max(0, dprev + s)
            e = f = 0
            if p.gbar <= i <= L - 1 - p.gbar:
                if j > 0: e = max(0, E[i][j - 1] - rde, H[i][j - 1] - rdo)
                if i > 0: f = max(0, F[i - 1][j] - rfe, H[i - 1][j] - rfo)
            E[i][j], F[i][j] = e, f
            H[i][j] = max(h, e, f)
    return H, E, F


def dp_alignments_local(ref, ws, we, read, pen, p, minsc, rnd, n_ceil, cap, triml, corel, corer, minsc_now=None):
    """SwAligner::align + nextAlignment, --local, 8/16-bit SSE (aligner_sw.cpp, aligner_swsse_loc_u8.cpp, aligner_swsse_loc_i16.cpp), as a lazy sequence.
    align: columns are filled left to right; a column whose maximum + bias >= 255 saturates the 8-bit kernel (flag -2: the 16-bit kernel is used, its backtrace
    ends with rnd.init(reseed) instead of init(reseed+1)); a column below minsc stops the fill when even a perfect run of the remaining columns cannot reach minsc
    (colstop); lastsolcol = the last column whose maximum >= minsc. gatherCellsNucleotidesLocalSseU8/I16: candidates are cells of columns <= lastsolcol, row >=
    ceil(minsc/ma)-1 (size_t wrap-around for minsc 0: none), H >= minsc, the cell's read character matches its reference mask and the diagonal successor does
    not (the extra reference character beyond the rectangle is real or N); sorted by DpBtCandidate::operator< (score, row, column all descending).
    nextAlignment: a candidate below the current minsc is skipped; one whose start cell was passed by an earlier backtrace is skipped; one within dpRows/16 (>= 1) rows
    and columns of an earlier attempted candidate (success or failure) is dominated; any other draws reseed = nextU32()+1, init(reseed) and backtraces ONE
    deterministic path (backtraceNucleotidesLocalSseU8/I16: the random choice is compiled out `#if 1`): diag (needs H[row-1][col-1] > 0), H-up open, F-up
    extend, H-left open, E-left extend; the walk stops at a cell without a valid predecessor (H = a fresh start) or at row 0; every visited cell is marked
    reported-through; reaching a marked cell, or a cell whose predecessors exist but are all masked, fails the attempt; the path must touch a core diagonal
    and have at most n_ceil N columns; the rows before/after the path are soft-trimmed."""
    if len(read) >= getattr(p, "cminlen", 2000):          # R9-WP2: checkpointed backtrace
        yield from ckpt_alignments(ref, ws, we, read, pen, p, minsc, rnd, n_ceil, cap, triml, corel, corer, minsc_now)
        return
    L, W = len(read), we - ws
    ma = p.ma
    H, E, F = fill_local(ref, ws, we, read, pen, p)
    bias = local_bias(p, read, pen)
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    def scan(break_on_sat):
        sat_, lastsol_, vmax_, cmx = False, 0, 0, []
        for j in range(W):
            cm = max(H[i][j] for i in range(L))
            cmx.append(cm)
            vmax_ = max(vmax_, cm)
            if break_on_sat and cm + bias >= 255:
                sat_ = True
                break
            if cm < minsc:
                if cm + (W - j - 1) * ma < minsc:
                    break
            else:
                lastsol_ = j
        return sat_, lastsol_, vmax_, cmx

    sat, lastsol, vmax, colmax = scan(True)          # alignNucleotidesLocalSseU8
    STATS["dp"] += 1
    if sat:
        STATS["sat16"] += 1
        _, lastsol, vmax, colmax = scan(False)       # alignNucleotidesLocalSseI16
    if vmax == 0 or vmax < minsc:
        return
    sse8 = not sat
    ncol = lastsol + 1
    minrow = ((minsc + ma - 1) // ma) - 1
    if minrow < 0: minrow = (1 << 64) - 1                     # size_t wrap-around
    cands = []
    for j in range(min(ncol, len(colmax))):
        if colmax[j] < minsc: continue
        for i in range(L):
            if i < minrow: continue
            sc = H[i][j]
            if sc < minsc: continue
            match = (_mask(ref[ws + j]) & (1 << _code(read[i]))) != 0
            succ = False
            if i < L - 1:
                rs = ref[ws + j + 1] if ws + j + 1 < len(ref) else "N"
                succ = (_mask(rs) & (1 << _code(read[i + 1]))) != 0
            if match and not succ: cands.append((sc, i, j))
    cands.sort(key=lambda t: (-t[0], -t[1], -t[2]))
    SQ = max(1, L >> 4)
    reported = set()
    done = []
    n = 0
    for sc, row0, col0 in cands:
        if sc < (minsc_now() if minsc_now else minsc): continue
        if (row0, col0) in reported:
            STATS["skip_start"] += 1; continue
        if any(abs(col0 - c2) <= SQ and abs(row0 - r2) <= SQ for (r2, c2) in done):
            STATS["dominated"] += 1; continue
        reseed = (rnd.u32() + 1) & M32
        rnd.init(reseed)
        res = _bt_local(ref, ws, read, pen, p, H, E, F, row0, col0, sc, reported, triml, corel, corer, n_ceil, rdo, rde, rfo, rfe)
        rnd.init((reseed + 1) & M32 if sse8 else reseed)
        done.append((row0, col0))
        if res is None: continue
        n += 1
        yield res
        if n > cap: return


def _bt_local(ref, ws, read, pen, p, H, E, F, row, col, escore, reported, triml, corel, corer, n_ceil, rdo, rde, rfo, rfe):
    L = len(read)
    row0, col_end = row, col
    ct = "H"
    ops, cells, visited = [], [], []
    while True:
        if (row, col) in reported:
            STATS["bt_fail_reported"] += 1
            return None                                  # canMoveThru = false; the stack only holds cells already marked: the attempt fails
        empty = False
        can_move = True
        cur = None
        if row > 0:
            gaps_ok = not (row < p.gbar or (L - row - 1) < p.gbar)
            if ct == "E":
                sc_cur = E[row][col]
                hl = H[row][col - 1]; el = E[row][col - 1]
                mask = 0
                if hl > 0 and hl - rdo == sc_cur: mask |= 1
                if el > 0 and el - rde == sc_cur: mask |= 2
                orig = mask
                if mask == 3 or mask == 1: cur = "RO"
                elif mask == 2: cur = "RE"
                else: empty = True; can_move = (orig == 0)
            elif ct == "F":
                sc_cur = F[row][col]
                hu = H[row - 1][col]; fu = F[row - 1][col]
                mask = 0
                if hu > 0 and hu - rfo == sc_cur: mask |= 1
                if fu > 0 and fu - rfe == sc_cur: mask |= 2
                orig = mask
                if mask == 3 or mask == 1: cur = "FO"
                elif mask == 2: cur = "FE"
                else: empty = True; can_move = (orig == 0)
            else:
                sc_cur = H[row][col]
                hu = H[row - 1][col]; fu = F[row - 1][col]
                hl = H[row][col - 1] if col > 0 else 0
                el = E[row][col - 1] if col > 0 else 0
                hul = H[row - 1][col - 1] if col > 0 else 0
                sdiag = local_score(p, read[row], ref[ws + col], pen[row])
                mask = 0
                if gaps_ok:
                    if hu > 0 and sc_cur == hu - rfo: mask |= 1
                    if hl > 0 and sc_cur == hl - rdo: mask |= 2
                    if fu > 0 and sc_cur == fu - rfe: mask |= 4
                    if el > 0 and sc_cur == el - rde: mask |= 8
                if hul > 0 and sc_cur == hul + sdiag: mask |= 16
                orig = mask
                if mask & 16: cur = "DG"
                elif mask & 1: cur = "FO"
                elif mask & 4: cur = "FE"
                elif mask & 2: cur = "RO"
                elif mask & 8: cur = "RE"
                else: empty = True; can_move = (orig == 0)
        reported.add((row, col))
        if not can_move:
            STATS["bt_fail_empty"] += 1
            return None
        if empty or row == 0:
            visited.append((row, col))
            break
        visited.append((row, col))
        if cur == "DG":
            ops.append("M"); cells.append((row, col)); row -= 1; col -= 1; ct = "H"
        elif cur == "FO":
            ops.append("I"); row -= 1; ct = "H"
        elif cur == "FE":
            ops.append("I"); row -= 1; ct = "F"
        elif cur == "RO":
            ops.append("D"); col -= 1; ct = "H"
        else:
            ops.append("D"); col -= 1; ct = "E"
    # the last cell: a match bonus (or the mismatch edit) of the start cell
    ops.append("M"); cells.append((row, col))
    if not any(0 <= (cc - rr + triml) and corel <= (cc - rr + triml) <= corer for (rr, cc) in visited):
        STATS["rej_core"] += 1
        return None
    ncols = sum(1 for (r, c) in cells if read[r] not in "ACGT" or ref[ws + c] not in "ACGT")
    if ncols > n_ceil:
        STATS["rej_n"] += 1
        return None
    STATS["bt_ok"] += 1
    ops.reverse(); cells.reverse()
    cig = []
    for o in ops:
        if cig and cig[-1][0] == o: cig[-1][1] += 1
        else: cig.append([o, 1])
    text = "".join(f"{k}{o}" for o, k in cig)
    if row > 0: text = f"{row}S" + text
    if row0 < L - 1: text += f"{L - 1 - row0}S"
    return dict(score=escore, start=ws + col, end=ws + col_end + 1, cigar=text, cells=[(r, ws + c) for (r, c) in cells], ncols=ncols)


def mapq_local(best, sec, scmin, per):
    """BowtieMapq2, local branch (unique.h; the table is checked against the generated bowtie2_local_mapq_oracle.py rows by the unit tests)."""
    diff = max(1, per - scmin)
    over = best - scmin
    def ge(v, fr): return v >= diff * f32(fr)
    if sec is None:
        if ge(over, 0.8): return 44
        if ge(over, 0.7): return 42
        if ge(over, 0.6): return 41
        if ge(over, 0.5): return 36
        if ge(over, 0.4): return 28
        if ge(over, 0.3): return 24
        return 22
    bd = abs(abs(best) - abs(sec))
    if ge(bd, 0.9): return 40
    if ge(bd, 0.8): return 39
    if ge(bd, 0.7): return 38
    if ge(bd, 0.6): return 37
    if ge(bd, 0.5): return 35 if over == diff else (25 if ge(over, 0.5) else 20)
    if ge(bd, 0.4): return 34 if over == diff else (21 if ge(over, 0.5) else 19)
    if ge(bd, 0.3): return 33 if over == diff else (18 if ge(over, 0.5) else 16)
    if ge(bd, 0.2): return 32 if over == diff else (17 if ge(over, 0.5) else 12)
    if ge(bd, 0.1): return 31 if over == diff else (14 if ge(over, 0.5) else 9)
    if bd > 0: return 11 if ge(over, 0.5) else 2
    return 1 if ge(over, 0.5) else 0


def ungapped_align(read, pens, ref, off, p, minsc, nceil):
    """SwAligner::ungappedAlign (aligner_sw.cpp), overhang not allowed (gReportOverhangs = false): the whole read on the diagonal `off`. End-to-end (monotone): the
    score may never fall below minsc and Ns never exceed nceil. Local: the best-scoring stretch (a floor at 0 restarts it); more than one distinct stretch = -1
    (defer to the DP aligner). Returns (1, result), (0, None) = failed, (-1, None) = no decision."""
    L = len(read)
    code, res = _ungapped_align(read, pens, ref, off, p, minsc, nceil)
    STATS["ug_ok" if code == 1 else "ug_fail" if code == 0 else "ug_defer"] += 1
    return code, res


def _ungapped_align(read, pens, ref, off, p, minsc, nceil):
    L = len(read)
    if off < 0 or off + L > len(ref):
        return 0, None
    seg = ref[off:off + L]
    ns = 0
    rowi, rowf = 0, L - 1
    if p.ma == 0:
        score = 0
        for i in range(L):
            a, b = read[i], seg[i]
            if a not in "ACGT" or b not in "ACGT": ns += 1
            score += local_score(p, a, b, pens[i])
            if score < minsc or ns > nceil:
                return 0, None
    else:
        score = 0
        score_max = 0
        lastfloor = 0
        rowi = None
        sols = 0
        for i in range(L):
            a, b = read[i], seg[i]
            if a not in "ACGT" or b not in "ACGT": ns += 1
            score += local_score(p, a, b, pens[i])
            if score >= minsc and score >= score_max:
                score_max = score
                rowf = i
                if rowi != lastfloor:
                    rowi = lastfloor
                    sols += 1
            if score <= 0:
                score = 0
                lastfloor = i + 1
        if ns > nceil or score_max < minsc:
            return 0, None
        if sols > 1:
            return -1, None
        score = score_max
    cells = [(i, off + i) for i in range(rowi, rowf + 1)]
    text = f"{rowf - rowi + 1}M"
    if rowi > 0: text = f"{rowi}S" + text
    if rowf < L - 1: text += f"{L - 1 - rowf}S"
    ncols = sum(1 for (r, c) in cells if read[r] not in "ACGT" or ref[c] not in "ACGT")
    return 1, dict(score=score, start=off + rowi, end=off + rowf + 1, cigar=text, cells=cells, ncols=ncols)


def dscore(ref, ws, read, pen, p, i, j):
    """score of read[i-1] against ref[ws+j-1]"""
    rc_, fc = read[i - 1], ref[ws + j - 1]
    return -p.np if (rc_ not in "ACGT" or fc not in "ACGT") else (0 if rc_ == fc else -pen[i - 1])


def fill_dp(ref, ws, we, read, pen, p):
    """The matrices of one framed rectangle (rows 1..L = read characters, columns 1..W = reference ws..we-1); H = max(diag, E, F); gaps only inside the gap barrier."""
    L, W = len(read), we - ws
    U = NEG
    size = (L + 1) * (W + 1)
    H = [U] * size; E = [U] * size; F = [U] * size; Mx = [U] * size
    stride = W + 1
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    for i in range(1, L + 1):
        r = i - 1
        gap_ok = p.gbar <= r <= L - 1 - p.gbar
        for j in range(1, W + 1):
            s = dscore(ref, ws, read, pen, p, i, j)
            prev = 0 if i == 1 else H[(i - 1) * stride + j - 1]
            m = U if prev <= U // 2 else prev + s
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
    return dict(H=H, E=E, F=F, Mx=Mx, stride=stride, L=L, W=W)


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
        # H-state cell of backtraceNucleotidesEnd2EndSseU8 (the random selection is compiled out, `#if 1`): diag, then H-up open / F-up extend (a reference
        # gap), then H-left open / E-left extend (a read gap)
        if Mx[idx] == H[idx]: return "M"
        return "F" if F[idx] == H[idx] else "E"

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
            # E state: mask bit 0 = open from H(left), bit 1 = extend from E(left); both set -> "Pick H -> E cell" (open) first
            if H[left] > U // 2 and H[left] - rdo == E[idx]: state = state_of(left)
            else: state = "E"
            j -= 1
        else:
            ops.append("I")
            up = idx - stride
            if H[up] > U // 2 and H[up] - rfo == F[idx]: state = state_of(up)
            else: state = "F"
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
def redundancy_cells(d, fw):
    """RedundantAlns::makeRuns (aligner_result.cpp): the cells of an alignment as the old per-cell walk visits them. Rows run from the first row that is not
    soft-trimmed on the left for readExtentRows() rows; row i covers columns [left, right), right = left + 1 + the number of read gaps at pos i+1 (none on the
    last row); the next row's left is right, or right - 1 if the row is a reference gap. Cells of the two strands never compare (a.fw == q.fw)."""
    ops, lead = [], 0
    toks = re.findall(r"(\d+)([MIDS])", d["cigar"])
    for idx, (n, o) in enumerate(toks):
        if o == "S":
            if idx == 0: lead = int(n)
            continue
        ops += [o] * int(n)
    row = 0
    ins_rows, dcount = set(), {}
    for o in ops:
        if o == "M": row += 1
        elif o == "I": ins_rows.add(row); row += 1
        else: dcount[row] = dcount.get(row, 0) + 1
    nrows = row
    left = d["start"]
    cells = []
    for i in range(nrows):
        right = left + 1
        if i < nrows - 1: right += dcount.get(i + 1, 0)
        for c in range(left, right): cells.append((fw, lead + i, c))
        left = right + (0 if i in ins_rows else 1) - 1
    return cells


class Aln:
    def __init__(self, d, fw, minsc_params):
        self.__dict__.update(d)
        self.fw = fw
        self.cellset = set(d["cells"])
        self.rcells = redundancy_cells(d, fw)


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


def norm_gaps_left(cigar, start, read, ref):
    """F860 / A23-12: reported gap runs are left-normalised (observed with bowtie2 2.5.2, rule fitted on 300/300 real gapped reads; the source locus is not known).
    Every I/D run moves left through aligned columns that are matches on both sides of the swap (read base == reference base before the gap == the base the gap
    gives up), as long as one aligned column stays in front of the first gap; score and spans are unchanged.  `read` is the read in reference orientation,
    `ref` the upper-case reference, `start` the 0-based reference position of the first M/D column.  Port of SequenceAssembler.NormalizeGapsLeft."""
    toks = re.findall(r"(\d+)([MIDS])", cigar)
    if not any(o in "ID" for _, o in toks):
        return cigar
    ops = [o for n, o in toks for _ in range(int(n))]
    moved = True
    while moved:
        moved = False
        rr, ff, ri, fi = [], [], 0, start
        for o in ops:
            rr.append(ri); ff.append(fi)
            if o == "M": ri += 1; fi += 1
            elif o in "IS": ri += 1
            else: fi += 1
        idx = 2
        while idx < len(ops) and not moved:
            op = ops[idx]
            if op in "ID" and ops[idx - 1] == "M" and ops[idx - 2] == "M":
                end = idx
                while end < len(ops) and ops[end] == op: end += 1
                g = end - idx
                b = read[rr[idx - 1]]
                if b in "ACGT" and b == ref[ff[idx - 1]]:
                    swapped = ref[ff[idx] + g - 1] if op == "D" else read[rr[idx] + g - 1]
                    if swapped == b:
                        ops[idx - 1] = op; ops[end - 1] = "M"; moved = True
            idx += 1
    out = []
    for o in ops:
        if out and out[-1][1] == o: out[-1][0] += 1
        else: out.append([1, o])
    return "".join(f"{n}{o}" for n, o in out)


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
        perfect = p.perfect(L)
        ns = sum(1 for c in read if c not in "ACGT")
        if L < 2 or ns > p.n_ceil(L):
            return None
        if perfect < minsc:                         # Scoring::scoreFilter (rdlen * match(30) >= minsc)
            return None
        seed = gen_rand_seed(name, read, qasc, p.global_seed)
        rnd = RandomSource(); rnd.init(seed)
        interval = p.interval(L)
        nrounds = min(p.rounds, interval)
        st = dict(minsc=minsc, perfect=perfect, rnd=rnd, alns=[], best=None, best2=None, seen=set(),
                  ex_iters=0, ex_dps=0, ex_ugs=0, L=L, read=read, pen_fw=pen_fw, pen_rc=pen_rc, rc=rc(read),
                  exhausted=False, red_cells=set(), ex_range_fw=[], ex_range_rc=[])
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
            mm1 = self.one_mm_hits()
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
        return any(c in self.st["red_cells"] for c in aln.rcells)

    # ---- end-to-end hits (eeSaTups + the eeMode part of extendSeeds)
    def one_mm_hits(self):
        """SeedAligner::oneMmSearch (aligner_seed.cpp, rep1mm): the 1-mismatch end-to-end SA ranges in the order of hits.add1mmEe.
        Per strand (fw read, then rc): ebwtfw = true (forward index, right to left: the near half = the last len/2 bases must match exactly, the mismatch is
        found at dep >= len/2, i.e. read position len-1-dep, descending), then ebwtfw = false (mirror index, left to right: near half = the first ceil(len/2)
        bases, mismatch position dep ascending). Substituted bases run A, C, G, T (clo..chi). A read with one N: the N is the mismatch (an N in the near
        half skips the pass); more than one N: no hit. Score = (len-1)*match + sc.score(rdc, 1<<j, q) >= minsc (end-to-end)."""
        st, p = self.st, self.p
        out = []
        read, L = st["read"], st["L"]
        ns = sum(1 for c in read if c not in "ACGT")
        if ns > 1: return out
        L = st["L"]
        half_fw = L >> 1
        half_bw = L >> 1
        if L & 1: half_bw += 1
        for fw in (True, False):
            q = read if fw else rc(read)
            pens = st["pen_fw"] if fw else st["pen_rc"]
            for ebwtfw in (True, False):
                nea = half_fw if ebwtfw else half_bw
                seq = q if ebwtfw else q[::-1]          # patFw / patFwRev (patRc / patRcRev)
                if any(seq[L - dep - 1] not in "ACGT" for dep in range(nea)): continue   # N in the near portion
                for dep in range(nea, L):
                    pos = L - dep - 1 if ebwtfw else dep   # position in the strand's own read coordinates
                    rdc = q[pos]
                    isn = rdc not in "ACGT"
                    if isn and p.n_ceil(L) == 0: break
                    if ns == 1 and not isn: continue
                    pen = -p.np if isn else -pens[pos]
                    sc = (L - 1) * p.ma + pen                       # score = (len-1)*match + sc.score(rdc, 1<<j, quc-33)
                    if p.local and not (pos * p.ma + pen > 0 and (L - 1 - pos) * p.ma + pen > 0):
                        continue                                    # --local: the end-to-end alignment must stay above 0 on both flanks (locscore_fw / locscore_bw)
                    if sc < st["minsc"]: continue
                    for b in "ACGT":
                        if b == rdc: continue
                        s2 = q[:pos] + b + q[pos + 1:]
                        lo, hi = self.idx.range(s2)
                        if hi > lo:
                            out.append(dict(fw=fw, lo=lo, hi=hi, score=sc))
        return out

    def entry_tighten(self):
        """extendSeedsPaired start: with a second-best pair known the anchor's minimum score is raised to the tightened pair score minus the opposite mate's perfect score."""
        if self.pair is None: return
        st = self.st
        sts = self.pair.sts
        ost = sts[1 - self.pair.m]
        ps = self.pair.tighten_ps(None, sts[0]["perfect"] + sts[1]["perfect"])
        if ps is not None:
            nc = ps - ost["perfect"]
            if nc > st["minsc"]: st["minsc"] = nc

    def extend_ee(self, exact, mm1):
        p, st = self.p, self.st
        self.entry_tighten()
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
                    satpos.append(dict(fw=fw, top=tops[k], width=w, score=p.perfect(L), rand=r))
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
        ee_fail = 0
        mate_streaks = [0] * len(satpos)
        for si, sp in enumerate(satpos):
            if sp["score"] < st["minsc"]:
                return "perfect"
            first = True
            while not sp["rand"].done():
                if st["minsc"] == st["perfect"]:
                    if sp["score"] < st["perfect"]:
                        return "perfect"
                elif sp["score"] < st["minsc"]:
                    break
                if st["ex_dps"] >= p.max_dp or st["ex_iters"] >= p.max_iters or st["ex_ugs"] >= p.max_ug:
                    return "hard"
                if self.pair is not None:
                    if ee_fail >= p.fail_streak:                         # eeMode && prm.nEeFail >= maxEeStreak
                        STATS["ee_soft"] = STATS.get("ee_soft", 0) + 1
                        return "soft"
                    if mate_streaks[si] >= 10:                           # mateStreaks_[i] >= maxMateStreak: this range is done
                        STATS["ee_mate_skip"] = STATS.get("ee_mate_skip", 0) + 1
                        sp["rand"].cur = sp["rand"].n
                        break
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
                    else:
                        score += p.ma
                    cells.append((r, toff + r))
                aln = Aln(dict(score=score, start=toff, end=toff + L, cigar=f"{L}M", cells=cells, ncols=0), fw, None)
                if self.pair is not None: ee_fail += 1                   # nEeFail++: failed until proven successful
                if self.red_overlap(aln):
                    if self.pair is not None: mate_streaks[si] += 1
                    continue
                st["red_cells"].update(aln.rcells)
                if self.pair is not None:
                    if self.pair.anchor(self, aln) is True: return "policy"
                    if self.pair.last_concordant:
                        ee_fail = 0; mate_streaks[si] = 0
                    else:
                        mate_streaks[si] += 1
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
        self.entry_tighten()
        rnd = st["rnd"]
        L = st["L"]
        nsm = p.nsm
        maxelt = p.max_iters
        # prioritizeSATups (seedmms = 0, R10-WP18 / F862): a seed hit inside the extended boundaries of a hit already processed for this read (rank order, same
        # strand) whose range is at least as large is skipped (nrange--, nelt -= sz); kept hits record their own extended boundaries (seedExRangeFw_/Rc_).
        sat = []
        nelt_total = 0
        for h in hits:
            size = h["hi"] - h["lo"]
            rng = st["ex_range_fw"] if h["fw"] else st["ex_range_rc"]
            if any(o <= h["rdoff"] and o + ln >= h["rdoff"] + h["seedlen"] and size <= sz for (o, ln, sz) in rng):
                continue
            nelt_total += size
            nlex, nrex = self.extend_len(h)
            if nlex > 0 or nrex > 0:
                rng.append((h["rdoff"] - (nlex if h["fw"] else nrex), h["seedlen"] + nlex + nrex, size))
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
        st_ug_fail = 0
        mate_streaks = [0] * len(satpos)
        while True:
            if neltleft == 0: break
            if st["minsc"] == st["perfect"]: return "perfect"
            for i, sp in enumerate(satpos):
                is_small = sp["n"] < nsm
                first = True
                riter = 0
                while (not rands[i].done()) and (first or is_small):
                    riter += 1
                    if st["minsc"] == st["perfect"]:
                        return "perfect"
                    if st["ex_dps"] >= p.max_dp: return "hard"
                    if st["ex_ugs"] >= p.max_ug: return "hard"
                    if st["ex_iters"] >= p.max_iters: return "hard"
                    if self.pair is not None:               # extendSeedsPaired: perfect, hard limits, then the streak limits, then the per-range mate streak
                        if st_dp_fail >= p.fail_streak: return "soft"
                        if st_ug_fail >= p.fail_streak: return "soft"
                        if mate_streaks[i] >= 10:
                            rands[i].cur = rands[i].n      # setDone
                            break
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
                    gaps = p.max_gaps(minsc, L)
                    maxgap = min(gaps, p.maxhalf)
                    ug_result = None
                    if p.ungapped and gaps == 0:
                        # SwDriver::extendSeeds: doUngapped && (maxReadGaps == 0 && maxRefGaps == 0) -> SwAligner::ungappedAlign on the seed diagonal
                        read_u = st["read"] if fw else st["rc"]
                        code, ug_res = ungapped_align(read_u, st["pen_fw"] if fw else st["pen_rc"], self.ref, refoff, p, minsc, p.n_ceil(L))
                        self.add_diag(fw, refoff, refoff)
                        st["ex_ugs"] += 1
                        if self.pair is not None:
                            st_ug_fail += 1                  # failed until proven successful
                        if code == 0:
                            if self.pair is None:
                                st_ug_fail += 1
                                if st_ug_fail >= p.fail_streak: return "soft"
                            continue
                        elif code == -1:
                            if self.pair is None:
                                st_ug_fail += 1
                                if st_ug_fail >= p.fail_streak: return "soft"
                        else:
                            if self.pair is None: st_ug_fail = 0
                            ug_result = ug_res
                    refl = refoff - 2 * maxgap
                    refr = refoff + (L - 1) + 2 * maxgap
                    reflen = len(self.ref)
                    triml = max(0, -refl)
                    trimr = max(0, refr - (reflen - 1))
                    rl, rr = refl + triml, refr - trimr
                    self.add_diag(fw, refoff, refoff)
                    if ug_result is None:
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
                        dpf = dp_alignments_local if p.local else dp_alignments
                        gen = dpf(self.ref, rl, rr + 1, read, pens, p, minsc, rnd, p.n_ceil(L), 8 * L + 8, triml, maxgap, 3 * maxgap, lambda: st["minsc"])
                        first_res = next(gen, None)
                        if self.pair is None:
                            if first_res is None:
                                st_dp_fail += 1
                                if st_dp_fail >= p.fail_streak:
                                    return "soft"
                                continue
                            st_dp_fail = 0
                        elif first_res is None:
                            continue
                    else:
                        gen = iter(())
                        first_res = ug_result
                    found_conc = False

                    def lazy(first, g):
                        yield first
                        yield from g
                    for res in lazy(first_res, gen):
                        aln = Aln(res, fw, None)
                        if self.red_overlap(aln):
                            continue
                        st["red_cells"].update(aln.rcells)
                        if self.pair is not None:
                            r = self.pair.anchor(self, aln)
                            found_conc = found_conc or self.pair.last_concordant
                            if r == "break": break
                            if r: return "policy"
                        elif self.report(aln):
                            return "policy"
                    if self.pair is not None:
                        if found_conc:
                            if ug_result is not None: st_ug_fail = 0
                            else: st_dp_fail = 0
                            mate_streaks[i] = 0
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
        mq = mapq_local(best.score, second, p.scmin_raw(L), p.perfect(L)) if p.local else mapq2(best.score, second, 0, p.min_score(L))
        return dict(pos=best.start, end=best.end, reverse=not best.fw,
                    cigar=norm_gaps_left(best.cigar, best.start, st["read"] if best.fw else st["rc"], self.ref), score=best.score,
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
            if rng.random() < 0.12:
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


def stream_double(tok):
    """`istringstream(tok) >> double` (PARSE_FUNC): longest numeric prefix after white space, 0 when the token does not start with a number (C++11 failed extraction)."""
    m = re.match(r"\s*[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", tok)
    return float(m.group(0)) if m else 0.0


def parse_nceil(arg):
    """bt2_search.cpp ARG_N_CEIL + aligner_seed_policy.cpp PARSE_FUNC(nCeil) + SimpleFunc::parseType; returns (type, const, coeff).
    R16-WP4 (F1350): with one or two tokens "L," is ALWAYS prepended (`polstr += "L," + args[0]`, bt2_search.cpp:1503), so `C,3` is `L,C,3` = type L, constant 0 (the token "C" reads as 0), coefficient 3;
    confirmed by the real binary (`--n-ceil C,1` aligns reads with two N columns)."""
    args = arg.split(",")
    if len(args) > 3 or len(args) == 0 or not arg:
        raise ValueError(arg)
    pol = args if len(args) == 3 else ["L"] + args
    typ = {"C": "C", "Constant": "C", "L": "L", "Linear": "L", "S": "S", "Sqrt": "S", "G": "G", "Log": "G"}[pol[0]]
    c, k = 0.0, 0.15          # DEFAULT_N_CEIL_CONST (0.0f), DEFAULT_N_CEIL_LINEAR (0.15f) widened as the defaults of nCeil.init
    k = float(f32(0.15))
    if len(pol) >= 2: c = stream_double(pol[1])
    if len(pol) >= 3: k = stream_double(pol[2])
    return typ, c, k


def gen_nceil(out, n_cases, seed=20261205):
    """R7-WP3: --n-ceil function forms (C/L/S/G, 1-3 tokens) and --ignore-quals on single reads with 0-9 N columns."""
    rng = random.Random(seed)
    forms = ["L,0,0.15", "0,0.15", "L,0,0.05", "C,3", "C,0", "3", "G,0,2", "S,1,0.5", "S,0,1", "Linear,1,0.1", "Sqrt,2", "Log,1,1", "0.5", "L,2,0.2", "C,100", "G,2"]
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([600, 900, 1400])
        g = make_genome(rng, gl, rng.choice([0, 2, 5]))
        form = rng.choice(forms)
        iq = rng.random() < 0.5
        typ, c, k = parse_nceil(form)
        search = Search(g, P(n_type=typ, n_c=c, n_l=k, ignore_quals=iq))
        for _ in range(6):
            if len(cases) >= n_cases: break
            L = rng.choice([20, 30, 36, 50, 75, 100])
            st = rng.randrange(0, gl - L - 10)
            nmm = rng.choice([0, 0, 1, 2, 3])
            read = mutate_read(rng, g, st, L, rng.random() < 0.5, nmm, 0, 0)
            for _i in range(rng.choice([0, 1, 2, 3, 4, 6, 9])):
                i = rng.randrange(len(read)); read = read[:i] + "N" + read[i + 1:]
            name = f"nc{gi}_{len(cases)}"
            qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read) if rng.random() < 0.7 else None
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, nceil=form, ignore_quals=iq, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "gen_nceil":
    cs = gen_nceil(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 150)
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned;", sum(1 for c in cs if c["ignore_quals"]), "ignore-quals;", sum(1 for c in cs if c["read"].count("N") > 0), "with N")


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
    elif sys.argv[1] == "selftest":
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


class Rep:
    """ReportingState (aln_sink.cpp/.h, -M mode, paired read): doneConcord/doneDiscord/doneUnpair1,2 and done_ (updateDone is only called where the C++ calls it)."""
    def __init__(self, mixed, discord, mhits):
        self.mhits = mhits
        self.done_concord = False
        self.done_discord = not discord
        self.done_unp = [not mixed, not mixed]
        self.n_conc = 0; self.n_unp = [0, 0]
        self.done = False
        self.update_done()

    def update_done(self):
        self.done = self.done_unp[0] and self.done_unp[1] and self.done_discord and self.done_concord

    def found_concordant(self):
        self.n_conc += 1
        if self.n_conc > self.mhits: self.done_concord = True      # areDone: mhitsSet, cnt > mhits (exit = SHORT_CIRCUIT_M: unpaired not trumped)
        self.done_discord = True
        self.update_done()
        return self.done

    def found_unpaired(self, m):
        self.n_unp[m] += 1
        if not self.done_unp[m]:
            if self.n_unp[m] > self.mhits:
                self.done_unp[m] = True
                self.update_done()
        if self.n_unp[m] > 1:
            self.done_discord = True                                # no updateDone here (as in the C++)
        return self.done

    def done_with_mate(self, m):
        if not self.done_unp[m] or not self.done_concord: return False
        if not self.done_discord and self.n_unp[m] == 0: return False
        return True


class PairCtx:
    """AlnSinkWrap state of a pair + extendSeedsPaired's anchor handling (one object per pair; .m = current anchor mate)."""
    def __init__(self, search, pe, reads, sts, filt=(True, True)):
        self.s, self.pe, self.reads, self.sts = search, pe, reads, sts
        self.filt = list(filt)
        self.rep = Rep(pe.mixed, pe.discord, search.p.mhits)
        self.m = 0
        self.pairs = []                    # (aln1, aln2)
        self.unp = [[], []]
        self.best_pair = None; self.best2_pair = None
        self.red_mate = [set(), set()]
        self.last_concordant = False
        self.best_unp = [None, None]; self.best2_unp = [None, None]

    def done_concordant(self):
        return self.rep.done_concord

    def report_unp(self, m, aln):
        self.unp[m].append(aln)
        self.rep.found_unpaired(m)
        sc = aln.score
        if self.best_unp[m] is None or sc > self.best_unp[m]:
            self.best2_unp[m] = self.best_unp[m]; self.best_unp[m] = sc
        elif self.best2_unp[m] is None or sc > self.best2_unp[m]:
            self.best2_unp[m] = sc
        return self.rep.done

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
        # swMateImmediately is cleared when the opposite mate is done but the anchor is not; foundMate = !oppFilt (extendSeedsPaired).
        if not self.filt[o] or (self.rep.done_with_mate(o) and not self.rep.done_with_mate(m)):
            return self.anchor_only(m, aln, False)
        L1, L2 = sts[0]["L"], sts[1]["L"]
        ordlen = ost["L"]
        fw = aln.fw
        off = aln.start
        ominsc = ost["minsc_orig"]
        perfect_pair = sts[0]["perfect"] + sts[1]["perfect"]
        ominsc_cur = ominsc
        ps = self.tighten_ps(None, perfect_pair)
        if ps is not None:
            nc = ps - aln.score
            if nc > ominsc_cur: ominsc_cur = nc
        oreadgaps = p.max_gaps(ominsc_cur, ordlen)
        orefgaps = oreadgaps
        mate_found = True
        win = self.pe.other_mate(m == 0, fw, off, ordlen + oreadgaps, len(search.ref), L1, L2)
        did_anchor = False
        mate_gen = None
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
                st["ex_dps"] += 0
                dpf = dp_alignments_local if p.local else dp_alignments
                mate_gen = dpf(search.ref, rl, rr + 1, oread, opens, p, ominsc_cur, st["rnd"], p.n_ceil(ordlen), 8 * ordlen + 8, triml, maxgap, (refr - refl + 1) - maxgap - 1)
        a_cells = None

        def mate_stream(g):
            for res in g:
                oa = Aln(res, ofw, None)
                if not search.red_overlap_for(ost, oa):
                    ost["red_cells"].update(oa.rcells)
                yield oa
        mates_it = mate_stream(mate_gen) if mate_gen is not None else iter(())
        first_mate = next(mates_it, None)
        mates = [] if first_mate is None else itertools.chain([first_mate], mates_it)
        stop = False
        minsc_break = False
        if first_mate is None:
            # no mate alignment (foundMate = false): report the anchor unpaired once
            return self.anchor_only(m, aln, False)
        for oa in mates:
            if self.done_concordant():
                # foundMate = false
                if not did_anchor:
                    did_anchor = True
                    if self.anchor_only(m, aln, True): return True
                continue
            a1 = aln if m == 0 else oa
            a2 = oa if m == 0 else aln
            pc = self.pe.classify(a1.start, a1.end - a1.start, a1.fw, a2.start, a2.end - a2.start, a2.fw)
            done_unp = False
            if m != 0 or not did_anchor:
                if m == 0: did_anchor = True
                if not self.red_mate_overlap(0, a1):
                    self.red_mate[0].update(a1.rcells)
                    if self.report_unp(0, a1): done_unp = True
            if m == 0 or not did_anchor:
                if m != 0: did_anchor = True
                if not self.red_mate_overlap(1, a2):
                    self.red_mate[1].update(a2.rcells)
                    if self.report_unp(1, a2): done_unp = True
            done_pair = False
            if pc != DISCORD:
                self.last_concordant = True
                done_pair = self.report_pair(a1, a2)
                if not done_pair:
                    ps = self.tighten_ps(None, perfect_pair)
                    if ps is not None:
                        nc = ps - ost["perfect"]
                        if nc > st["minsc"]:
                            st["minsc"] = nc
                            if st["minsc"] > aln.score:
                                return "break"                  # C++ `break` leaves the mate loop before the donePaired/doneUnpaired check
            if done_pair or done_unp:
                return True
            if self.rep.done_with_mate(m):
                return True
        return False

    def anchor_only(self, m, aln, in_loop):
        """The `else if((mixed || discord) && !didAnchor)` / `else if(found)` branches: report the anchor as an unpaired alignment (unless doneUnpaired), then
        EXTEND_POLICY_FULFILLED when the sink is done with the anchor mate."""
        if not (self.pe.mixed or self.pe.discord): return False
        if not self.rep.done_unp[m]:
            if not self.red_mate_overlap(m, aln):
                self.red_mate[m].update(aln.rcells)
                if self.report_unp(m, aln): return True
        return self.rep.done_with_mate(m)

    def red_mate_overlap(self, m, aln):
        return any(c in self.red_mate[m] for c in aln.rcells)

    def report_pair(self, a1, a2):
        self.pairs.append((a1, a2))
        sc = a1.score + a2.score
        if self.best_pair is None or sc > self.best_pair:
            self.best2_pair = self.best_pair; self.best_pair = sc
        elif self.best2_pair is None or sc > self.best2_pair:
            self.best2_pair = sc
        self.rep.found_concordant()
        return self.rep.done


def _red_overlap_for(self, st, aln):
    return any(c in st["red_cells"] for c in aln.rcells)


Search.red_overlap_for = _red_overlap_for


def init_state(search, read, name, qual, seed_override=None):
    p = search.p
    read = read.upper(); L = len(read)
    qv = [ord(c) - 33 for c in qual] if qual else [40] * L
    qasc = qual if qual else "I" * L
    pen_fw = [p.pen(q) for q in qv]
    minsc = p.min_score(L)
    st = dict(minsc=minsc, minsc_orig=minsc, perfect=p.perfect(L), rnd=None, alns=[], best=None, best2=None, seen=set(),
              ex_iters=0, ex_dps=0, ex_ugs=0, L=L, read=read, pen_fw=pen_fw, pen_rc=pen_fw[::-1], rc=rc(read),
              exhausted=False, red_cells=set(), ex_range_fw=[], ex_range_rc=[])
    st["seed"] = gen_rand_seed(name, read, qasc, p.global_seed)
    return st


def align_pair(search, r1, r2, n1, n2, q1, q2, pe):
    """Bowtie 2 paired-end search of one pair (multiseedSearchWorker, paired branch). A mate that fails the N / score / length filter is `done` from the start
    (R8-WP2): the pair is then searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, RNG seeded by read_a only), the filtered
    mate is the `oppFilt` of extendSeedsPaired (foundMate = !oppFilt: the anchor is reported unpaired) and the mate order / exact-hit passes need both mates."""
    p = search.p
    sts = [init_state(search, r1, n1, q1), init_state(search, r2, n2, q2)]
    filt = []
    for st in sts:
        bad = st["L"] < 2 or sum(1 for c in st["read"] if c not in "ACGT") > p.n_ceil(st["L"]) or st["perfect"] < st["minsc"]
        filt.append(not bad)
    if not filt[0] and not filt[1]:
        return None
    both = filt[0] and filt[1]
    rnd = RandomSource(); rnd.init(sts[0]["seed"] ^ sts[1]["seed"] if both else sts[0]["seed"])
    for st in sts: st["rnd"] = rnd
    ctx = PairCtx(search, pe, [r1, r2], sts, filt)
    search.pair = ctx
    p_save = (p.fail_streak,)
    if both: p.fail_streak = (p.fail_streak + 1) // 2          # streak[mate] = ceil(streak / 2)
    nr = (p.rounds + 1) // 2 if both else p.rounds
    intervals = [p.interval(st["L"], paired=both) for st in sts]
    nrounds = [min(nr, iv) for iv in intervals]
    done = [not filt[0], not filt[1]]
    matemap = [0, 1]
    nelt = [0, 0]
    exact = [None, None]

    def policy(m):
        if ctx.rep.done_with_mate(m): done[m] = True
        if ctx.rep.done_with_mate(1 - m): done[1 - m] = True

    try:
        for m in (0, 1):
            if not filt[m] or done[m] or ctx.rep.done_with_mate(m): continue
            st = sts[m]
            acgt_ = acgt(st["read"])
            fwr = search.idx.range(st["read"]) if acgt_ else (0, 0)
            rcr = search.idx.range(st["rc"]) if acgt_ else (0, 0)
            exact[m] = [(True, fwr), (False, rcr)]
            nelt[m] = (fwr[1] - fwr[0]) + (rcr[1] - rcr[0])
        if nelt[0] > 0 and nelt[1] > 0 and nelt[0] > nelt[1]: matemap = [1, 0]
        for m in matemap:
            if nelt[m] == 0: continue
            if ctx.rep.done_with_mate(m): done[m] = True; continue
            ctx.m = m; search.st = sts[m]
            ret = search.extend_ee(exact=exact[m], mm1=[])
            if ret in ("perfect", "hard"): done[m] = True
            elif ret == "policy": policy(m)
            if not done[m] and sts[m]["minsc"] == sts[m]["perfect"]: done[m] = True
        nelt = [0, 0]
        mm1s = [None, None]
        for m in (0, 1):
            st = sts[m]
            if not filt[m] or done[m]: continue
            search.st = st
            mm1s[m] = search.one_mm_hits()
            nelt[m] = sum(h["hi"] - h["lo"] for h in mm1s[m])
        matemap = [0, 1]
        if nelt[0] > 0 and nelt[1] > 0 and nelt[0] > nelt[1]: matemap = [1, 0]
        for m in matemap:
            if nelt[m] == 0 or done[m]: continue
            ctx.m = m; search.st = sts[m]
            ret = search.extend_ee(exact=[], mm1=mm1s[m])
            if ret in ("perfect", "hard"): done[m] = True
            elif ret == "policy": policy(m)
            if not done[m] and sts[m]["minsc"] == sts[m]["perfect"]: done[m] = True
        for roundi in range(p.rounds):
            shs = [None, None]
            for m in matemap:
                if done[m] or ctx.rep.done_with_mate(m): done[m] = True; continue
                if roundi >= nrounds[m]: continue
                if intervals[m] <= roundi: continue
                offset = (intervals[m] * roundi) // nrounds[m]
                if offset > 0 and p.seed_len + offset > sts[m]["L"]: continue
                search.st = sts[m]
                hits = search.seed_hits(offset, intervals[m])
                sts[m]["nseeds_total"] = search.nseeds_total
                if not hits:
                    done[m] = True; break      # R16-WP4 (F1353): bt2_search.cpp `done[mate] = true; break;` -- the break ends the mate loop of the round (was `continue`)
                shs[m] = hits
            uniq = [0.0, 0.0]
            for m in (0, 1):
                if shs[m]:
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
                elif ret == "policy": policy(m)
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
        scmin = p.scmin_raw(sts[0]["L"]) + p.scmin_raw(sts[1]["L"])
        mq = mapq_any(p, best, second, scmin, sts[0]["perfect"] + sts[1]["perfect"])
        return pair_record(a1, a2, mq, "CP", ctx, second)
    if pe.discord and len(ctx.unp[0]) == 1 and len(ctx.unp[1]) == 1:
        a1, a2 = ctx.unp[0][0], ctx.unp[1][0]
        best = a1.score + a2.score
        scmin = p.scmin_raw(sts[0]["L"]) + p.scmin_raw(sts[1]["L"])
        mq = mapq_any(p, best, None, scmin, sts[0]["perfect"] + sts[1]["perfect"])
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
        mq = mapq_any(p, b.score, sec, p.scmin_raw(sts[m]["L"]), sts[m]["perfect"])
        res.append(dict(pos=b.start, end=b.end, reverse=not b.fw,
                        cigar=norm_gaps_left(b.cigar, b.start, sts[m]["read"] if b.fw else sts[m]["rc"], search.ref), score=b.score, second=sec, mapq=mq))
    if res[0] is None and res[1] is None:
        return None
    return dict(kind="UP", mate1=res[0], mate2=res[1])


def mapq_any(p, best, second, scmin, per):
    return mapq_local(best, second, scmin, per) if p.local else mapq2(best, second, 0, scmin)


def pair_record(a1, a2, mq, kind, ctx, second):
    def one(a, m):
        st = ctx.sts[m]
        return dict(pos=a.start, end=a.end, reverse=not a.fw, cigar=norm_gaps_left(a.cigar, a.start, st["read"] if a.fw else st["rc"], ctx.s.ref), score=a.score)
    # AlnRes::getExtendedCoords: soft-trimmed bases count towards the fragment (--soft-clipped-unmapped-tlen is off by default)
    def ext(a):
        toks = re.findall(r"(\d+)([MIDS])", a.cigar)
        lead = int(toks[0][0]) if toks and toks[0][1] == "S" else 0
        trail = int(toks[-1][0]) if toks and toks[-1][1] == "S" and len(toks) > 1 else 0
        return a.start - lead, a.end + trail
    (s1, e1), (s2, e2) = ext(a1), ext(a2)
    up1 = min(s1, s2)
    dn = max(e1, e2)
    frag = dn - up1
    # TLEN sign: AlnRes::setFragmentLength
    if s1 == s2:
        up1_is_me = (a1.fw and a2.fw) or (a1.fw and not a2.fw)
    else:
        up1_is_me = s1 < s2
    t1 = frag if up1_is_me else -frag
    # mate 2 perspective
    if s1 == s2:
        if a2.fw and a1.fw and False: up2 = True
        elif a2.fw and not a1.fw: up2 = True
        else: up2 = False
    else:
        up2 = s2 < s1
    t2 = frag if up2 else -frag
    def xs(m, a):
        best = None
        for u in ctx.unp[m]:
            if u.start == a.start and u.fw == a.fw: continue
            if best is None or u.score > best: best = u.score
        return best
    d1, d2 = one(a1, 0), one(a2, 1)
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


def make_repeat_genome(rng, n):
    """Low-complexity genome: homopolymer / dinucleotide / trinucleotide runs between random stretches (equal-score gap placements, open-vs-extend ties)."""
    g = []
    while len(g) < n:
        g += [rng.choice("ACGT") for _ in range(rng.randrange(8, 40))]
        kind = rng.random()
        if kind < 0.4: unit = rng.choice("ACGT")
        elif kind < 0.75: unit = "".join(rng.choice("ACGT") for _ in range(2))
        else: unit = "".join(rng.choice("ACGT") for _ in range(3))
        g += list(unit * rng.randrange(3, 10))
    return "".join(g[:n])


def gen_ties(out, n_cases, seed=20260707):
    """Reads across repeats with one gap (read gap = deletion / reference gap = insertion), sometimes a mismatch next to it, both strands."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([500, 800, 1200])
        g = make_repeat_genome(rng, gl)
        search = Search(g, P())
        for _ in range(10):
            if len(cases) >= n_cases: break
            L = rng.choice([30, 36, 50, 75])
            st = rng.randrange(0, gl - L - 10)
            s = list(g[st:st + L + 6])
            kind = rng.random()
            pos = rng.randrange(8, L - 8)
            if kind < 0.4: del s[pos]
            elif kind < 0.7: s.insert(pos, rng.choice("ACGT"))
            elif kind < 0.85:
                del s[pos]; del s[pos]                      # 2 nt deletion
            else:
                s.insert(pos, rng.choice("ACGT")); s.insert(pos + 1, rng.choice("ACGT"))
            if rng.random() < 0.35:
                i = rng.randrange(len(s)); s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
            read = "".join(s[:L])
            if rng.random() < 0.5: read = rc(read)
            name = f"tie{gi}_{len(cases)}"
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


if __name__ == "__main__" and sys.argv[1] == "gen_ties":
    cs = gen_ties(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned")


def gen_onemm(out, n_cases, seed=20260708):
    """Reads whose 1-mismatch neighbours are many: the read unit is planted K times with one substitution each (different positions / bases, both strands);
    the position of the winner among equal-score copies depends on the oneMmSearch order through sort1mmEe's tie shuffle. Some reads carry one N."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        L = rng.choice([30, 36, 50, 75])
        unit = [rng.choice("ACGT") for _ in range(L)]
        k = rng.randrange(3, 13)
        g = []
        for c in range(k):
            g += [rng.choice("ACGT") for _ in range(rng.randrange(20, 80))]
            u = list(unit)
            if not (c == 0 and rng.random() < 0.25):                  # sometimes no exact copy at all
                i = rng.randrange(L); u[i] = rng.choice([x for x in "ACGT" if x != u[i]])
            seg = "".join(u)
            g += list(rc(seg) if rng.random() < 0.5 else seg)
        g += [rng.choice("ACGT") for _ in range(40)]
        g = "".join(g)
        search = Search(g, P())
        for _ in range(4):
            if len(cases) >= n_cases: break
            read = "".join(unit)
            if rng.random() < 0.2:
                i = rng.randrange(L); read = read[:i] + "N" + read[i + 1:]
            if rng.random() < 0.4: read = rc(read)
            name = f"mm{gi}_{len(cases)}"
            qual = None
            if rng.random() < 0.25:
                qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read)
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "gen_onemm":
    cs = gen_onemm(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned")


# ====================================================================== --local (R5-WP1, F660-F669)
def junk(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def local_read(rng, g, st, length, rc_, n_mm, n_ins, n_del, lead, trail):
    """A read = junk(lead) + mutated genome segment + junk(trail): the junk is soft-clipped by a local alignment."""
    core = mutate_read(rng, g, st, length, False, n_mm, n_ins, n_del)
    s = junk(rng, lead) + core + junk(rng, trail)
    return rc(s) if rc_ else s


def gen_local(out, n_cases, seed=20261205, lengths=(30, 36, 50, 75, 100), genome_sizes=(600, 900, 1400, 2200), flank=25, tag="loc"):
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice(genome_sizes)
        g = make_genome(rng, gl, rng.choice([0, 2, 5, 8]))
        search = Search(g, P(local=True))
        for _ in range(8):
            if len(cases) >= n_cases: break
            L = rng.choice(lengths)
            st = rng.randrange(0, gl - L - 10)
            kind = rng.random()
            nmm = rng.choice([0, 0, 1, 2, 3, 5]) if kind < 0.75 else 0
            nins = 1 if 0.75 <= kind < 0.85 else 0
            ndel = 1 if 0.85 <= kind < 0.95 else 0
            lead = rng.choice([0, 0, 3, 8, 15, flank]); trail = rng.choice([0, 0, 3, 8, 15, flank])
            read = local_read(rng, g, st, L, rng.random() < 0.5, nmm, nins, ndel, lead, trail)
            if rng.random() < 0.12:
                i = rng.randrange(len(read)); read = read[:i] + "N" + read[i + 1:]
            if kind >= 0.95:
                read = "".join(rng.choice("ACGT") for _ in range(len(read)))
            name = f"{tag}{gi}_{len(cases)}"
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


def gen_local_ties(out, n_cases, seed=20261206):
    """--local reads across repeats with one gap and soft-clipped flanks (equal-score paths, the start-cell rule, domination, ties of the E/F open/extend rule)."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([500, 800, 1200])
        g = make_repeat_genome(rng, gl)
        search = Search(g, P(local=True))
        for _ in range(10):
            if len(cases) >= n_cases: break
            L = rng.choice([36, 50, 75, 100])
            st = rng.randrange(0, gl - L - 10)
            s = list(g[st:st + L + 6])
            kind = rng.random()
            pos = rng.randrange(10, L - 10)
            if kind < 0.35: del s[pos]
            elif kind < 0.65: s.insert(pos, rng.choice("ACGT"))
            elif kind < 0.8:
                del s[pos]; del s[pos]
            elif kind < 0.9:
                s.insert(pos, rng.choice("ACGT")); s.insert(pos + 1, rng.choice("ACGT"))
            if rng.random() < 0.35:
                i = rng.randrange(len(s)); s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
            read = junk(rng, rng.choice([0, 4, 10, 20])) + "".join(s[:L]) + junk(rng, rng.choice([0, 4, 10, 20]))
            if rng.random() < 0.5: read = rc(read)
            name = f"ltie{gi}_{len(cases)}"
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


def gen_local_onemm(out, n_cases, seed=20261207):
    """--local 1-mismatch up-front hits: the read unit is planted K times with one substitution at a random position, often within the first / last 4 bases (a
    mismatch with pos*ma + pen <= 0 is not a legal local end-to-end alignment and must be skipped); some reads carry one N."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        L = rng.choice([30, 36, 50, 75])
        unit = [rng.choice("ACGT") for _ in range(L)]
        k = rng.randrange(3, 13)
        g = []
        for c in range(k):
            g += [rng.choice("ACGT") for _ in range(rng.randrange(20, 80))]
            u = list(unit)
            if not (c == 0 and rng.random() < 0.25):
                i = rng.choice([rng.randrange(L), rng.randrange(0, 5), rng.randrange(L - 5, L)])
                u[i] = rng.choice([x for x in "ACGT" if x != u[i]])
            seg = "".join(u)
            g += list(rc(seg) if rng.random() < 0.5 else seg)
        g += [rng.choice("ACGT") for _ in range(40)]
        g = "".join(g)
        search = Search(g, P(local=True))
        for _ in range(4):
            if len(cases) >= n_cases: break
            read = "".join(unit)
            if rng.random() < 0.2:
                i = rng.randrange(L); read = read[:i] + "N" + read[i + 1:]
            if rng.random() < 0.4: read = rc(read)
            name = f"lmm{gi}_{len(cases)}"
            qual = None
            if rng.random() < 0.25:
                qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read)
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


def gen_local_sat(out, n_cases, seed=20261208):
    """--local reads of 125-170 bases: a perfect 125-base stretch scores 250 and the bias (6) makes 8-bit SSE saturate (score + bias >= 255), so the 16-bit
    kernel and its rnd.init(reseed) are used; shorter alignments of the same read stay 8-bit."""
    return gen_local(out, n_cases, seed, lengths=(125, 130, 140, 150, 170), genome_sizes=(700, 1000, 1500), flank=40, tag="lsat")


if __name__ == "__main__" and sys.argv[1] in ("gen_local", "gen_local_ties", "gen_local_onemm", "gen_local_sat"):
    fn = dict(gen_local=gen_local, gen_local_ties=gen_local_ties, gen_local_onemm=gen_local_onemm, gen_local_sat=gen_local_sat)[sys.argv[1]]
    cs = fn(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    from collections import Counter
    soft = sum(1 for c in cs if c["expected"] and "S" in c["expected"]["cigar"])
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned;", soft, "soft-clipped;",
          Counter(c["expected"]["mapq"] for c in cs if c["expected"]).most_common(4))
    print("local DP statistics:", STATS)


def gen_ungapped(out, n_cases, seed=20261209):
    """SwAligner::ungappedAlign (aligner_sw.cpp) as SwDriver::extendSeeds uses it by default (bt2_search.cpp doUngapped = true): with large gap penalties (--rdg/--rfg
    100,50) the read cannot afford a gap at any minimum score, so every seed hit is tried ungapped on its diagonal; end-to-end (score may never fall below minsc) and local
    (floored stretch, soft trimming, -1 = two distinct stretches -> the DP decides); `ungapped: false` = --no-ungapped."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([600, 900, 1400])
        g = make_genome(rng, gl, rng.choice([0, 3, 6]))
        for _ in range(6):
            if len(cases) >= n_cases: break
            local = rng.random() < 0.5
            big = rng.random() < 0.8
            opts = dict(local=local, ungapped=rng.random() < 0.85)
            if big: opts["rdg"] = [100, 50]; opts["rfg"] = [100, 50]
            p = P(**{**opts, **({"rdg": (100, 50), "rfg": (100, 50)} if big else {})})
            search = Search(g, p)
            kind = rng.random()
            L = 100 if (0.35 <= kind < 0.6 and local) else rng.choice([36, 50, 75, 100])
            st = rng.randrange(0, gl - L - 10)
            seg = list(g[st:st + L])
            if kind < 0.35:
                for _ in range(rng.choice([0, 1, 2, 4])):
                    i = rng.randrange(L); seg[i] = rng.choice([c for c in "ACGT" if c != seg[i]])
            elif kind < 0.6:                                   # a block of substitutions: two distinct local stretches
                k = rng.randrange(11, 14) if (local and L == 100) else rng.randrange(3, 9)
                i = rng.randrange(34, 40) if (local and L == 100) else rng.randrange(L // 4, L - L // 4 - k)
                for j in range(i, i + k): seg[j] = rng.choice([c for c in "ACGT" if c != seg[j]])
            elif kind < 0.75:                                  # an insertion / deletion: only the DP can align it
                i = rng.randrange(10, L - 10)
                if rng.random() < 0.5: del seg[i]
                else: seg.insert(i, rng.choice("ACGT"))
            read = "".join(seg)
            if local:
                read = junk(rng, rng.choice([0, 0, 5, 15])) + read + junk(rng, rng.choice([0, 0, 5, 15]))
            if rng.random() < 0.1:
                i = rng.randrange(len(read)); read = read[:i] + "N" + read[i + 1:]
            if rng.random() < 0.5: read = rc(read)
            name = f"ug{gi}_{len(cases)}"
            qual = None
            if rng.random() < 0.25:
                qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read)
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, opts=opts, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "gen_ungapped":
    cs = gen_ungapped(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned;", sum(1 for c in cs if c["opts"]["local"]), "local;", sum(1 for c in cs if not c["opts"]["ungapped"]), "--no-ungapped")
    print("DP / ungapped statistics:", STATS)


def gen_pairs_ee(out, n_cases, seed=20261210):
    """R5-WP1: extendSeedsPaired end-to-end streaks. The anchor mate has K = 11-20 exact copies spread further apart than -X, so most exact hits find no mate:
    `eeMode && prm.nEeFail >= maxEeStreak` (soft limit, D halved for pairs) and `mateStreaks_[i] >= maxMateStreak` (a range is abandoned after 10 failed mate
    searches) decide which copies are tried; the mate-finding order is the shuffled range order, so the chosen concordant pair depends on both."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        L1 = rng.choice([36, 50]); L2 = rng.choice([36, 50])
        unit1 = [rng.choice("ACGT") for _ in range(L1)]
        ins = rng.randrange(max(L1, L2) + 60, 400)
        mid = "".join(rng.choice("ACGT") for _ in range(ins - L1 - L2))
        unit2 = "".join(rng.choice("ACGT") for _ in range(L2))      # the mate's sequence (forward strand of the fragment end)
        k = rng.randrange(11, 21)
        g = []
        true_at = rng.randrange(k)
        for c in range(k):
            g += [rng.choice("ACGT") for _ in range(rng.randrange(560, 700))]
            u = list(unit1)
            if c != true_at and rng.random() < 0.3:
                i = rng.randrange(L1); u[i] = rng.choice([x for x in "ACGT" if x != u[i]])
            seg = "".join(u)
            if c == true_at:
                seg = "".join(unit1) + mid + unit2
            g += list(seg)
        g += [rng.choice("ACGT") for _ in range(100)]
        g = "".join(g)
        search = Search(g, P())
        pe = PE(PE_FR, 0, 500)
        for _ in range(3):
            if len(cases) >= n_cases: break
            f1 = "".join(unit1)
            f2 = rc(unit2)
            if rng.random() < 0.3: f1, f2 = f2, f1
            name = f"pe{gi}_{len(cases)}"
            res = align_pair(search, f1, f2, name + "/1", name + "/2", None, None, pe)
            cases.append(dict(ref=g, read1=f1, read2=f2, name=name, minins=0, maxins=500, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "genpairs_ee":
    cs = gen_pairs_ee(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 130)
    from collections import Counter
    print(Counter((c["expected"] or {}).get("kind", "none") for c in cs), "streak statistics:", {k: v for k, v in STATS.items() if k.startswith("ee_")})


def gen_pairs_local(out, n_cases, seed=20261211):
    """--local paired-end (R5-WP1): mates with soft-clipped flanks (adapters), mate rescue with the local DP in the -I/-X window, concordance on the aligned extents,
    TLEN over the extended (soft-clipped) coordinates, local pair MAPQ (perfect and minimum scores summed), tightening with the summed perfect score."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([1500, 2500, 4000])
        g = make_genome(rng, gl, rng.choice([0, 3, 6, 10]))
        search = Search(g, P(local=True))
        pe = PE(PE_FR, 0, 500)
        for _ in range(8):
            if len(cases) >= n_cases: break
            L1 = rng.choice([50, 75, 100]); L2 = rng.choice([50, 75, 100])
            ins = rng.randrange(max(L1, L2) + 10, 480) if rng.random() < 0.85 else rng.randrange(520, 900)
            st = rng.randrange(0, gl - ins - 5)
            frag = g[st:st + ins]
            kind = rng.random()
            f1 = mutate_read(rng, frag, 0, L1, False, rng.choice([0, 0, 1, 2, 4]), 1 if 0.8 <= kind < 0.88 else 0, 1 if 0.88 <= kind < 0.95 else 0)
            f2 = mutate_read(rng, frag, ins - L2, L2, True, rng.choice([0, 0, 1, 2, 4]), 0, 0)
            f1 = junk(rng, rng.choice([0, 0, 6, 15])) + f1 + junk(rng, rng.choice([0, 0, 6, 15]))
            f2 = junk(rng, rng.choice([0, 0, 6, 15])) + f2 + junk(rng, rng.choice([0, 0, 6, 15]))
            if rng.random() < 0.15: f1, f2 = f2, f1
            if rng.random() < 0.06:
                f2 = "".join(rng.choice("ACGT") for _ in range(len(f2)))
            name = f"lpair{gi}_{len(cases)}"
            res = align_pair(search, f1, f2, name + "/1", name + "/2", None, None, pe)
            cases.append(dict(ref=g, read1=f1, read2=f2, name=name, minins=0, maxins=500, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "genpairs_local":
    cs = gen_pairs_local(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 130)
    from collections import Counter
    print(Counter((c["expected"] or {}).get("kind", "none") for c in cs), "soft-clipped mates:",
          sum(1 for c in cs if c["expected"] and c["expected"]["kind"] != "UP" and ("S" in c["expected"]["mate1"]["cigar"] or "S" in c["expected"]["mate2"]["cigar"])))


def gen_pairs_filt(out, n_cases, seed=20261301):
    """R8-WP2: one mate fails the N / score / length filter (`filt[mate] == false`): end-to-end mates with N > nCeil (and N == nCeil, which passes), one-base mates;
    --local mates too short for the minimum score (20 + 8 ln L > 2 L for L <= 11). The anchor is searched with the single-read parameters (no 1.2 interval boost,
    no -D / -R halving, RNG seeded by read_a only, so the filtered mate 1 seeds the generator) and reported unpaired (`foundMate = !oppFilt`). Repeat copies of the
    anchor (2-6) make the RNG-ordered extension and the unpaired tie shuffle matter. Cases where both mates pass are kept as a control (~10%)."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        local = (gi % 3 == 2)
        gl = rng.choice([1500, 2500, 4000])
        g = list(make_genome(rng, gl, rng.choice([0, 3, 6, 10])))
        L1 = rng.choice([36, 50, 75, 100]); L2 = rng.choice([36, 50, 75, 100])
        # extra copies of one anchor stretch (repeat) so that several unpaired alignments exist
        anchor_len = max(L1, L2)
        ncopy = rng.choice([0, 0, 2, 3, 5])
        src = rng.randrange(100, gl - 600)
        piece = g[src:src + anchor_len]
        for _ in range(ncopy):
            at = rng.randrange(0, gl - anchor_len)
            g[at:at + anchor_len] = piece
        g = "".join(g)
        search = Search(g, P(local=local))
        pe = PE(PE_FR, 0, 500)
        for _ in range(6):
            if len(cases) >= n_cases: break
            ins = rng.randrange(max(L1, L2) + 10, 480)
            st = src if rng.random() < 0.5 else rng.randrange(0, gl - ins - 5)
            ins = min(ins, gl - st - 1)
            frag = g[st:st + ins]
            f1 = mutate_read(rng, frag, 0, min(L1, len(frag)), False, rng.choice([0, 0, 1, 2]), 0, 0)
            f2 = mutate_read(rng, frag, max(0, len(frag) - L2), min(L2, len(frag)), True, rng.choice([0, 0, 1, 2]), 0, 0)
            which = rng.randrange(2)                       # the mate that gets filtered
            mode = rng.random()
            tgt = f2 if which == 1 else f1
            if local:
                tgt = tgt[:rng.choice([6, 9, 10, 11])]    # score filter: minsc > perfect
            elif mode < 0.55:
                k = int(0.15 * len(tgt)) + rng.randrange(1, 6)       # N > nCeil
                pos = rng.sample(range(len(tgt)), min(k, len(tgt)))
                tgt = "".join("N" if i in pos else c for i, c in enumerate(tgt))
            elif mode < 0.70:
                tgt = tgt[:1]                              # length filter
            elif mode < 0.80:
                k = int(0.15 * len(tgt))                    # N == nCeil: still passes (control)
                pos = rng.sample(range(len(tgt)), k)
                tgt = "".join("N" if i in pos else c for i, c in enumerate(tgt))
            elif mode < 0.90:
                pass                                       # control: both mates pass
            else:
                tgt = "N" * len(tgt)                        # both mates may be filtered if the other one is too
            if which == 1: f2 = tgt
            else: f1 = tgt
            if rng.random() < 0.1:
                other = f1 if which == 1 else f2
                other = other[:1]
                if which == 1: f1 = other
                else: f2 = other
            name = f"fpair{gi}_{len(cases)}"
            res = align_pair(search, f1, f2, name + "/1", name + "/2", None, None, pe)
            cases.append(dict(ref=g, read1=f1, read2=f2, name=name, minins=0, maxins=500, local=local, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] == "genpairs_filt":
    cs = gen_pairs_filt(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    from collections import Counter
    print(Counter((c["expected"] or {}).get("kind", "none") for c in cs), "local:", sum(1 for c in cs if c["local"]))


# ====================================================================== R9-WP2 (F770-F779): the checkpointed backtrace for reads of >= 2000 bases
# bowtie2 v2.5.4: bt2_search.cpp cminlen = 2000, cpow2 = 4, doTri = false (`--tri`); aligner_sw.cpp SwAligner::align / nextAlignment `checkpointed = rdlen >=
# cperMinlen_`; aligner_swsse_ee_u8.cpp / ee_i16 / loc_u8 / loc_i16 alignGatherEE8/EE16/Loc8/Loc16 (fill + the Checkpointer of sse_util.h: qdiag1s/qdiag2s for
# triangles, qrows/qcols for squares) ; aligner_bt.cpp BtBranchTracer::initBt -> squareFill / triangleFill -> trySolutions(lookForOlap = false) -> trySolution.
# The fill is NOT the striped SSE kernel here: the full H/E/F matrices come from numpy anti-diagonals (the recurrences of fill_dp / fill_local, checked against them
# by `ckpt_selftest`) and the checkpoint cells are read from them through the same conversions as the SSE code (8-bit: byte 0 -> MIN_I16, else byte - 0xff;
# 16-bit: raw != MIN_I16 -> raw - 0x7fff in int16 arithmetic; local: byte / raw + 0x8000). The tracer does not draw from the RNG (best(rnd) belongs to the
# fill == false branch, which SwAligner::backtrace never selects); only the per-attempt reseed of nextAlignment consumes the generator.
import numpy as np

MIN16 = -32768


def i16(x):
    x &= 0xFFFF
    return x - 0x10000 if x >= 0x8000 else x


def np_fill(ref, ws, we, read, pen, p):
    """H, E, F (L x W, 0-based) of one framed rectangle by anti-diagonals. End-to-end: NEG = unreachable; local: floor 0."""
    L, W = len(read), we - ws
    local = p.local
    rdo, rde = p.rdg[0] + p.rdg[1], p.rdg[1]
    rfo, rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
    ra = np.frombuffer(read.encode(), dtype=np.uint8)
    fa = np.frombuffer(ref[ws:we].encode(), dtype=np.uint8)
    racgt = np.isin(ra, np.frombuffer(b"ACGT", dtype=np.uint8))
    facgt = np.isin(fa, np.frombuffer(b"ACGT", dtype=np.uint8))
    pn = np.array(pen, dtype=np.int64)
    ma = p.ma if local else 0
    S = np.where(ra[:, None] == fa[None, :], ma, -pn[:, None])
    S = np.where(racgt[:, None] & facgt[None, :], S, -p.np)
    U = NEG
    H = np.full((L, W), U, dtype=np.int64); E = H.copy(); F = H.copy()
    gap_ok = np.array([p.gbar <= i <= L - 1 - p.gbar for i in range(L)])
    for d in range(L + W - 1):
        lo = max(0, d - (W - 1)); hi = min(L - 1, d)
        ii = np.arange(lo, hi + 1); jj = d - ii
        # diagonal
        prev = np.where((ii > 0) & (jj > 0), H[np.maximum(ii - 1, 0), np.maximum(jj - 1, 0)], np.where(ii == 0, 0, (0 if local else U)))
        if local: prev = np.maximum(prev, 0)
        m = np.where(prev <= U // 2, U, prev + S[ii, jj])
        if local: m = np.maximum(m, 0)
        # E from the left
        jl = np.maximum(jj - 1, 0)
        el = np.where(jj > 0, E[ii, jl], U); hl = np.where(jj > 0, H[ii, jl], U)
        e = np.maximum(np.where(el > U // 2, el - rde, U), np.where(hl > U // 2, hl - rdo, U))
        iu = np.maximum(ii - 1, 0)
        fu = np.where(ii > 0, F[iu, jj], U); hu = np.where(ii > 0, H[iu, jj], U)
        f = np.maximum(np.where(fu > U // 2, fu - rfe, U), np.where(hu > U // 2, hu - rfo, U))
        g = gap_ok[ii]
        e = np.where(g, e, U); f = np.where(g, f, U)
        if local:
            e = np.where(g, np.maximum(e, 0), 0); f = np.where(g, np.maximum(f, 0), 0)
        e = np.where(e < U // 2, U, e); f = np.where(f < U // 2, U, f)
        h = np.maximum(m, np.maximum(e, f))
        h = np.where(h < U // 2, U, h)
        H[ii, jj] = h; E[ii, jj] = e; F[ii, jj] = f
    return H, E, F


class Ckpt:
    """Checkpointer + the conversions of the four gather fills; reads cells from the full matrices."""
    def __init__(self, H, E, F, local, is8, p):
        self.L, self.W = H.shape
        self.H, self.E, self.F = H, E, F
        self.local, self.is8 = local, is8
        self.pp = p.cpow2; self.per = 1 << p.cpow2; self.lomask = self.per - 1
        self.niter = None

    def conv(self, s):
        """stored int16 value of a cell score (CpQuad / the vector word after the qlf conversion)."""
        if self.local:
            return i16(int(s))                             # 8-bit byte as is; 16-bit raw + 0x8000
        if s <= NEG // 2: return MIN16
        s = int(s)
        if self.is8: return MIN16 if s <= -255 else s       # byte 0 -> MIN_I16 else byte - 0xff
        return MIN16 if s <= -65535 else i16(s)             # raw == MIN_I16 -> MIN_I16 else int16(raw - 0x7fff)

    def cell(self, which, r, c):
        a = (self.H, self.E, self.F)[which]
        return self.conv(a[r, c])

    def is_checkpointed(self, row, col):
        return ((row + col) & self.lomask) >= self.per - 2

    def score_triangle(self, row, col, hef):
        v = self.cell(hef, row, col)
        return None if v == MIN16 else v                   # MIN_I64

    def score_square(self, row, col, hef):
        if (row & self.lomask) == self.lomask and hef != 1:
            v = self.cell(hef, row, col)
            return None if v == MIN16 else v
        s = (self.H, self.E, self.F)[hef][row, col]       # qcols: E, F, H words, converted without int16 wrap
        if self.local: return int(s)
        if self.is8: return None if s <= -255 else int(s)
        return None if s <= -65535 else int(s)             # asc = sc - 0x7fff, sc = raw int16


class Tracer:
    """BtBranchTracer with fill == true (the only value SwAligner::backtrace passes)."""
    def __init__(self, ck, read, ref, ws, pen, p, nceil, triml, corel, corer):
        self.ck, self.read, self.ref, self.ws, self.p = ck, read, ref, ws, p
        self.rdo, self.rde = p.rdg[0] + p.rdg[1], p.rdg[1]
        self.rfo, self.rfe = p.rfg[0] + p.rfg[1], p.rfg[1]
        self.nceil, self.triml, self.corel, self.corer = nceil, triml, corel, corer
        self.sawcell = set()                                # sawcell_[col] sets: cleared once per rectangle (initRef)
        self.pen = pen
        self.L = len(read)

    # -- helpers
    def qcode(self, r): return _code(self.read[r])
    def rmask(self, c): return _mask(self.ref[self.ws + c])

    def sc_diag(self, r, c):
        rc_, fc = self.read[r], self.ref[self.ws + c]
        if rc_ not in "ACGT" or fc not in "ACGT": return -self.p.np
        return self.p.ma if (self.p.local and rc_ == fc) else (0 if rc_ == fc else -self.pen[r])

    def check(self, r, c):
        if r >= 0 and c >= 0:
            if (r, c) in self.sawcell: return False         # abort
            self.sawcell.add((r, c))
        return True

    def new_branch(self, row, col, e, root):
        """BtBranch::init with extend == false: len_ = 1 for a mismatch edit (the cell itself), else 0."""
        return dict(row=row, col=col, e=e, root=root, len=1 if (e is not None and e[0] == "M") else 0)

    def init_bt(self, row, col, targ):
        """BtBranchTracer::initBt (fill): returns the solution (list of branches, topmost last) or None."""
        self.bs = []
        self.sol = None
        self.cells_path = []                                # (row, col, op) per step, from the start cell upward
        r, c, hef, t = row, col, 0, targ
        done = abort = False
        while not done and not abort:
            if self.p.tri:
                r, c, hef, t, done, abort = self.fill(r, c, hef, t, True)
            else:
                r, c, hef, t, done, abort = self.fill(r, c, hef, t, False)
        return self.sol if not abort else None

    # -- move selection shared by both fills
    @staticmethod
    def select(hefc, mask):
        sel = -1
        if hefc == 0:
            if mask & 1: sel = 0
            elif mask & 8: sel = 3
            elif mask & 16: sel = 4
            elif mask & 2: sel = 1
            elif mask & 4: sel = 2
        elif hefc == 1:
            if mask & 32: sel = 5
            elif mask & 64: sel = 6
        else:
            if mask & 128: sel = 7
            elif mask & 256: sel = 8
        return sel

    def cell_mask(self, rowc, colc, local, sc_h_dg, sc_h_up, sc_f_up, sc_h_lf, sc_e_lf, allow):
        """The mask / best computation shared by squareFill and triangleFill (inputs are the already-adjusted *_c values)."""
        sc_diag = self.sc_diag(rowc, colc)
        sc_h_dg_c = MIN16
        if sc_h_dg > MIN16: sc_h_dg_c = i16(sc_h_dg + sc_diag)
        if local: sc_h_dg_c = max(sc_h_dg_c, 0)
        mask = 0
        sc_best = sc_h_dg_c
        mask = 1                                            # `sc_h_dg_c > MIN_I64` is always true for an int16
        if colc > 0 and sc_h_lf >= sc_best:
            if sc_h_lf > sc_best: mask = 0
            mask |= 2; sc_best = sc_h_lf
        if colc > 0 and sc_e_lf >= sc_best:
            if sc_e_lf > sc_best: mask = 0
            mask |= 4; sc_best = sc_e_lf
        if rowc > 0 and sc_h_up >= sc_best:
            if sc_h_up > sc_best: mask = 0
            mask |= 8; sc_best = sc_h_up
        if rowc > 0 and sc_f_up >= sc_best:
            if sc_f_up > sc_best: mask = 0
            mask |= 16; sc_best = sc_f_up
        sc_e_best = sc_h_lf
        if colc > 0:
            if sc_h_lf >= sc_e_lf:
                if sc_h_lf == sc_e_lf: mask |= 64
                mask |= 32
            else:
                sc_e_best = sc_e_lf; mask |= 64
        if sc_e_best > sc_best:
            sc_best = sc_e_best; mask &= ~31
        sc_f_best = sc_h_up
        if rowc > 0:
            if sc_h_up >= sc_f_up:
                if sc_h_up == sc_f_up: mask |= 256
                mask |= 128
            else:
                sc_f_best = sc_f_up; mask |= 256
        if sc_f_best > sc_best:
            sc_best = sc_f_best; mask &= ~127
        return sc_best, sc_e_best, sc_f_best, mask

    # -- the move + branch bookkeeping shared by both fills; returns the new (rowc, colc, hefc)
    def move(self, sel, rowc, colc, hefc):
        local = self.p.local
        rc = self.rmask(colc); qc = self.qcode(rowc)
        cur = self.bs[-1]
        if sel == 0:
            if (rc & (1 << qc)) == 0:
                empty = cur["len"] == 0 and len(self.bs) == 1
                e = ("M", rc, qc)
                if not empty:
                    self.bs.append(self.new_branch(rowc, colc, e, False))
                else:                                       # init the initial branch in place with the mismatch edit (root stays)
                    self.bs[-1] = self.new_branch(rowc, colc, e, True)
            else:
                cur["len"] += 1
            self.cells_path.append((rowc, colc, "M"))
            return rowc - 1, colc - 1, 0
        if (1 <= sel <= 2) or (5 <= sel <= 6):
            self.bs.append(self.new_branch(rowc, colc - 1, ("D", rc, qc), False))
            self.cells_path.append((rowc, colc, "D"))
            return rowc, colc - 1, (0 if sel in (1, 5) else 1)
        self.bs.append(self.new_branch(rowc - 1, colc, ("I", rc, qc), False))
        self.cells_path.append((rowc, colc, "I"))
        return rowc - 1, colc, (0 if sel in (3, 7) else 2)

    def start_branch(self, rowc, colc):
        if not self.bs:
            self.bs.append(self.new_branch(rowc, colc, None, True))
            self.bs[0]["len"] = 0

    def add_solution(self):
        self.sol = list(self.bs)

    # -- squareFill
    def fill(self, rw, cl, hef, targ, tri):
        if tri: return self.triangle_fill(rw, cl, hef, targ)
        return self.square_fill(rw, cl, hef, targ)

    def square_fill(self, rw, cl, hef, targ):
        ck = self.ck; local = self.p.local
        per, lomask, pp = ck.per, ck.lomask, ck.pp
        L = self.L
        row, col = rw, cl
        xmod, ymod = col & lomask, row & lomask
        xdiv, ydiv = col >> pp, row >> pp
        ncol_sq, nrow_sq = xmod + 1, ymod + 1
        upper, left = ydiv == 0, xdiv == 0
        xedge, yedge = xdiv * per, ydiv * per
        gbar = self.p.gbar
        sq = [[None] * ncol_sq for _ in range(nrow_sq)]
        h_dg_lastrow = MIN16
        for i in range(ymod + 1):
            yi = yedge + i
            fromend = L - yi - 1
            allow = fromend >= gbar and yi >= gbar
            h_lf_last = MIN16; e_lf_last = MIN16
            for j in range(xmod + 1):
                xi = xedge + j
                h_up = f_up = h_lf = e_lf = MIN16
                h_up_c = f_up_c = h_lf_c = e_lf_c = MIN16
                if yi == 0: h_dg = 0
                elif xi == 0: h_dg = 0 if local else MIN16
                elif i == 0 and j == 0: h_dg = ck.cell(0, yedge - 1, xedge - 1)       # qup[-1].sc[0]
                elif j == 0: h_dg = h_dg_lastrow
                else:
                    h_dg = ck.cell(0, yedge - 1, xi - 1) if i == 0 else sq[i - 1][j - 1][0]
                if j == 0 and xi > 0:
                    e_lf = ck.cell(1, yi, xi - 1); h_lf = ck.cell(0, yi, xi - 1)       # qlf words
                    h_dg_lastrow = h_lf
                if allow:
                    if j == 0 and xi > 0:
                        h_lf_c, e_lf_c = h_lf, e_lf
                        if h_lf_c != MIN16: h_lf_c = i16(h_lf_c - self.rdo)
                        if e_lf_c != MIN16: e_lf_c = i16(e_lf_c - self.rde)
                    elif xi > 0:
                        if h_lf_last != MIN16:
                            h_lf = h_lf_last; h_lf_c = i16(h_lf - self.rdo)
                        if e_lf_last != MIN16:
                            e_lf = e_lf_last; e_lf_c = i16(e_lf - self.rde)
                    if yi > 0:
                        up0 = ck.cell(0, yedge - 1, xi) if i == 0 else sq[i - 1][j][0]
                        up2 = ck.cell(2, yedge - 1, xi) if i == 0 else sq[i - 1][j][2]
                        if up0 > MIN16: h_up = up0; h_up_c = i16(h_up - self.rfo)
                        if up2 > MIN16: f_up = up2; f_up_c = i16(f_up - self.rfe)
                    if local:
                        h_up_c = max(h_up_c, 0); f_up_c = max(f_up_c, 0); h_lf_c = max(h_lf_c, 0); e_lf_c = max(e_lf_c, 0)
                best, eb, fb, mask = self.cell_mask(yi, xi, local, h_dg, h_up_c, f_up_c, h_lf_c, e_lf_c, allow)
                sq[i][j] = (best, eb, fb, mask)
                h_lf_last, e_lf_last = best, eb
        # backtrace in the square
        rowc, colc, hefc = row, col, hef
        if not self.bs:
            if not self.check(rowc, colc): return rowc, colc, hefc, 0, False, True
            self.start_branch(rowc, colc)
        while True:
            mask = sq[ymod][xmod][3]
            sel = self.select(hefc, mask)
            xexit = yexit = False
            if sel == 0:
                if xmod == 0: xexit = True
                if ymod == 0: yexit = True
                rowc, colc, hefc = self.move(sel, rowc, colc, hefc); ymod -= 1; xmod -= 1
            elif (1 <= sel <= 2) or (5 <= sel <= 6):
                if xmod == 0: xexit = True
                rowc, colc, hefc = self.move(sel, rowc, colc, hefc); xmod -= 1
            else:
                if ymod == 0: yexit = True
                rowc, colc, hefc = self.move(sel, rowc, colc, hefc); ymod -= 1
            if not self.check(rowc, colc): return rowc, colc, hefc, 0, False, True
            cur_new = sq[ymod][xmod] if (not xexit and not yexit) else None
            if colc < 0 or rowc < 0 or (cur_new is not None and local and cur_new[0] == 0):
                self.add_solution()
                return rowc, colc, hefc, 0, True, False
            if xexit or yexit:
                if rowc < 0 or colc < 0: tn = 0
                else:
                    tn = ck.score_square(rowc, colc, hefc)
                done = False
                if local and tn == 0:
                    done = True; self.add_solution()
                return rowc, colc, hefc, tn, done, False

    # -- triangleFill
    def triangle_fill(self, rw, cl, hef, targ):
        ck = self.ck; local = self.p.local
        per, lomask, pp = ck.per, ck.lomask, ck.pp
        L, W = self.L, ck.W
        row, col = rw, cl
        rowmax = L - 1; colmax = W - 1
        mod = (row + col) & lomask
        depth = mod + 1
        breadth = depth
        upperleft = ((row + col) >> pp) == 0
        row_lo = row - mod
        gbar = self.p.gbar
        # tri[i] is a list of cells of diagonal i (upper right to lower left); prev1 / prev2 give the checkpoint diagonals
        tri = []
        # checkpoint diagonals of the previous double-diagonal: prev2 = diag (off*per + per - 2), prev1 = diag (off*per + per - 1); index j -> row row_lo - 1 + j
        def qd(which, rowi, hef_i):
            # qdiag1s (which 0) = cells with (r + c) & lomask == per - 2, qdiag2s (which 1) = per - 1, of the double diagonal `off`
            off = ((row + col) >> pp) - 1
            d = off * per + per - 2 + which
            cc = d - rowi
            if rowi < 0 or rowi >= L or cc < 0 or cc >= W: return MIN16
            return ck.cell(hef_i, rowi, cc)
        prev2 = lambda j, k: qd(0, row_lo - 1 + j, k)
        prev1 = lambda j, k: qd(1, row_lo - 1 + j, k)
        p1 = None; p2 = None                               # computed rows of earlier triangle diagonals once i > 0
        for i in range(depth):
            doff = mod - i
            rowc0 = row - doff
            colc = col
            cur = [None] * breadth
            for j in range(breadth):
                rowc = rowc0 + j; cc = colc - j
                if 0 <= rowc <= rowmax and 0 <= cc <= colmax:
                    fromend = L - rowc - 1
                    allow = fromend >= gbar and rowc >= gbar
                    h_up = f_up = h_lf = e_lf = MIN16
                    if allow:
                        if rowc > 0:
                            a0 = (prev1(j, 0), prev1(j, 2)) if i == 0 else (p1[j][0], p1[j][2])
                            if upperleft and i == 0: a0 = (MIN16, MIN16)
                            if a0[0] > MIN16:
                                h_up = i16(a0[0] - self.rfo)
                                if local: h_up = max(h_up, 0)
                            if a0[1] > MIN16:
                                f_up = i16(a0[1] - self.rfe)
                                if local: f_up = max(f_up, 0)
                        if cc > 0:
                            b = (prev1(j + 1, 0), prev1(j + 1, 1)) if i == 0 else (p1[j + 1][0], p1[j + 1][1])
                            if upperleft and i == 0: b = (MIN16, MIN16)
                            if b[0] > MIN16:
                                h_lf = i16(b[0] - self.rdo)
                                if local: h_lf = max(h_lf, 0)
                            if b[1] > MIN16:
                                e_lf = i16(b[1] - self.rde)
                                if local: e_lf = max(e_lf, 0)
                    if rowc > 0 and cc > 0:
                        if i == 0: h_dg = MIN16 if upperleft else prev2(j, 0)
                        elif i == 1: h_dg = MIN16 if upperleft else prev1(j + 1, 0)
                        else: h_dg = p2[j + 1][0]
                    else:
                        h_dg = 0
                    if cc == 0 and rowc > 0 and not local: h_dg = MIN16
                    best, eb, fb, mask = self.cell_mask(rowc, cc, local, h_dg, h_up, f_up, h_lf, e_lf, allow)
                    cur[j] = (best, eb, fb, mask)
            tri.append(cur)
            if i < depth - 1:
                breadth -= 1
                p2 = p1; p1 = cur
        return self.tri_walk(tri, row, col, hef, mod, row_lo, local)

    def tri_walk(self, tri, row, col, hef, mod, row_lo, local):
        ck = self.ck
        pp = ck.pp
        rowc, colc, hefc = row, col, hef
        if not self.bs:
            if not self.check(rowc, colc): return rowc, colc, hefc, 0, False, True
            self.start_branch(rowc, colc)
        idx_orig = (row + col) >> pp
        while True:
            m = (rowc + colc) & ck.lomask
            row_off = rowc - row_lo - m
            cell = tri[m][row_off]
            mask = cell[3]
            sel = self.select(hefc, mask)
            rowc, colc, hefc = self.move(sel, rowc, colc, hefc)
            if not self.check(rowc, colc): return rowc, colc, hefc, 0, False, True
            mod_new = (rowc + colc) & ck.lomask
            idx = (rowc + colc) >> pp
            row_off_new = rowc - row_lo - mod_new
            cur_new = tri[mod_new][row_off_new] if (colc >= 0 and rowc >= 0 and idx == idx_orig) else None
            hit_new_tri = idx < idx_orig and colc >= 0 and rowc >= 0
            if colc < 0 or rowc < 0 or (cur_new is not None and local and cur_new[0] == 0):
                self.add_solution()
                return rowc, colc, hefc, 0, True, False
            if hit_new_tri:
                tn = 0 if (rowc < 0 or colc < 0) else ck.score_triangle(rowc, colc, hefc)
                done = False
                if local and tn == 0:
                    done = True; self.add_solution()
                return rowc, colc, hefc, tn, done, False


def try_solution(tr, sol, row0, col0, targ, ws):
    """BtBranchTracer::trySolution with lookForOlap == false: N ceiling over mismatch edits, core diagonal over every branch cell; returns a result dict or None."""
    ns = 0
    for b in sol:
        e = b["e"]
        if e is not None and e[0] == "M":
            if e[2] == 4 or e[1] == 16: ns += 1             # qchr == 'N' (read code 4) or chr == 'N' (reference mask 16)
    if ns > tr.nceil: return None
    core = False
    for b in sol:
        dg = b["col"] - b["row"] + tr.triml
        if dg >= 0 and tr.corel <= dg <= tr.corer: core = True
    if not core: return None
    br = sol[-1]
    off = br["col"] + 1 - br["len"]
    trim_beg = br["row"] + 1 - br["len"]
    return off, trim_beg


def ckpt_alignments(ref, ws, we, read, pen, p, minsc, rnd, n_ceil, cap, triml, corel, corer, minsc_now=None):
    """SwAligner::align (checkpointed) + nextAlignment as a lazy sequence; see the section header."""
    L, W = len(read), we - ws
    local = p.local
    H, E, F = np_fill(ref, ws, we, read, pen, p)
    ma = p.ma
    cands = []
    if not local:
        is8 = minsc >= -254
        STATS["dp"] += 1
        for c in range(W):
            s = int(H[L - 1, c])
            if s > NEG // 2 and s >= minsc and (is8 or s >= -65534): cands.append((s, L - 1, c))
        sse8 = is8
    else:
        bias = local_bias(p, read, pen)
        colmax = [int(H[:, c].max()) for c in range(W)]
        sat = False
        for c in range(W):                                   # alignGatherLoc8: saturation first, then the bail test
            if colmax[c] + bias >= 255: sat = True; break
            if colmax[c] < minsc and colmax[c] + (W - c - 1) * ma < minsc: break
        sse8 = not sat
        if sat: STATS["sat16"] += 1
        nproc, bailed = W, False
        for c in range(W):
            sc16 = colmax[c] if (sse8 or colmax[c] > 0) else NEG        # 16-bit: a column maximum of 0 is raw MIN_I16 -> score MIN_I64
            if sc16 < minsc and max(sc16, 0) + (W - c - 1) * ma < minsc:
                nproc = c + 1; bailed = True; break
        gathered = range(nproc - 1) if bailed else range(nproc)
        nb = {}
        for c in gathered:
            sc16 = colmax[c] if (sse8 or colmax[c] > 0) else NEG
            if sc16 < minsc: continue
            for r in range(L):
                s = int(H[r, c])
                if s < minsc: continue
                rc_, fc = read[r], ref[ws + c]
                if rc_ not in "ACGT" or fc not in "ACGT" or rc_ != fc: continue      # profile > bias - 1 / > 0: a match only
                d = (L - 1 - r) + c
                lst = nb.setdefault(d, [])
                # NBest<DpBtCandidate>::add, N = 2: o > elts[i] means o sorts later (a LOWER score), so the two lowest candidates of a diagonal are kept
                o = (s, r, c)
                ncur = len(lst)
                for i in range(2):
                    if i > ncur: break
                    if i >= ncur or _cand_gt(o, lst[i]):
                        lst.insert(i, o)
                        if len(lst) > 2: lst.pop()
                        break
        for d in sorted(nb): cands.extend(nb[d])
        vmax = max(colmax[:nproc]) if nproc else 0
        STATS["dp"] += 1
        if vmax == 0 or vmax < minsc: return
    cands.sort(key=lambda t: (-t[0], -t[1], -t[2]))
    ck = Ckpt(H, E, F, local, sse8, p)
    tr = Tracer(ck, read, ref, ws, pen, p, n_ceil, triml, corel, corer)
    SQ = max(1, L >> 4)
    done_list = []
    n = 0
    for sc, row0, col0 in cands:
        if sc < (minsc_now() if minsc_now else minsc): continue
        if local and any(abs(col0 - c2) <= SQ and abs(row0 - r2) <= SQ for (r2, c2) in done_list):
            STATS["dominated"] += 1; continue
        reseed = (rnd.u32() + 1) & M32
        sol = tr.init_bt(row0, col0, sc)
        res = None
        if sol is not None:
            r2 = try_solution(tr, sol, row0, col0, sc, ws)
            if r2 is not None:
                off, trim_beg = r2
                res = _ckpt_result(tr, read, ref, ws, sc, row0, col0, off, trim_beg, local, L)
        rnd.init((reseed + 1) & M32 if sse8 else reseed)
        if local: done_list.append((row0, col0))
        if res is None: continue
        n += 1
        yield res
        if n > cap: return


def _cand_gt(o, e):
    """DpBtCandidate::operator> (o, e): true iff o sorts later (a lower score, then lower row, then lower column)."""
    if o[0] < e[0]: return True
    if o[0] > e[0]: return False
    if o[1] < e[1]: return True
    if o[1] > e[1]: return False
    if o[2] < e[2]: return True
    return False


def _ckpt_result(tr, read, ref, ws, sc, row0, col0, off, trim_beg, local, L):
    steps = tr.cells_path                                   # start cell first
    ops = [o for (_, _, o) in steps]
    cells = [(r, ws + c) for (r, c, o) in steps if o == "M"]
    ops.reverse(); cells.reverse()
    cig = []
    for o in ops:
        if cig and cig[-1][0] == o: cig[-1][1] += 1
        else: cig.append([o, 1])
    text = "".join(f"{k}{o}" for o, k in cig)
    if local:
        if trim_beg > 0: text = f"{trim_beg}S" + text
        if row0 < L - 1: text += f"{L - 1 - row0}S"
    ncols = sum(1 for (r, c) in cells if read[r] not in "ACGT" or ref[c] not in "ACGT")
    return dict(score=sc, start=ws + off, end=ws + col0 + 1, cigar=text, cells=cells, ncols=ncols)


def gen_ckpt(out, n_cases, seed=20261401, local=False, tri=False, tag="ck"):
    """R9-WP2: reads of 2000+ bases (cminlen = 2000: the checkpointed backtrace, cpow2 = 4) end-to-end or --local; mismatches, indels, repeats, Ns, soft-clipped junk flanks."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([3200, 4200, 5200])
        g = make_genome(rng, gl, rng.choice([0, 2, 4]))
        pp = P(local=local); pp.tri = tri
        search = Search(g, pp)
        for _ in range(4):
            if len(cases) >= n_cases: break
            L = rng.choice([2000, 2001, 2016, 2047, 2100])
            st = rng.randrange(0, gl - L - 150)
            kind = rng.random()
            nmm = rng.choice([2, 5, 9, 14, 22, 35]) if kind < 0.8 else 0
            nins = rng.choice([0, 1, 1, 2, 4]) if kind < 0.9 else 0
            ndel = rng.choice([0, 1, 1, 2, 4]) if kind < 0.9 else 0
            if local:
                lead = rng.choice([0, 0, 5, 20, 60]); trail = rng.choice([0, 0, 5, 20, 60])
                read = local_read(rng, g, st, L, rng.random() < 0.5, nmm, nins, ndel, lead, trail)
            else:
                read = mutate_read(rng, g, st, L, rng.random() < 0.5, nmm, nins, ndel)
            if rng.random() < 0.15:
                for _ in range(rng.choice([1, 2, 5])):
                    i = rng.randrange(len(read)); read = read[:i] + "N" + read[i + 1:]
            if kind >= 0.95:
                read = "".join(rng.choice("ACGT") for _ in range(len(read)))
            name = f"{tag}{gi}_{len(cases)}"
            qual = None
            if rng.random() < 0.3:
                qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in read)
            res = search.align(read, name, qual)
            cases.append(dict(ref=g, read=read, name=name, qual=qual, local=local, tri=tri, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] in ("gen_ckpt", "gen_ckpt_local", "gen_ckpt_tri", "gen_ckpt_tri_local"):
    # the frozen files are the outputs with these default seeds and sizes 130 / 130 / 36 / 30 (R16-WP4 / A23-12: every frozen corpus is regenerable from its command)
    _cmd = sys.argv[1]
    _seed = dict(gen_ckpt=20261401, gen_ckpt_local=20261402, gen_ckpt_tri=20261403, gen_ckpt_tri_local=20261406)[_cmd]
    _n = dict(gen_ckpt=130, gen_ckpt_local=130, gen_ckpt_tri=36, gen_ckpt_tri_local=30)[_cmd]
    cs = gen_ckpt(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else _n, seed=int(sys.argv[4]) if len(sys.argv) > 4 else _seed,
                  local=_cmd in ("gen_ckpt_local", "gen_ckpt_tri_local"), tri=_cmd in ("gen_ckpt_tri", "gen_ckpt_tri_local"),
                  tag={"gen_ckpt": "ck", "gen_ckpt_local": "ckl", "gen_ckpt_tri": "ckt", "gen_ckpt_tri_local": "cktl"}[_cmd])
    print(len(cs), "cases;", sum(1 for c in cs if c["expected"]), "aligned; stats", STATS)


def gen_pairs_ckpt(out, n_cases, seed=20261404, local=False, tag="ckp"):
    """R9-WP2: pairs whose mates are 2000+ bases (both the anchor extension and the mate-window DP run the checkpointed backtrace); -I 0 -X 4500, FR."""
    rng = random.Random(seed)
    cases = []
    gi = 0
    while len(cases) < n_cases:
        gl = rng.choice([5200, 6200])
        g = make_genome(rng, gl, rng.choice([0, 2]))
        search = Search(g, P(local=local))
        pe = PE(PE_FR, 0, 4500)
        for _ in range(3):
            if len(cases) >= n_cases: break
            L1 = rng.choice([2000, 2010, 2048]); L2 = rng.choice([2000, 2005, 2064])
            ins = rng.randrange(max(L1, L2) + 150, 3600)
            st = rng.randrange(0, gl - ins - 5)
            frag = g[st:st + ins]
            f1 = mutate_read(rng, frag, 0, L1, False, rng.choice([2, 5, 12, 25]), rng.choice([0, 1, 2]), rng.choice([0, 1, 2]))
            f2 = mutate_read(rng, frag, ins - L2, L2, True, rng.choice([2, 5, 12, 25]), rng.choice([0, 1, 2]), rng.choice([0, 1, 2]))
            if rng.random() < 0.15:
                i = rng.randrange(len(f1)); f1 = f1[:i] + "N" + f1[i + 1:]
            name = f"{tag}{gi}_{len(cases)}"
            res = align_pair(search, f1, f2, name + "/1", name + "/2", None, None, pe)
            cases.append(dict(ref=g, read1=f1, read2=f2, name=name, minins=0, maxins=4500, local=local, expected=res))
        gi += 1
    with open(out, "w") as f:
        for c in cases:
            f.write(json.dumps(c) + "\n")
    return cases


if __name__ == "__main__" and sys.argv[1] in ("genpairs_ckpt", "genpairs_ckpt_local"):
    cs = gen_pairs_ckpt(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 36,
                        seed=int(sys.argv[4]) if len(sys.argv) > 4 else (20261405 if sys.argv[1] == "genpairs_ckpt_local" else 20261404),
                        local=sys.argv[1] == "genpairs_ckpt_local", tag="ckpl" if sys.argv[1] == "genpairs_ckpt_local" else "ckp")
    from collections import Counter
    print(Counter((c["expected"] or {}).get("kind", "none") for c in cs), "stats", STATS)


def ckpt_selftest():
    """np_fill equals fill_dp / fill_local on random rectangles; with cminlen lowered to 30 the checkpointed end-to-end path (square and triangle, cpow2 2..4) returns the
    same alignment as the full-matrix path on random 60-100 base reads (the tracer reproduces the single-path backtrace where the tie rules agree)."""
    rng = random.Random(5)
    for local in (False, True):
        p = P(local=local)
        for _ in range(8):
            g = make_genome(rng, 300, 2)
            read = mutate_read(rng, g, 50, rng.choice([20, 40, 60]), False, 3, 1, 1)
            ws, we = 40, 40 + len(read) + 30
            pen = [p.pen(40)] * len(read)
            H, E, F = np_fill(g, ws, we, read, pen, p)
            if local:
                h2, e2, f2 = fill_local(g, ws, we, read, pen, p)
                ok = all(H[i, j] == h2[i][j] and E[i, j] == e2[i][j] and F[i, j] == f2[i][j] for i in range(len(read)) for j in range(we - ws))
            else:
                d = fill_dp(g, ws, we, read, pen, p); st = d["stride"]
                ok = all(H[i, j] == d["H"][(i + 1) * st + j + 1] and E[i, j] == d["E"][(i + 1) * st + j + 1] and F[i, j] == d["F"][(i + 1) * st + j + 1]
                         for i in range(len(read)) for j in range(we - ws))
            assert ok, "np_fill differs from the established fill"
    same = 0
    for tri in (False, True):
        for t in range(30):
            g = make_genome(rng, 900, 2)
            L = rng.choice([60, 80, 100])
            read = mutate_read(rng, g, rng.randrange(0, 800 - L), L, rng.random() < .5, rng.choice([2, 3, 4, 6]), rng.choice([0, 1]), rng.choice([0, 1]))
            a = Search(g, P()).align(read, "r%d" % t)
            q = P(); q.cminlen = 30; q.cpow2 = rng.choice([2, 3, 4]); q.tri = tri
            b = Search(g, q).align(read, "r%d" % t)
            same += json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str)
    print("np_fill == fill_dp / fill_local: ok; checkpointed == full-matrix on", same, "/ 60 end-to-end reads")


if __name__ == "__main__" and sys.argv[1] == "ckpt_selftest":
    ckpt_selftest()
