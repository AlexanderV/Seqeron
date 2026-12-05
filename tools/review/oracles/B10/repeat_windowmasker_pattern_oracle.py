"""R1-WP11 (A12-3): WindowMasker discontiguous units.

Literal transcription of the NCBI C++ Toolkit (src/algo/winmask, master) code that handles a unit pattern:
  * seq_masker_window_pattern.cpp  CSeqMaskerWindowPattern::{ctor, MakeUnit, FillWindow}
        bit i of `pattern` SET  => position ustart+i is skipped; the remaining positions are concatenated
        (first kept position most significant, 2 bits per base, `unit_mask` = 2*(unit_size - BitCount(pattern)) bits);
        a unit with a non-ACGT base at a KEPT position is invalid (the whole window restarts at wstart+window_step).
  * seq_masker_window_pattern_ambig.cpp  CSeqMaskerWindowPatternAmbig::FillWindow (merge pass; invalid unit -> ambig unit)
  * seq_masker.cpp  CSeqMasker::DoMask: `nbits = BitCount(pattern); unit_size = ustat->UnitSize() + nbits`
        (UnitSize() = number of kept positions, `unit_size` = span used by the window, the merge pass and mitem).
  * first pass / merge pass / score exactly as repeat_windowmasker_oracle.py and repeat_windowmasker_merge_oracle.py.
NCBI's own count generator (win_mask_gen_counts.cpp) has no pattern option and win_mask_config.cpp hard-codes
discontig = false / pattern = 0, so the count table of a discontiguous unit is not produced by the toolkit. The
counting rule used here (declared extension): count(u) = number of windows of the forward sequence plus number of
windows of the reverse-complement sequence whose pattern unit is u (i.e. strand-pooled, no canonicalisation: for
a contiguous pattern this is exactly the canonical F(u)+F(rc u) of the toolkit - checked by `selfcheck`).
Thresholds: every distinct observed unit is one entry of the count distribution (weight 1; contiguous case: the
ecode weights 1/2 of win_mask_gen_counts.cpp - checked by `selfcheck`).
Usage: python3 -I repeat_windowmasker_pattern_oracle.py gen SEED N cases.json expected.json
       python3 -I repeat_windowmasker_pattern_oracle.py selfcheck SEED N
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import repeat_windowmasker_oracle as base
import repeat_windowmasker_merge_oracle as mg
import repeat_windowmasker_pct_oracle as pct

U32 = 0xFFFFFFFF
L = base.L
COMP = str.maketrans('ACGT', 'TGCA')


def ncbi_pattern(s):
    """'1101' (1 = used position, 0 = skipped) -> NCBI bit pattern (bit i set = position i skipped)."""
    p = 0
    for i, ch in enumerate(s):
        if ch == '0':
            p |= 1 << i
    return p


def bitcount(p):
    return bin(p).count('1')


def make_unit(data, ustart, unit_size, pattern, unit_mask):
    """CSeqMaskerWindowPattern::MakeUnit -> (valid, unit)."""
    result = 0
    for i in range(unit_size):
        if (1 << i) & ~pattern:
            ch = data[ustart + i]
            if ch not in L:
                return False, 0
            result = ((result << 2) & unit_mask) + L[ch] - 1
    return True, result


class PatternWindow:
    """CSeqMaskerWindowPattern with window_step = unit_step = 1 (DoMask first pass)."""
    def __init__(s, data, unit_size, W, pattern):
        s.data, s.unit_size, s.W, s.pattern = data, unit_size, W, pattern
        cusz = unit_size - bitcount(pattern)
        s.unit_mask = ((1 << (2 * cusz)) - 1) if cusz < 16 else U32
        s.nu = W - unit_size + 1
        s.units = [0] * s.nu
        s.winend = len(data)
        s.fill(0)

    def fill(s, winstart):
        data = s.data
        it = 0
        s.end = winstart + s.unit_size - 1
        wstart = winstart
        while it < s.nu and s.end < len(data) and s.end < s.winend:
            ok, u = make_unit(data, winstart, s.unit_size, s.pattern, s.unit_mask)
            if ok:
                s.units[it] = u
                it += 1; s.end += 1; winstart += 1
            else:
                it = 0
                wstart += 1
                winstart = wstart
                s.end = winstart + s.unit_size - 1
        s.end -= 1
        s.end += (s.W - s.unit_size) % 1
        s.start = s.end - s.W + 1
        s.state = (it == s.nu)

    def advance(s):
        s.fill(s.start + 1)


def pooled_counts(seqs, unit_size, pattern, both):
    """strand-pooled unit counts (see module docstring)."""
    cusz = unit_size - bitcount(pattern)
    um = ((1 << (2 * cusz)) - 1) if cusz < 16 else U32
    counts = {}
    for s in seqs:
        s = s.upper()
        strands = [s] + ([s[::-1].translate(COMP)] if both else [])
        for d in strands:
            for j in range(len(d) - unit_size + 1):
                ok, u = make_unit(d, j, unit_size, pattern, um)
                if ok:
                    counts[u] = counts.get(u, 0) + 1
    return counts


def thresholds(counts, th):
    """win_mask_gen_counts.cpp percentile rule; every distinct observed unit = one entry."""
    total = 0
    sc = [0] * 500
    for c in counts.values():
        total += 1
        sc[min(c, 500) - 1] += 1
    if total == 0:
        return None
    for i in range(1, 500):
        sc[i] += sc[i - 1]
    index = [0, 0, 0, 0]
    previous = 0.0
    for i in range(1, 501):
        current = 100.0 * (float(sc[i - 1]) / float(total))
        for j in range(4):
            if previous < th[j] and current >= th[j]:
                index[j] = i
        previous = current
    return index


def unit_scores(data, unit_size, pattern, at, ambig_score):
    cusz = unit_size - bitcount(pattern)
    um = ((1 << (2 * cusz)) - 1) if cusz < 16 else U32
    out = []
    for j in range(len(data) - unit_size + 1):
        ok, u = make_unit(data, j, unit_size, pattern, um)
        out.append(at(u) if ok else ambig_score)
    return out


class NonTerminating(Exception):
    """The toolkit's `while( window->End() < end )` loop never ends (documented in the C# as InvalidOperationException)."""


def mitem_pattern(start, end, unit_size, W, step, U, n):
    """CSeqMaskerWindowPatternAmbig(start, unit_step = step) + CSeqMaskerScoreMeanGlob (Uint4 arithmetic of start/end)."""
    nu = (W - unit_size) // step + 1
    units = [0] * nu
    st = {}

    def fill(winstart):
        it = 0
        end = (winstart + unit_size - 1) & U32
        while it < nu and end < n:
            units[it] = U[winstart]
            it += 1; end = (end + step) & U32; winstart += step
        end = (end - step) & U32
        end = (end + (W - unit_size) % step) & U32
        st['end'] = end
        st['start'] = (end - W + 1) & U32

    fill(start)
    avg = 0.0
    for i in range(nu):
        avg += units[i]
    avg /= nu
    num = nu
    guard = 0
    while st['end'] < end:
        fill((st['start'] + step) & U32)
        num += 1
        avg += (units[nu - 1] - avg) / num
        guard += 1
        if guard >= 10 ** 5:
            raise NonTerminating()
    return mg.Node(start, end, float(int(avg) & U32))


def run(c):
    try:
        return run_(c)
    except NonTerminating:
        return {'regions': [], 'error': 'nonterminating'}


def run_(c):
    seqs, W, both = c['seqs'], c['w'], c['both']
    pat = c['pattern']
    pattern = ncbi_pattern(pat)
    unit_size = len(pat)                       # span = UnitSize() + BitCount(pattern)
    counts = pooled_counts(seqs, unit_size, pattern, both)
    use_pct = c.get('pcts') is not None
    tlow, thigh = c.get('tlow'), c.get('thigh')
    cutoff, textend = c['t'], c['e']
    if use_pct:
        idx = thresholds(counts, c['pcts'])
        if idx is None:
            return {'index': None, 'regions': []}
        tl, te, tt, th = idx
        cutoff, textend = tt, te
        if c.get('clamp'):
            tlow, thigh = tl, th
    use_min = c.get('use_min') if c.get('use_min') is not None else ((tlow + 1) // 2 if tlow else 0)
    use_max = c.get('use_max') if c.get('use_max') is not None else (thigh or 0)

    def at_count(res):
        if tlow is not None and (res == 0 or res < tlow):
            return use_min
        if thigh is not None and res > thigh:
            return use_max
        return res

    def at(u):
        return at_count(counts.get(u, 0))

    ambig_score = at_count(min(counts.values())) if counts else 0
    out = []
    for idx_, s in enumerate(seqs):
        data = s.upper()
        if len(data) < W:
            continue
        w = PatternWindow(data, unit_size, W, pattern)
        mask = []
        start = end = cend = 0
        while w.state:
            sc = sum(at(u) for u in w.units) // len(w.units)
            ws, we = w.start, w.end
            if sc < textend:
                if end > start and ws > cend:
                    mask.append((start, end)); start = end = cend = 0
            elif sc < cutoff:
                if end > start:
                    if ws > cend + 1:
                        mask.append((start, end)); start = end = cend = 0
                    else:
                        cend = we
            else:
                if end > start:
                    if ws > cend + 1:
                        mask.append((start, end)); start = ws
                else:
                    start = ws
                cend = end = we
            w.advance()
        if end > start:
            mask.append((start, end))
        U = unit_scores(data, unit_size, pattern, at, ambig_score)
        if c.get('merge'):
            mask = merge_pass(mask, unit_size, W, U, c['mcut'], c['abs'], c['mean'], c['mstep'], len(data))
        cusz = unit_size - bitcount(pattern)
        for a, b in mask:
            best = 0
            for j in range(a, b - unit_size + 2):
                ok, u = make_unit(data, j, unit_size, pattern, ((1 << (2 * cusz)) - 1) if cusz < 16 else U32)
                if ok:
                    best = max(best, at(u))
            out.append([f's{idx_}', a, b, best])
    r = {'regions': out}
    if use_pct:
        r['index'] = idx
    return r


def merge_pass(mask, k, W, U, cutoff_score, abs_dist, mean_dist, step, n_data):
    """mg.merge_pass with the pattern-window mitem (everything else is the unit-size-generic C++ code)."""
    orig = mg.mitem
    mg.mitem = lambda start, end, kk, WW, st, UU, n: mitem_pattern(start, end, kk, WW, st, UU, n)
    try:
        return mg.merge_pass(mask, k, W, U, cutoff_score, abs_dist, mean_dist, step, n_data)
    finally:
        mg.mitem = orig


def rand_pattern(rng):
    span = rng.randint(2, 12)
    while True:
        p = ''.join(rng.choice('1101') for _ in range(span))
        if '1' in p and '0' in p:      # an all-ones mask is the contiguous unit (handled by the contiguous oracles)
            return p


def gen(rng):
    pat = rand_pattern(rng)
    span = len(pat)
    W = rng.randint(span, span + rng.choice([2, 6, 12, 25]))
    t = rng.randint(2, 8); e = rng.randint(1, t)
    motif = ''.join(rng.choice('ACGT') for _ in range(rng.randint(span, span + 8)))
    seqs = []
    for _ in range(rng.randint(1, 3)):
        parts = []
        for _ in range(rng.randint(2, 6)):
            parts.append(''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 70))))
            m = motif if rng.random() < .6 else motif[::-1].translate(COMP)
            # approximate copies: substitutions land mostly on skipped positions
            copy = list(m * rng.randint(2, 8))
            for _ in range(rng.randint(0, 3)):
                q = rng.randrange(len(copy)); copy[q] = rng.choice('ACGT')
            parts.append(''.join(copy))
        s = ''.join(parts)
        if rng.random() < .5:
            for _ in range(rng.randint(1, 5)):
                q = rng.randint(0, len(s) - 1); s = s[:q] + rng.choice('NNRYn') + s[q + 1:]
        if rng.random() < .2:
            s = s.lower()
        seqs.append(s)
    c = dict(seqs=seqs, pattern=pat, w=W, t=t, e=e, both=rng.random() < .7, merge=rng.random() < .5,
             mcut=rng.choice([1, 2, 5, 10, 50]), abs=rng.choice([0, 1, 4, 8, 20]),
             mean=rng.choice([0, 10, 50, 120]), mstep=rng.choice([1, 1, 1, 2, 3]))
    if rng.random() < .5:
        c['pcts'] = sorted(rng.choice([1, 10, 25, 50, 75, 90, 95, 99, 99.5, 99.8, 100]) for _ in range(4))
        c['clamp'] = rng.random() < .7
        c['use_min'] = rng.choice([None, None, 1, 2]); c['use_max'] = rng.choice([None, None, 3, 10])
    elif rng.random() < .4:
        c['tlow'] = rng.choice([2, 3]); c['thigh'] = rng.choice([6, 12])
        c['use_min'] = rng.choice([None, 1]); c['use_max'] = rng.choice([None, 7])
    return c


def selfcheck(seed, n):
    """All-ones pattern == the contiguous toolkit oracles (counts, thresholds, regions)."""
    rng = random.Random(seed)
    for _ in range(n):
        c = base.gen(rng)
        k = c['k']
        pat = '1' * k
        cc = dict(seqs=c['seqs'], pattern=pat, w=c['w'], t=c['t'], e=c['e'], both=True, merge=False)
        mine = run(cc)['regions']
        ref = [[f's{i}', a, b, cp] for i, s in enumerate(c['seqs'])
               for a, b, cp in base.mask(c['seqs'], s, k, c['t'], c['w'], c['e'], True)]
        assert mine == ref, (c, mine, ref)
        pc = pooled_counts(c['seqs'], k, 0, True)
        got = thresholds(pc, pct.NCBI_TH)
        ref_t = pct.thresholds(c['seqs'], k)
        assert got == ref_t, (c, got, ref_t)
    print('selfcheck: all-ones pattern identical to the contiguous oracles in', n, 'cases')


if __name__ == '__main__':
    if sys.argv[1] == 'selfcheck':
        selfcheck(int(sys.argv[2]), int(sys.argv[3]))
    else:
        rng = random.Random(int(sys.argv[2])); n = int(sys.argv[3])
        cases = [gen(rng) for _ in range(n)]
        exp = [run(c) for c in cases]
        json.dump(cases, open(sys.argv[4], 'w')); json.dump(exp, open(sys.argv[5], 'w'))
        print(sum(len(x['regions']) for x in exp), 'regions in', n, 'cases;',
              sum(1 for c in cases if c['merge']), 'with merge;', sum(1 for c in cases if c.get('pcts')), 'percentile cases')
