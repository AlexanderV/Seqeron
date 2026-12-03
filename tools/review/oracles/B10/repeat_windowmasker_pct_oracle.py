"""R1-WP9 (A12-1): WindowMasker percentile thresholds and T_low/T_high score clamping.

Literal transcription of
  * win_mask_gen_counts.cpp  CWinMaskCountsGenerator::process / operator()  (ecode accounting, max_count = 500,
    th = "90,99,99.5,99.8" -> t_low, t_extend, t_threshold, t_high via
    `previous < th[j] && current >= th[j] -> index[j] = i`)
  * seq_masker_istat_ascii.cpp CSeqMaskerIstatAscii::at   (count == 0 or < t_low -> use_min_count = (t_low+1)/2;
    count > t_high -> use_max_count = t_high)
  * seq_masker.cpp DoMask (first pass) through repeat_windowmasker_oracle.mask logic.
Usage: python3 -I repeat_windowmasker_pct_oracle.py SEED N cases.json expected.json
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import repeat_windowmasker_oracle as base

MAX_COUNT = 500
NCBI_TH = (90.0, 99.0, 99.5, 99.8)


def thresholds(seqs, k, th=NCBI_TH):
    """index[0..3] = t_low, t_extend, t_threshold, t_high (first pass of operator(); min_count = 1)."""
    counts = base.count_units(seqs, k)               # canonical unit -> count (palindromes incremented twice)
    total_ecodes = 0
    score_counts = [0] * MAX_COUNT
    for u, c in counts.items():
        ru = base.rc(u, k)
        w = 1 if u == ru else 2
        if c > 0:
            total_ecodes += w
        if c >= 1:                                    # min_count = 1
            if c >= MAX_COUNT:
                score_counts[MAX_COUNT - 1] += w
            else:
                score_counts[c - 1] += w
    if total_ecodes == 0:
        return None
    for i in range(1, MAX_COUNT):
        score_counts[i] += score_counts[i - 1]
    offset = total_ecodes - score_counts[MAX_COUNT - 1]
    index = [0, 0, 0, 0]
    previous = 0.0
    for i in range(1, MAX_COUNT + 1):
        current = 100.0 * (float(score_counts[i - 1] + offset) / float(total_ecodes))
        for j in range(4):
            if previous < th[j] and current >= th[j]:
                index[j] = i
        previous = current
    return index


def mask(seqs_all, seq, k, cutoff, W, textend, tlow, thigh, use_min, use_max):
    counts = base.count_units(seqs_all, k)

    def raw(u):
        return counts.get(min(u, base.rc(u, k)), 0)

    def at(u):
        res = raw(u)
        if tlow is not None and (res == 0 or res < tlow):
            return use_min
        if thigh is not None and res > thigh:
            return use_max
        return res

    data = seq.upper()
    out = []
    if len(data) < W:
        return out
    w = base.Window(data, k, W)
    start = end = cend = 0
    while w.state:
        s = sum(at(u) for u in w.units) // len(w.units)
        ws, we = w.start, w.end
        if s < textend:
            if end > start and ws > cend:
                out.append((start, end)); start = end = cend = 0
        elif s < cutoff:
            if end > start:
                if ws > cend + 1:
                    out.append((start, end)); start = end = cend = 0
                else:
                    cend = we
        else:
            if end > start:
                if ws > cend + 1:
                    out.append((start, end)); start = ws
            else:
                start = ws
            cend = end = we
        w.advance()
    if end > start:
        out.append((start, end))
    return [(a, b, max(at(u) for u in base.unit_list(data, k, a, b))) for a, b in out]


def gen(rng):
    c = base.gen(rng)
    k = c['k']
    # percentile mode (4 sorted percentiles) with optional explicit count overrides
    pcts = sorted(rng.choice([1, 10, 25, 50, 75, 90, 95, 99, 99.5, 99.8, 100]) for _ in range(4))
    if rng.random() < 0.4:
        pcts = list(NCBI_TH)
    c['pcts'] = pcts
    c['use_min'] = rng.choice([None, None, 1, 2])
    c['use_max'] = rng.choice([None, None, 3, 10])
    c['clamp'] = rng.random() < 0.8      # False: only percentile T_extend / T_threshold, no T_low/T_high clamp
    return c


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1])); n = int(sys.argv[2])
    cases = [gen(rng) for _ in range(n)]
    exp = []
    for c in cases:
        idx = thresholds(c['seqs'], c['k'], c['pcts'])
        if idx is None:
            exp.append({'index': None, 'regions': []}); continue
        tlow, textend, tthres, thigh = idx
        use_min = c['use_min'] if c['use_min'] is not None else (tlow + 1) // 2
        use_max = c['use_max'] if c['use_max'] is not None else thigh
        regs = []
        for i, s in enumerate(c['seqs']):
            for a, b, cp in mask(c['seqs'], s, c['k'], tthres, c['w'], textend,
                                 tlow if c['clamp'] else None, thigh if c['clamp'] else None, use_min, use_max):
                regs.append([f's{i}', a, b, cp])
        exp.append({'index': idx, 'regions': regs})
    json.dump(cases, open(sys.argv[3], 'w')); json.dump(exp, open(sys.argv[4], 'w'))
    print(sum(len(x['regions']) for x in exp), 'regions in', n, 'cases;',
          sum(1 for x in exp if x['index'] is None), 'without units')
