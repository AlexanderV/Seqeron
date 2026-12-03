"""R1-WP10 (A12-2): WindowMasker merge pass.

Literal transcription (std::list iterator semantics emulated with a doubly linked list) of
  * seq_masker.cpp  CSeqMasker::DoMask  (first pass + `if( merge_pass )` block), MergeAvg, Merge, mitem::mitem
  * seq_masker_score_mean_glob.cpp  (Init: mean of the first window's units; PostAdvance/update: running mean
    avg += (x - avg)/num with the NEW last unit; operator() truncates to Uint4)
  * seq_masker_window_ambig.cpp  (FillWindow with unit_step; a unit that contains a non-ACGT base is ambig_unit)
  * seq_masker_istat_ascii.cpp  (ambig_unit = the unit with the smallest count; at(): t_low / t_high clamps)
  * win_mask_config.cpp  defaults: merge_cutoff_score 50, abs_merge_cutoff_dist 8, mean_merge_cutoff_dist 50,
    merge_unit_step 1 (merge_pass false).
Usage: python3 -I repeat_windowmasker_merge_oracle.py SEED N cases.json expected.json
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import repeat_windowmasker_oracle as base

U32 = 0xFFFFFFFF


class Node:
    def __init__(self, start=0, end=0, avg=0.0):
        self.start, self.end, self.avg = start, end, avg
        self.prev = self.next = None


class DList:
    """std::list<mitem> with begin()/end() iterators (end = sentinel)."""
    def __init__(self):
        self.end = Node(); self.end.prev = self.end.next = self.end

    @property
    def begin(self): return self.end.next

    def push_back(self, n):
        n.prev = self.end.prev; n.next = self.end
        self.end.prev.next = n; self.end.prev = n

    def erase(self, n):                      # returns the following iterator
        n.prev.next = n.next; n.next.prev = n.prev
        return n.next

    def items(self):
        n = self.begin
        while n is not self.end:
            yield n; n = n.next


def make_scores(data, k, at, ambig_score):
    """U[j] = unit score of the k-mer starting at j; ambig_unit score when a non-ACGT base is inside."""
    out = []
    for j in range(len(data) - k + 1):
        w = data[j:j + k]
        if all(c in base.L for c in w):
            u = 0
            for c in w: u = (u << 2) + base.L[c] - 1
            out.append(at(u))
        else:
            out.append(ambig_score)
    return out


def mitem(start, end, k, W, step, U, n_data):
    """CSeqMaskerWindowAmbig(start, unit_step=step) + CSeqMaskerScoreMeanGlob until window End >= end.
    FillWindow is emulated literally, including the stale `units` entries a window truncated by the end of the
    data leaves behind (only reachable with merge_unit_step > 1)."""
    nu = (W - k) // step + 1
    units = [0] * nu

    def fill(ws):
        e = ws
        it = 0
        while it < W and e < n_data:
            if it >= k - 1 and (it + 1 - k) % step == 0:
                units[(it + 1 - k) // step] = U[e - k + 1]   # score of the unit that ends at e (ambig inside -> ambig)
            it += 1; e += 1
        return e - 1

    wstart = start
    wend = fill(wstart)
    avg = 0.0
    for i in range(nu):
        avg += units[i]
    avg /= nu
    num = nu
    while wend < end:
        wstart += step                         # Advance(step): unit_step > 1 or ambig -> FillWindow(start + step)
        wend = fill(wstart)
        num += 1
        avg += (units[nu - 1] - avg) / num     # update(window[num_units - 1])
    return Node(start, end, float(int(avg) & U32))   # avg = (*score)() : Uint4


def merge_avg(mi, umi, k, step):
    tmp = mi; nxt = mi.next
    n1 = (tmp.end - tmp.start - k + 2) // step
    n2 = (umi.end - umi.start - k + 2) // step
    n3 = (nxt.end - nxt.start - k + 2) // step
    N = (nxt.end - tmp.start - k + 2) // step
    return (tmp.avg * n1 + umi.avg * n2 + nxt.avg * n3) / N


def do_merge(m, mi, um, umi):
    """CSeqMasker::Merge; returns the new umi (um.erase result)."""
    tmp = mi; nxt = mi.next
    tmp.end = nxt.end
    m.erase(nxt)
    return um.erase(umi)


def merge_pass(mask, k, W, U, cutoff_score, abs_dist, mean_dist, step, n_data):
    if len(mask) < 2:
        return mask
    masked, unmasked = DList(), DList()
    for idx in range(len(mask) - 1):
        masked.push_back(mitem(mask[idx][0], mask[idx][1], k, W, step, U, n_data))
        nstart = mask[idx][1] - k + 2
        unmasked.push_back(mitem(nstart, mask[idx + 1][0] + k - 2, k, W, step, U, n_data))
    masked.push_back(mitem(mask[-1][0], mask[-1][1], k, W, step, U, n_data))

    count = 0
    ii = masked.begin
    j = unmasked.begin
    k_, l_ = ii.prev, ii.next            # k = ii; --k; l = ii; ++l
    while ii is not masked.end:
        k_, l_ = ii.prev, ii.next
        ldist = (ii.start - k_.end - 1) if ii is not masked.begin else 0
        tmpend = masked.end.prev
        rdist = (l_.start - ii.end - 1) if ii is not tmpend else 0
        lavg = ravg = 0.0
        can_left = bool(count and ldist and ldist <= mean_dist)
        can_right = bool(rdist and rdist <= mean_dist)
        if can_left:
            tmp = j.prev
            lavg = merge_avg(k_, tmp, k, step)
            can_left = can_left and lavg >= cutoff_score
        if can_right:
            ravg = merge_avg(ii, j, k, step)
            can_right = can_right and ravg >= cutoff_score
        if can_right:
            if can_left:
                if ravg >= lavg:
                    count += 1; ii = ii.next; j = j.next
                else:
                    count -= 1
                    j = j.prev
                    k_.avg = merge_avg(k_, j, k, step)
                    j = do_merge(masked, k_, unmasked, j)
                    if count:
                        k_ = k_.prev; ii = k_; j = j.prev; count -= 1
                    else:
                        ii = k_
            else:
                count += 1; ii = ii.next; j = j.next
        elif can_left:
            count -= 1
            j = j.prev
            k_.avg = merge_avg(k_, j, k, step)
            j = do_merge(masked, k_, unmasked, j)
            if count:
                k_ = k_.prev; ii = k_; j = j.prev; count -= 1
            else:
                ii = k_
        else:
            ii = ii.next; j = j.next; count = 0

    ii = masked.begin; j = unmasked.begin; k_ = ii; ii = ii.next
    while ii is not masked.end:
        if k_.end + abs_dist >= ii.start:
            k_.avg = merge_avg(k_, j, k, step)
            j = do_merge(masked, k_, unmasked, j)
            ii = k_
            ii = ii.next
            if ii is masked.end:
                break
        k_ = ii; ii = ii.next; j = j.next
    return [(n.start, n.end) for n in masked.items()]


def run(c):
    seqs, k, W = c['seqs'], c['k'], c['w']
    both = c['both']
    counts = base.count_units(seqs, k) if both else base.count_fwd(seqs, k)
    tlow, thigh = c.get('tlow'), c.get('thigh')
    use_min = c.get('use_min') if c.get('use_min') is not None else ((tlow + 1) // 2 if tlow else 0)
    use_max = c.get('use_max') if c.get('use_max') is not None else (thigh or 0)

    def raw(u):
        return counts.get(min(u, base.rc(u, k)), 0) if both else counts.get(u, 0)

    def at(u):
        res = raw(u)
        if tlow is not None and (res == 0 or res < tlow):
            return use_min
        if thigh is not None and res > thigh:
            return use_max
        return res

    minc = min(counts.values()) if counts else 0

    def at_count(res):
        if tlow is not None and (res == 0 or res < tlow):
            return use_min
        if thigh is not None and res > thigh:
            return use_max
        return res

    ambig_score = at_count(minc)
    out = []
    for idx, s in enumerate(seqs):
        data = s.upper()
        if len(data) < W:
            continue
        mk = main_mask(data, k, W, c['t'], c['e'], at)
        if c['merge']:
            U = make_scores(data, k, at, ambig_score)
            mk = merge_pass(mk, k, W, U, c['mcut'], c['abs'], c['mean'], c['mstep'], len(data))
        for a, b in mk:
            best = 0
            for j in range(a, b - k + 2):
                w = data[j:j + k]
                if all(ch in base.L for ch in w):
                    u = 0
                    for ch in w: u = (u << 2) + base.L[ch] - 1
                    best = max(best, at(u))
            out.append([f's{idx}', a, b, best])
    return out


def main_mask(data, k, W, cutoff, textend, at):
    out = []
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
    return out


def gen(rng):
    k = rng.choice([3, 4, 5, 6, 8])
    W = rng.randint(k, k + rng.choice([2, 6, 12, 20]))
    t = rng.randint(2, 8); e = rng.randint(1, t)
    motif = ''.join(rng.choice('ACGT') for _ in range(rng.randint(k, k + 8)))
    seqs = []
    for _ in range(rng.randint(1, 3)):
        parts = []
        for _ in range(rng.randint(2, 7)):
            parts.append(''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 70))))
            m = motif if rng.random() < .6 else motif[::-1].translate(str.maketrans('ACGT', 'TGCA'))
            parts.append(m * rng.randint(2, 10))
        s = ''.join(parts)
        if rng.random() < .5:
            for _ in range(rng.randint(1, 5)):
                p = rng.randint(0, len(s) - 1); s = s[:p] + rng.choice('NNRYn') + s[p:p + 0] + s[p + 1:]
        if rng.random() < .2: s = s.lower()
        seqs.append(s)
    c = dict(seqs=seqs, k=k, w=W, t=t, e=e, both=rng.random() < .7, merge=True,
             mcut=rng.choice([1, 2, 5, 10, 50]), abs=rng.choice([0, 1, 4, 8, 20]),
             mean=rng.choice([0, 10, 50, 120]), mstep=rng.choice([1, 1, 1, 2, 3]))
    if rng.random() < .4:
        c['tlow'] = rng.choice([2, 3]); c['thigh'] = rng.choice([6, 12])
        c['use_min'] = rng.choice([None, 1]); c['use_max'] = rng.choice([None, 7])
    return c


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1])); n = int(sys.argv[2])
    cases = [gen(rng) for _ in range(n)]
    exp = [run(c) for c in cases]
    for c, r in zip(cases, exp):                       # sanity: how often does the merge pass change anything
        pass
    json.dump(cases, open(sys.argv[3], 'w')); json.dump(exp, open(sys.argv[4], 'w'))
    changed = 0
    for c in cases:
        c2 = dict(c); c2['merge'] = False
        changed += run(c2) != run(c)
    print(sum(len(x) for x in exp), 'regions in', n, 'cases;', changed, 'cases changed by the merge pass')
