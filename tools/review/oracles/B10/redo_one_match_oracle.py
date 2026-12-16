"""B10 R13 (A22-10) oracle: direct values of BlastCompositionRedo.RedoOneMatch (NCBI Blast_RedoOneMatch for one tblastn subject).

Sources opened (NCBI C++ toolkit, src/algo/blast/core): redo_alignment.c (Blast_RedoOneMatch, s_WindowsFromTranslatedAligns, s_WindowInfoJoin,
s_LocationCompareWindows, s_SubjectCompareWindows, s_DistinctAlignmentsSort, s_IsContained, s_IsSameEndPoint, s_IsSimilarEndPoint,
s_WithDistinctEnds, s_preliminaryTestNearIdentical, s_GetComposition), blast_kappa.c (s_ResultHspToDistinctAlign, s_SequenceGetTranslatedRange,
s_DoSegSequenceData, s_TestNearIdentical, s_ExtendRight/Left, s_FindNumIdentical, s_CreateWordArray, s_RedoOneAlignment, s_GappingParamsNew,
s_GetAlignParams), blast_gapalign.c (BLAST_GappedAlignmentWithTraceback, ALIGN_EX, Blast_PrelimEditBlockToGapEditScript),
composition_adjustment.c (Blast_GetCompositionRange).
Independent parts: the gapped extension is a literal python transcription of ALIGN_EX (own data structures); the composition-adjusted matrix and
the adjustment rule come from cbs_matrix_oracle.py (Sinkhorn + brentq, not the C Newton solver); SEG is the installed BLAST+ `segmasker`
(window 10, locut 1.8, hicut 2.1 = BLASTP_MASK_INSTRUCTIONS).
kMinFractionNearIdentical: the master text has 0.95, the installed tblastn 2.12.0 behaves as 0.96 (see BlastCompositionRedo.cs); cases for which the
two constants give different results are dropped, so the corpus is valid for both.
Usage: python3 -I redo_one_match_oracle.py OUT.jsonl SEED N   (needs numpy + scipy, cbs_matrix_oracle.py + cbs_tables.json, segmasker on PATH)."""
import json, math, os, random, subprocess, sys, tempfile
from functools import cmp_to_key

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cbs_matrix_oracle as cbs  # noqa: E402

STDAA = cbs.STDAA
MININT = -2147483648 // 2 if False else -(2 ** 31) // 2  # INT4_MIN/2 (C integer division truncates: -1073741824)
LN2 = 0.69314718055994530941723212145817656807550013436026
SCALE = 32
WINDOW_BORDER = 200
MARGIN = 20
STOP = 25

def enc(s): return [STDAA.index(c) for c in s]

# ---------------------------------------------------------------- ALIGN_EX (blast_gapalign.c) ----------------------------------------------
SUB, GAP_A, GAP_B = 3, 0, 6                 # eGapAlignSub, eGapAlignDel (SCRIPT_GAP_IN_A), eGapAlignIns (SCRIPT_GAP_IN_B)
EXT_A, EXT_B, OPMASK = 0x10, 0x40, 0x07

def align_ex(qa, sb, M, N, matrix, gap_open, gap_extend, x_dropoff):
    """qa(a) = query residue of DP row a (1..M), sb(b) = subject residue of column b_index (0..N-1); returns (best_score, a_off, b_off, ops)
    where ops is the GapPrelimEditBlock (list of [op, num], emitted from the optimum back to the origin, equal ops merged)."""
    goe = gap_open + gap_extend
    if x_dropoff < goe: x_dropoff = goe
    if N <= 0 or M <= 0: return 0, 0, 0, []
    best_arr = [MININT] * (N + 8); gap_arr = [MININT] * (N + 8)
    rows = {0: {}}
    score = -goe
    best_arr[0] = 0; gap_arr[0] = -goe
    i = 1
    while i <= N:
        if score < -x_dropoff: break
        best_arr[i] = score; gap_arr[i] = score - goe
        score -= gap_extend
        rows[0][i] = GAP_A
        i += 1
    b_size = i
    best_score = 0; a_off = b_off = 0
    first_b = 0
    for a_index in range(1, M + 1):
        row = rows[a_index] = {}
        mrow = matrix[qa(a_index)]
        score = MININT; score_gap_row = MININT
        last_b = first_b
        b_index = first_b
        while b_index < b_size:
            score_gap_col = gap_arr[b_index]
            next_score = best_arr[b_index] + mrow[sb(b_index)]
            script = SUB; script_col = EXT_B; script_row = EXT_A
            if score < score_gap_col:
                script = GAP_B; score = score_gap_col
            if score < score_gap_row:
                script = GAP_A; score = score_gap_row
            if best_score - score > x_dropoff:
                if first_b == b_index: first_b += 1
                else: best_arr[b_index] = MININT
            else:
                last_b = b_index
                if score > best_score:
                    best_score = score; a_off = a_index; b_off = b_index
                score_gap_row -= gap_extend
                score_gap_col -= gap_extend
                if score_gap_col < score - goe:
                    gap_arr[b_index] = score - goe
                else:
                    gap_arr[b_index] = score_gap_col
                    script += script_col
                if score_gap_row < score - goe:
                    score_gap_row = score - goe
                else:
                    script += script_row
                best_arr[b_index] = score
            score = next_score
            row[b_index] = script
            b_index += 1
        if first_b == b_size: break
        if last_b < b_size - 1:
            b_size = last_b + 1
        else:
            while score_gap_row >= best_score - x_dropoff and b_size <= N:
                best_arr[b_size] = score_gap_row
                gap_arr[b_size] = score_gap_row - goe
                score_gap_row -= gap_extend
                row[b_size] = GAP_A
                b_size += 1
        if b_size <= N:
            best_arr[b_size] = MININT; gap_arr[b_size] = MININT
            b_size += 1
    a_index, b_index = a_off, b_off
    script = SUB
    ops = []
    while a_index > 0 or b_index > 0:
        nxt = rows[a_index][b_index]
        if script == GAP_A:
            script = nxt & OPMASK
            if nxt & EXT_A: script = GAP_A
        elif script == GAP_B:
            script = nxt & OPMASK
            if nxt & EXT_B: script = GAP_B
        else:
            script = nxt & OPMASK
        if script == GAP_A: b_index -= 1
        elif script == GAP_B: a_index -= 1
        else: a_index -= 1; b_index -= 1
        if ops and ops[-1][0] == script: ops[-1][1] += 1
        else: ops.append([script, 1])
    return best_score, a_off, b_off, ops

def gapped_with_traceback(query, subject, q_start, s_start, matrix, gap_open, gap_extend, xdrop):
    """BLAST_GappedAlignmentWithTraceback (non-OOF): returns (score, qs, qe, ss, se, script[(0=sub,1=del,2=ins), n])."""
    q_length, s_length = len(query), len(subject)
    M, N = q_start + 1, s_start + 1
    def at(seq, i):  # the translation buffer carries NULLB sentinels (code 0, '-') on both sides
        return seq[i] if 0 <= i < len(seq) else 0
    score_left, pq, ps, rev = align_ex(lambda a: query[M - a], lambda b: at(subject, N - b - 1), M, N, matrix, gap_open, gap_extend, xdrop)
    query_start = q_start - pq + 1
    subject_start = s_start - ps + 1
    score_right = 0; fwd = []; found_end = False
    if q_start < q_length and s_start < s_length:
        found_end = True
        score_right, pq2, ps2, fwd = align_ex(lambda a: query[q_start + a], lambda b: at(subject, s_start + b + 1),
                                              q_length - q_start - 1, s_length - s_start - 1, matrix, gap_open, gap_extend, xdrop)
        query_stop = q_start + pq2 + 1
        subject_stop = s_start + ps2 + 1
    if not found_end:
        query_stop = q_start - 1; subject_stop = s_start - 1
    # Blast_PrelimEditBlockToGapEditScript
    esp = [list(x) for x in rev]
    if fwd:
        if rev and fwd[-1][0] == rev[-1][0]:
            esp[-1][1] += fwd[-1][1]
            tail = fwd[:-1]
        else:
            tail = fwd
        for op in reversed(tail): esp.append(list(op))
    while esp and esp[0][0] != SUB:
        score_left += gap_open + esp[0][1] * gap_extend
        if esp[0][0] == GAP_A: subject_start += esp[0][1]
        else: query_start += esp[0][1]
        esp.pop(0)
    while esp and esp[-1][0] != SUB:
        score_right += gap_open + esp[-1][1] * gap_extend
        if esp[-1][0] == GAP_A: subject_stop -= esp[-1][1]
        else: query_stop -= esp[-1][1]
        esp.pop()
    conv = {SUB: 0, GAP_A: 1, GAP_B: 2}
    return score_left + score_right, query_start, query_stop, subject_start, subject_stop, [[conv[o], n] for o, n in esp]

# ---------------------------------------------------------------- near identical (blast_kappa.c) ----------------------------------------------
def extend_right(q, qo, qlen, s, so, slen, max_shift):
    ident = 0; qp = sp = 0
    while qp < qlen and sp < slen:
        match = False
        while qp < qlen and sp < slen and q[qo + qp] == s[so + sp]:
            ident += 1; qp += 1; sp += 1
        n = 1
        while n < max_shift and qp + n + 1 < qlen and sp + n + 1 < slen and not match:
            if q[qo + qp + n] == s[so + sp + n] and q[qo + qp + n + 1] == s[so + sp + n + 1]:
                qp += n + 2; sp += n + 2; ident += 2; match = True
            if not match and q[qo + qp + n] == s[so + sp] and q[qo + qp + n + 1] == s[so + sp + 1]:
                qp += n + 2; sp += 2; ident += 2; match = True
            if not match and q[qo + qp] == s[so + sp + n] and q[qo + qp + 1] == s[so + sp + n + 1]:
                qp += 2; sp += n + 2; ident += 2; match = True
            n += 1
        if match: continue
        break
    return ident, qp, sp

def extend_left(q, qo, qlen, s, so, slen, max_shift):
    qp = qlen - 1; sp = slen - 1; ident = 0
    while qp >= 0 and sp >= 0:
        match = False
        while qp > 0 and sp > 0 and q[qo + qp] == s[so + sp]:
            ident += 1; qp -= 1; sp -= 1
        n = 1
        while n < max_shift and qp - n - 1 > 0 and sp - n - 1 > 0 and not match:
            if q[qo + qp - n] == s[so + sp - n] and q[qo + qp - n - 1] == s[so + sp - n - 1]:
                qp -= n + 2; sp -= n + 2; ident += 2; match = True
            if not match and q[qo + qp - n] == s[so + sp] and q[qo + qp - n - 1] == s[so + sp - 1]:
                qp -= n + 2; sp -= 2; ident += 2; match = True
            if not match and q[qo + qp] == s[so + sp - n] and q[qo + qp - 1] == s[so + sp - n - 1]:
                qp -= 2; sp -= n + 2; ident += 2; match = True
            n += 1
        if match: continue
        break
    return ident, qlen - qp - 1, slen - sp - 1

MASK40 = 0xFFFFFFFFFF

def get_hash(d, o, w=8):
    h = 0
    for k in range(w): h = (h << 5) + d[o + k]
    return h

def create_word_array(qd):
    n = len(qd)
    if n < 8: return None
    hs = [0] * (n - 8 + 1)
    hs[0] = get_hash(qd, 0)
    for i in range(1, n - 8):
        hs[i] = (((hs[i - 1] << 5)) & MASK40) + qd[i + 7]
    return hs

def find_num_identical(q, qo, qh, qho, qlen, s, so, slen, max_shift):
    w = 8
    if qlen < w or slen < w: return 0
    h = 0; qfrom = sfrom = 0; ident = 0; match = False
    sp = 0
    while sp < slen - w:
        if sp == 0 or match: h = get_hash(s, so + sp)
        else: h = (((h << 5)) & MASK40) + s[so + sp + w - 1]
        qp = qfrom
        while qp < qlen - w:
            if qh[qho + qp] == h: break
            qp += 1
        if qp < qlen - w:
            qs, ss = qp, sp
            match = True
            ident += w
            li, _, _ = extend_left(q, qo + qfrom, qs - qfrom, s, so + sfrom, ss - sfrom, max_shift)
            ident += li
            ri, qr, sr = extend_right(q, qo + qs + w, qlen - qs - w, s, so + ss + w, slen - ss - w, max_shift)
            ident += ri
            qfrom = qs + w + qr
            sfrom = ss + w + sr
            sp = sfrom - 1
        else:
            match = False
        sp += 1
    return ident

def test_near_identical(subject, subj_off, qd, qwords, a, frac):
    qs = a['qs']; qe = a['qe'] - 1
    ss = a['ss'] - subj_off; se = a['se'] - subj_off - 1
    qlen = qe - qs + 1; slen = se - ss + 1
    alen = min(qlen, slen)
    ident, qr, sr = extend_right(qd, qs, qlen, subject, ss, slen, 8)
    if qr >= qlen or sr >= slen:
        return ident / alen > frac
    li, ql, sl = extend_left(qd, qs + qr, qlen - qr, subject, ss + sr, slen - sr, 8)
    ident += li
    if ql + qr >= qlen or sl + sr >= slen:
        return ident / alen > frac
    ident += find_num_identical(qd, qs + qr, qwords, qs + qr, qlen - ql - qr, subject, ss + sr, slen - sl - sr, 8)
    return ident / alen > frac

# ---------------------------------------------------------------- SEG (installed segmasker) -----------------------------------------------------
_seg_cache = {}

def seg_mask(seq):
    """Returns (masked sequence, biased) for 'S 10 1.8 2.1'."""
    if seq in _seg_cache: return _seg_cache[seq]
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, 's.fa')
        open(fa, 'w').write('>s\n' + seq + '\n')
        out = subprocess.run(['segmasker', '-in', fa, '-window', '10', '-locut', '1.8', '-hicut', '2.1', '-outfmt', 'interval'],
                             check=True, capture_output=True, text=True).stdout.splitlines()
    chars = list(seq); biased = False
    for line in out:
        if line.startswith('>') or not line.strip(): continue
        a, b = line.replace('-', ' ').split()
        biased = True
        for k in range(int(a), int(b) + 1): chars[k] = 'X'
    _seg_cache[seq] = (''.join(chars), biased)
    return _seg_cache[seq]

# ---------------------------------------------------------------- composition (composition_adjustment.c / cbs oracle) --------------------------
def composition_range(data, length, start, finish):
    left = start
    i = left
    while i > 0:
        if data[i - 1] == STOP:
            if i + MARGIN < left: left = i + MARGIN
            break
        i -= 1
    if i == 0: left = 0
    right = finish
    i = right
    while i < length:
        if data[i] == STOP:
            if i - MARGIN > right: right = i - MARGIN
            break
        i += 1
    if i == length: right = length
    return left, right

_adj_cache = {}

def adjust(query, comp_str, window_len, mode):
    """Blast_AdjustScores via the cbs oracle, but with the composition taken from comp_str and the lengths (query, window) as in the C call."""
    key = (query, comp_str, window_len, mode)
    if key in _adj_cache: return _adj_cache[key]
    import numpy as np
    qp, qn = cbs.read_composition(query); sp, sn = cbs.read_composition(comp_str)
    pq, pm = cbs.gather(qp), cbs.gather(sp)
    rule = cbs.choose_rule(mode, len(query), window_len, pq, pm)
    if rule == 4:
        row = (1 - 20 / (qn + 20)) * pq / pq.sum() + 20 / (qn + 20) * cbs.JOINT.sum(axis=1)
        col = (1 - 20 / (sn + 20)) * pm / pm.sum() + 20 / (sn + 20) * cbs.JOINT.sum(axis=0)
        x, t = cbs.target_freqs(row, col)
        M = cbs.std_scores(x, row, col, cbs.START, cbs.UNG_LAMBDA)
    else:
        M, _ = cbs.scale_old(qp, sp)
    res = ([[int(v) for v in r] for r in M.tolist()], rule)
    _adj_cache[key] = res
    return res

# ---------------------------------------------------------------- Blast_RedoOneMatch -----------------------------------------------------------
def align_cmp(a, b):  # s_AlignmentCmp
    for ka, kb, sign in (('score', 'score', -1), ('ss', 'ss', 1), ('se', 'se', -1), ('qs', 'qs', 1), ('qe', 'qe', -1)):
        if a[ka] != b[kb]:
            r = (a[ka] > b[kb]) - (a[ka] < b[kb])
            return r * sign
    return 0

def contained(a, b, c, d, e, f): return a <= c and b >= c and d <= f and e >= f

def sign(x): return (x > 0) - (x < 0)

def is_contained(inn, alignments, lam):
    thresh = inn['score'] + 2.0 * LN2 / lam
    for a in alignments:
        if sign(inn['frame']) == sign(a['frame']):
            if (contained(a['qs'], a['qe'], inn['qs'], a['ss'], a['se'], inn['ss'])
                    and contained(a['qs'], a['qe'], inn['qe'], a['ss'], a['se'], inn['se']) and thresh <= a['score']):
                return True
    return False

def same_end(n, a): return (a['qs'] == n['qs'] and a['ss'] == n['ss']) or (a['qe'] == n['qe'] and a['se'] == n['se'])

def similar_end(n, a):
    sc = contained(a['qs'], a['qe'], n['qs'], a['ss'], a['se'], n['ss'])
    ec = contained(a['qs'], a['qe'], n['qe'], a['ss'], a['se'], n['se'])
    return (sc and n['qs'] - n['ss'] == a['qs'] - a['ss']) or (ec and n['qe'] - n['se'] == a['qe'] - a['se'])

def with_distinct_ends(new, old, same_adjustment):
    for a in old:
        if a['frame'] == new['frame'] and ((same_adjustment and same_end(new, a)) or (not same_adjustment and similar_end(new, a))):
            if new['score'] <= a['score']:
                return old
    kept = [a for a in old if not (a['frame'] == new['frame'] and ((a['qs'] == new['qs'] and a['ss'] == new['ss'])
                                                                   or (a['qe'] == new['qe'] and a['se'] == new['se'])))]
    return [new] + kept

def redo_one_match(query, prelim, frames, mode, gapped_lambda, cutoff_min, sum_stats, near_frac):
    """frames: {frame: protein string}; prelim: list of dicts qs, qe, ss, se, score, frame, qseed, sseed. Returns the result list (C list order)."""
    if not prelim: return []
    qd = enc(query)
    qwords = create_word_array(qd)
    qlen = len(query)
    lam_scaled = gapped_lambda / SCALE
    gap_open, gap_ext = 11 * SCALE, 1 * SCALE
    xdrop = int(max(25 * LN2 / lam_scaled, 0))
    cutoff_s = cutoff_min * SCALE if sum_stats else 1
    near_cutoff = 1.74 * LN2 / lam_scaled
    fenc = {f: enc(p) for f, p in frames.items()}
    results = []

    # s_ResultHspToDistinctAlign + s_WindowsFromTranslatedAligns
    windows = []
    for h in prelim:
        al = dict(score=h['score'] * SCALE, qs=h['qs'], qe=h['qe'], ss=h['ss'], se=h['se'], frame=h['frame'], hsp=h, rule=-1)
        tl = len(frames[h['frame']])
        windows.append(dict(begin=max(0, al['ss'] - WINDOW_BORDER), end=min(tl, al['se'] + WINDOW_BORDER), ctx=h['frame'], aligns=[al]))
    windows.sort(key=lambda w: (w['ctx'], w['begin'], w['end']))
    joined = []
    for k, w in enumerate(windows):
        nxt = windows[k + 1] if k + 1 < len(windows) else None
        if nxt is not None and w['ctx'] == nxt['ctx'] and w['end'] >= nxt['begin']:
            nxt['begin'] = min(nxt['begin'], w['begin']); nxt['end'] = max(nxt['end'], w['end'])
            nxt['aligns'] = nxt['aligns'] + w['aligns']
        else:
            joined.append(w)
    for w in joined:
        w['aligns'].sort(key=cmp_to_key(align_cmp))
    joined.sort(key=lambda w: (w['begin'], w['end'], w['ctx']))

    for w in joined:
        subject = None
        maybe_biased = True
        near = True; old_near = False
        num_adj = 0
        for hi, ina in enumerate(w['aligns']):
            if hi == 0 or maybe_biased:
                # s_preliminaryTestNearIdentical (cutoff > 0)
                if (ina['se'] - ina['ss'] + 1) < min(qlen, 50): near = False
                else:
                    alen = min(ina['qe'] - ina['qs'], ina['se'] - ina['ss'])
                    near = not (ina['score'] / alen < near_cutoff)
            if hi == 0 or (maybe_biased and near != old_near):
                subject = list(fenc[w['ctx']][w['begin']:w['end']])
                # s_SequenceGetTranslatedRange: SEG unless the aligned part is near identical
                if maybe_biased and not (near and test_near_identical(subject, w['begin'], qd, qwords, w['aligns'][0], near_frac)):
                    masked, biased = seg_mask(''.join(STDAA[c] for c in subject))
                    subject = enc(masked)
                    maybe_biased = biased
            if not is_contained(ina, results, lam_scaled):
                left, right = composition_range(subject, len(subject), ina['ss'] - w['begin'], ina['se'] - w['begin'])
                comp = ''.join(STDAA[c] for c in subject[left:right])
                matrix, rule = adjust(query, comp, len(subject), mode)
                num_adj += 1
                h = ina['hsp']
                score, qs, qe, ss, se, script = gapped_with_traceback(qd, subject, h['qseed'], h['sseed'] - w['begin'], matrix, gap_open, gap_ext, xdrop)
                if script and score >= cutoff_s:
                    new = dict(score=score, qs=qs, qe=qe, ss=ss + w['begin'], se=se + w['begin'], frame=w['ctx'], rule=rule, script=script, hsp=h)
                    results = with_distinct_ends(new, results, num_adj == 1)
            old_near = near
    return results

# ---------------------------------------------------------------- case generation -----------------------------------------------------------------
AA = "ACDEFGHIKLMNPQRSTVWY"
ROB = cbs.ROB if hasattr(cbs, 'ROB') else dict(A=78.05, C=19.25, D=53.64, E=62.95, F=38.56, G=73.77, H=21.99, I=51.42, K=57.44, L=90.19, M=22.43, N=44.87, P=52.03, Q=42.64, R=51.29, S=71.20, T=58.41, V=64.41, W=13.30, Y=32.16)
B62 = cbs.B62  # 20x20 in ARNDCQEGHILKMFPSTWYV order
ORD20 = cbs.ORD20

def b62(a, b): return int(B62[ORD20.index(a)][ORD20.index(b)])

def rand_prot(rng, n, fav=None, strength=0.0):
    w = [ROB[a] for a in AA]
    out = []
    while len(out) < n:
        if fav and rng.random() < strength: out.append(rng.choice(fav))
        else: out.append(rng.choices(AA, weights=w)[0])
    return ''.join(out)

def mutate(rng, seg, sub, indel):
    out = []
    for ch in seg:
        r = rng.random()
        if r < sub: out.append(rng.choice(AA))
        elif r < sub + indel / 2: continue
        elif r < sub + indel: out.append(ch); out.append(rng.choice(AA))
        else: out.append(ch)
    return ''.join(out)

def make_case(rng):
    qlen = rng.choice([60, 90, 140, 200, 260])
    qfav = rng.sample(AA, rng.choice([2, 4])) if rng.random() < 0.4 else None
    query = rand_prot(rng, qlen, qfav, 0.4)
    nframes = rng.choice([1, 1, 2, 3])
    fl = rng.sample([-3, -2, -1, 1, 2, 3], nframes)
    frames = {}; prelim = []
    for f in fl:
        flen = rng.choice([300, 450, 700])
        sfav = rng.sample(AA, rng.choice([1, 3])) if rng.random() < 0.5 else None
        prot = list(rand_prot(rng, flen, sfav, rng.choice([0.2, 0.45])))
        for _ in range(rng.randint(0, 3)):  # translation stops in the background
            prot[rng.randrange(flen)] = '*'
        if rng.random() < 0.5:  # a low complexity stretch
            p = rng.randrange(flen - 40); prot[p:p + rng.randint(12, 30)] = [rng.choice(AA)] * rng.randint(12, 30)
            prot = prot[:flen]
        pos = rng.randrange(0, 60)
        for _ in range(rng.randint(1, 3)):
            a = rng.randrange(0, max(1, qlen - 50)); b = min(qlen, a + rng.randint(40, 130))
            kind = rng.choice(['near', 'near', 'mid', 'far'])
            sub = {'near': rng.choice([0.0, 0.01, 0.03]), 'mid': 0.2, 'far': 0.45}[kind]
            indel = rng.choice([0.0, 0.0, 0.02, 0.05])
            seg = mutate(rng, query[a:b], sub, indel)
            if pos + len(seg) + 5 >= flen: break
            prot[pos:pos + len(seg)] = list(seg)
            # preliminary HSP: the ungapped diagonal over the planted segment (offset by the indel drift is ignored)
            qs, ss = a, pos; n = min(b - a, len(seg))
            score = sum(b62(query[qs + i], seg[i]) for i in range(n))
            for _rep in range(rng.choice([1, 1, 2])):
                lo = rng.randrange(0, max(1, n // 3)); hi = n - rng.randrange(0, max(1, n // 3)) if _rep else n
                lo = lo if _rep else 0
                if hi - lo < 8: continue
                seed = rng.randrange(lo + (hi - lo) // 4, lo + max(1, 3 * (hi - lo) // 4))
                sc = max(15, sum(b62(query[qs + i], seg[i]) for i in range(lo, hi)))
                prelim.append(dict(qs=qs + lo, qe=qs + hi, ss=ss + lo, se=ss + hi, score=sc, frame=f, qseed=qs + seed, sseed=ss + seed))
            pos += len(seg) + rng.choice([5, 60, 150, 420])
            if pos > flen - 60: break
        frames[f] = ''.join(prot)
    # a spurious HSP per frame
    for f in list(frames):
        if rng.random() < 0.4:
            qs = rng.randrange(0, qlen - 20); ss = rng.randrange(0, len(frames[f]) - 20)
            prelim.append(dict(qs=qs, qe=qs + 15, ss=ss, se=ss + 15, score=rng.randint(20, 40), frame=f, qseed=qs + 7, sseed=ss + 7))
    rng.shuffle(prelim)
    return query, frames, prelim

def run_both(query, frames, prelim, mode, sumstat, cutoff_min):
    r96 = redo_one_match(query, prelim, frames, mode, 0.267, cutoff_min, sumstat, 0.96)
    r95 = redo_one_match(query, prelim, frames, mode, 0.267, cutoff_min, sumstat, 0.95)
    def key(r): return [(a['frame'], a['qs'], a['qe'], a['ss'], a['se'], a['score'], a['rule'], a['script']) for a in r]
    return r96, key(r96) == key(r95)

def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    k = dropped = tot_aligns = multi = 0
    with open(out, 'w') as fh:
        while k < n:
            query, frames, prelim = make_case(rng)
            if not prelim: continue
            mode = rng.choice([1, 2, 2, 3]); sumstat = rng.random() < 0.5; cutoff_min = rng.choice([20, 30, 40])
            try:
                res, stable = run_both(query, frames, prelim, mode, sumstat, cutoff_min)
            except Exception as e:  # solver failures of the independent matrix oracle: skip the case
                import traceback; traceback.print_exc(); continue
            if not stable:
                dropped += 1; continue
            row = dict(id=k, query=query, frames={str(f): p for f, p in frames.items()}, mode=mode, sumStats=sumstat, cutoffScoreMin=cutoff_min,
                       gappedLambda=0.267,
                       prelim=[[h['qs'], h['qe'], h['ss'], h['se'], h['score'], h['frame'], h['qseed'], h['sseed']] for h in prelim],
                       expected=[dict(frame=a['frame'], qs=a['qs'], qe=a['qe'], ss=a['ss'], se=a['se'], score=a['score'], rule=a['rule'], script=a['script'])
                                 for a in res])
            fh.write(json.dumps(row) + '\n')
            tot_aligns += len(res); multi += len(res) > 1; k += 1
    print('cases', k, 'alignments', tot_aligns, 'cases with >1 alignment', multi, 'dropped (0.95 vs 0.96 differ)', dropped)

if __name__ == '__main__':
    main()
