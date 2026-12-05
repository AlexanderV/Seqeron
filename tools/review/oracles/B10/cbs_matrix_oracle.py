"""B10 R3-WP12 oracle: composition-based score matrices of NCBI BLAST+ (-comp_based_stats 1/2/3), independent numpy/scipy computation.

Transcribed from the C text of blast_kappa.c / composition_adjustment.c / compo_mode_condition.c / optimize_target_freq.c (NCBI C++ toolkit master),
but the optimisation is NOT the C Newton solver: the target frequencies minimise D(x||q) subject to the marginals and (mode 2/3) sum x ln(x/(r c)) = RE.
Stationarity gives x_ij = a_i b_j q_ij^t (r_i c_j)^(1-t); a, b come from Sinkhorn scaling, t from a scalar root find (scipy brentq) so that the relative
entropy hits 0.44.  Lambda of the observed score distribution comes from scipy brentq (sum p_s e^(lambda s) = 1).
Usage: cbs_matrix_oracle.py OUT.jsonl SEED N   -> one JSON line per (query, subject, mode) pair with the compositions, the rule, the lambda ratio
and the integer scaled 28x28 matrix (NCBIstdaa order, scale factor 32)."""
import json, math, random, sys, os
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
T = json.load(open(os.path.join(HERE, "cbs_tables.json")))
JOINT = np.array(T["joint"]).reshape(20, 20)
BG = np.array(T["bg"])
FREQ_RATIOS = np.array(T["fr"]).reshape(28, 28)
STDAA = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"
ORD20 = "ARNDCQEGHILKMFPSTWYV"
ALPHA_CONVERT = [-1, 0, -1, 4, 3, 6, 13, 7, 8, 9, 11, 10, 12, 2, 14, 5, 1, 15, 16, 19, 17, -1, 18, -1, -1, -1, -1, -1]
TRUE_POS = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22]
B, C, D, E, I, L, N, Q, X, Z, U, STOP, O, J = 2, 3, 4, 5, 9, 11, 13, 15, 21, 23, 24, 25, 26, 27
SCORE_MIN = -32768
SCALE = 32

def idx(a): return STDAA.index(a)

def nint(x): return int(x + (0.5 if x >= 0 else -0.5))

# ideal ungapped lambda: BLOSUM62 vs the Robinson background
ROB = dict(A=78.05, C=19.25, D=53.64, E=62.95, F=38.56, G=73.77, H=21.99, I=51.42, K=57.44, L=90.19, M=22.43, N=44.87, P=52.03, Q=42.64, R=51.29, S=71.20, T=58.41, V=64.41, W=13.30, Y=32.16)
rob = np.array([ROB[a] for a in ORD20]); rob = rob / rob.sum()
def blosum62_rows():
    # the integer BLOSUM62 in ARNDCQEGHILKMFPSTWYV order, from composition_adjustment.c BLOS62 (reordered there as A R N D C Q E G H I L K M F P S T W Y V)
    rows = [[4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0],[-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3],[-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3],
    [0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],[-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2],
    [-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2],[0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3],
    [-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3],[-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1],[-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1],[-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2],[1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2],
    [0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0],[-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1],[0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4]]
    return np.array(rows, float)
B62 = blosum62_rows()

def lam_root(score, p_row, p_col):
    """positive root of sum p_i q_j exp(lambda s_ij) = 1 (the ungapped lambda of the score distribution)."""
    f = lambda l: float(np.sum(np.outer(p_row, p_col) * np.exp(l * score)) - 1.0)
    return brentq(f, 1e-9, 5.0, xtol=1e-14, rtol=1e-14)

IDEAL_LAMBDA = lam_root(B62, rob, rob)

def read_composition(seq):
    prob = np.zeros(28); n = 0
    for ch in seq:
        k = idx(ch) if ch in STDAA else X
        if ALPHA_CONVERT[k] >= 0 or k == U:
            prob[k] += 1; n += 1
    if prob[U] > 0: prob[C] += prob[U]; prob[U] = 0
    if n > 0: prob /= n
    return prob, n

def gather(p28): return np.array([p28[c] for c in sorted((c for c in range(28) if ALPHA_CONVERT[c] >= 0), key=lambda c: ALPHA_CONVERT[c])])

def rel_entropy(a, b):
    v = 0.0
    for x, y in zip(a, b):
        t = (x + y) / 2
        if t > 0:
            if x > 0: v += x * math.log(x / t) / 2
            if y > 0: v += y * math.log(y / t) / 2
    return math.sqrt(max(v, 0))

def high_pair(p, n):
    if n <= 50: return False
    s = sorted(p, reverse=True)
    return s[0] + s[1] > 0.4

def choose_rule(mode, lq, lm, pq, pm):
    if mode == 1: return 0
    if mode == 3: return 4
    d_mq = rel_entropy(pm, pq); d_mm = rel_entropy(pm, BG); d_qm = rel_entropy(pq, BG)
    angle = math.acos((d_mm**2 + d_qm**2 - d_mq**2) / 2.0 / d_mm / d_qm) * 180 / 3.1415926543
    large, small = max(lq, lm), min(lq, lm)
    if high_pair(pq, lq) or high_pair(pm, lm): return 4
    if d_mq > 0.16 and large / small > 3.0 and angle > 70.0: return 0
    return 4

def target_freqs(row, col, re_target=0.44):
    """x = argmin D(x||JOINT) with marginals row/col and sum x ln(x/(row col)) = re_target (Sinkhorn + brentq on the tilt exponent t)."""
    q = JOINT
    rc = np.outer(row, col)
    def tilted(t):
        base = q**t * rc**(1 - t)
        a = np.ones(20); b = np.ones(20)
        for _ in range(100000):
            a_new = row / (base @ b)
            b_new = col / (base.T @ a_new)
            done = max(np.max(np.abs(a_new - a)), np.max(np.abs(b_new - b))) < 1e-15
            a, b = a_new, b_new
            if done: break
        return base * np.outer(a, b)
    def re_of(t):
        x = tilted(t)
        return float(np.sum(x * np.log(x / rc)))
    # t = 1 is the closest-to-q solution (RE of the joint under the new marginals), t = 0 gives independence (RE 0): bracket in between or beyond
    lo, hi = 0.0, 1.0
    f_hi = re_of(hi) - re_target
    if f_hi < 0:   # the RE cannot be reached by relaxing towards q: extrapolate beyond 1 (mu < 0 side)
        hi = 1.0
        while re_of(hi) - re_target < 0 and hi < 50: hi *= 2
    t = brentq(lambda t: re_of(t) - re_target, lo + 1e-9, hi, xtol=1e-14, rtol=1e-14)
    return tilted(t), t

def std_scores(x20, row20, col20, start_matrix, lam):
    """s_ScoresStdAlphabet: 28x28 integer matrix from the 20x20 target frequencies and the (pseudocount-adjusted) marginals."""
    def unpack(p20):
        r = np.zeros(28)
        for c in range(28):
            if ALPHA_CONVERT[c] >= 0: r[c] = p20[ALPHA_CONVERT[c]]
        r[B] = r[D] + r[N]; r[Z] = r[E] + r[Q]; r[J] = r[I] + r[L]
        return r
    rp, cp = unpack(row20), unpack(col20)
    s = x20.sum()
    S = np.zeros((28, 28))
    for A in range(28):
        if ALPHA_CONVERT[A] < 0: continue
        a = ALPHA_CONVERT[A]
        for Bc in range(28):
            if ALPHA_CONVERT[Bc] >= 0: S[A, Bc] = x20[a, ALPHA_CONVERT[Bc]] / s
        S[A, B] = S[A, D] + S[A, N]; S[A, Z] = S[A, E] + S[A, Q]; S[A, J] = S[A, I] + S[A, L]
    S[B, :] = S[D, :] + S[N, :]; S[Z, :] = S[E, :] + S[Q, :]; S[J, :] = S[I, :] + S[L, :]
    for i in range(28):
        for j in range(28):
            if rp[i] > 0 and cp[j] > 0: S[i, j] /= rp[i] * cp[j]
    return finish_scores(S, rp, cp, start_matrix, lam)

def finish_scores(S, rp, cp, start_matrix, lam):
    S = S.copy()
    for i in range(28):
        for j in range(28):
            S[i, j] = SCORE_MIN if S[i, j] == 0.0 else math.log(S[i, j]) / lam
    valid = [i for i in range(28) if ALPHA_CONVERT[i] >= 0]
    def avg_row(i): return sum(S[i, j] * cp[j] for j in valid)
    def avg_col(j): return sum(S[i, j] * rp[i] for i in valid)
    xx = 0.0
    for i in valid:
        a = avg_row(i); S[i, X] = min(a, -1.0); xx += a * rp[i]; S[X, i] = min(avg_col(i), -1.0)
    S[X, X] = min(xx, -1.0)
    for k in (B, Z, J):
        S[k, X] = min(sum(S[k, j] * cp[j] for j in valid), -1.0)
        S[X, k] = min(sum(S[i, k] * rp[i] for i in valid), -1.0)
    S[U, :] = S[C, :]; S[:, U] = S[:, C]
    S[O, :] = S[X, :]; S[:, O] = S[:, X]
    M = np.array([[nint(S[i, j]) if S[i, j] >= -2**31 else -2**31 for j in range(28)] for i in range(28)])
    M[:, STOP] = start_matrix[:, STOP]; M[STOP, :] = start_matrix[STOP, :]
    return M

def start_matrix_and_lambda():
    lam = IDEAL_LAMBDA / SCALE
    M = np.zeros((28, 28), int)
    for i in range(28):
        for j in range(28):
            v = FREQ_RATIOS[i, j]
            M[i, j] = nint(SCORE_MIN if v == 0.0 else math.log(v) / lam)
    return M, lam

START, UNG_LAMBDA = start_matrix_and_lambda()

def scale_old(qp, sp):
    """Blast_CompositionBasedStats: lambda of the start matrix under (query, subject) composition -> ratio -> rescaled frequency ratios."""
    cnt = {}
    for i in range(28):
        for aa in TRUE_POS:
            v = START[i, aa]
            cnt[v] = cnt.get(v, 0.0) + qp[i] * sp[aa]
    # the score distribution is used as is (unnormalised sums of products of the two compositions)
    scores = np.array(sorted(k for k in cnt if k > SCORE_MIN))
    probs = np.array([cnt[k] for k in scores])
    f = lambda l: float(np.sum(probs * np.exp(l * scores)) - 1.0)
    if np.sum(probs * scores) >= 0 or scores.min() >= 0 or scores.max() <= 0:
        lam_c = -1.0
    else:
        lam_c = brentq(f, 1e-12, 1.0, xtol=1e-14, rtol=1e-14)
    ratio = max(min(1.0, lam_c / UNG_LAMBDA), 0.5)
    lam = UNG_LAMBDA / ratio
    S = FREQ_RATIOS.copy()
    M = finish_scores(S, qp, sp, START, lam)
    return M, ratio

def adjust(query, subject, mode):
    qp, qn = read_composition(query); sp, sn = read_composition(subject)
    pq, pm = gather(qp), gather(sp)
    rule = choose_rule(mode, len(query), len(subject), pq, pm)
    if rule == 4:
        row = (1 - 20 / (qn + 20)) * pq / pq.sum() + 20 / (qn + 20) * JOINT.sum(axis=1)
        col = (1 - 20 / (sn + 20)) * pm / pm.sum() + 20 / (sn + 20) * JOINT.sum(axis=0)
        x, t = target_freqs(row, col)
        M = std_scores(x, row, col, START, UNG_LAMBDA)
        return dict(rule=4, ratio=1.0, matrix=M.tolist(), t=t, row=row.tolist(), col=col.tolist(), tf_sum=float(x.sum()),
                    tf_re=float(np.sum(x * np.log(x / np.outer(row, col)))), q_comp=qp.tolist(), s_comp=sp.tolist())
    M, ratio = scale_old(qp, sp)
    return dict(rule=0, ratio=ratio, matrix=M.tolist(), q_comp=qp.tolist(), s_comp=sp.tolist())

def rand_protein(rng, n, fav=None, strength=0.0):
    out = []
    w = [ROB[a] for a in ORD20]
    while len(out) < n:
        out.append(rng.choice(fav) if fav and rng.random() < strength else rng.choices(ORD20, weights=w)[0])
    return "".join(out)

def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    with open(out, "w") as fh:
        k = 0
        while k < n:
            lq = rng.choice([40, 60, 120, 250]); ls = rng.choice([40, 80, 150, 400, 900])
            fq = rng.sample(ORD20, rng.choice([2, 4, 6])) if rng.random() < 0.6 else None
            fs = rng.sample(ORD20, rng.choice([2, 4, 6])) if rng.random() < 0.6 else None
            q = rand_protein(rng, lq, fq, rng.choice([0.3, 0.5, 0.7])); s = rand_protein(rng, ls, fs, rng.choice([0.3, 0.5, 0.7]))
            if rng.random() < 0.2: q = q[:10] + "UX" + q[12:]
            mode = rng.choice([1, 2, 2, 3])
            r = adjust(q, s, mode)
            fh.write(json.dumps(dict(query=q, subject=s, mode=mode, **r)) + "\n")
            k += 1

if __name__ == "__main__":
    main()
