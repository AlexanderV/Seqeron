"""B10 R10-WP12 (A22-10) oracle: direct values of the public tblastn helper routines, independent transcription of the NCBI C text.

Sources opened (NCBI C++ toolkit, src/algo/blast/core): blast_stat.c (BLAST_UnevenGapSumE / SmallGapSumE / LargeGapSumE / s_BlastSumP /
s_BlastSumPCalc / BLAST_KarlinPtoE), ncbi_math.c (BLAST_LnFactorial -> s_LnGamma = Lukes 10-digit series, BLAST_LnGammaInt,
BLAST_RombergIntegrate, BLAST_Log1p, BLAST_Expm1), composition_adjustment.c (Blast_GetRelativeEntropy, Blast_ApplyPseudocounts,
Blast_CalcLambdaFullPrecision, Blast_MatrixEntropy, Blast_TargetFreqEntropy, Blast_EntropyOldFreqNewContext, Blast_TrueAaToStdTargetFreqs,
Blast_Int4MatrixFromFreq, Blast_CompositionBasedStats).
The root finders and the constrained optimisation are NOT transcribed from C: lambda comes from scipy brentq, the target frequencies from the
Sinkhorn/tilt oracle of cbs_matrix_oracle.py, so the check is algorithm-independent where the C code is iterative.
Usage: python3 -I blast_helpers_oracle.py OUT.jsonl SEED   (needs numpy + scipy; cbs_matrix_oracle.py and cbs_tables.json in the same directory)."""
import json, math, random, sys, os
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cbs_matrix_oracle as cbs  # noqa: E402

INT4_MAX = 2147483647
DBL_EPS = 2.2204460492503131e-16

# ---- ncbi_math.c --------------------------------------------------------------------------------------------------------
GAMMA_COEF = [4.694580336184385e+04, -1.560605207784446e+05, 2.065049568014106e+05, -1.388934775095388e+05, 5.031796415085709e+04,
              -9.601592329182778e+03, 8.785855930895250e+02, -3.155153906098611e+01, 2.908143421162229e-01, -2.319827630494973e-04,
              1.251639670050933e-10]
NCBIMATH_LNPI = 1.1447298858494001741434273513530587116472948129153
NCBIMATH_LN2 = 0.69314718055994530941723212145817656807550013436026

def s_general_lngamma0(x):
    """s_GeneralLnGamma(x, 0) for x >= 1 (Lukes series, '10 digits')."""
    dim = len(GAMMA_COEF)
    xx = x - 1.0
    tx = xx + dim
    tmp = tx
    k = dim
    k -= 1
    value = GAMMA_COEF[k] / tmp
    while k > 0:
        k -= 1
        tmp -= 1.0
        value += GAMMA_COEF[k] / tmp
    value += 1.0
    value = math.log(value)
    tmp = tx + 0.5
    value += ((NCBIMATH_LNPI + NCBIMATH_LN2) / 2.0) + (xx + 0.5) * math.log(tmp) - tmp
    return value

FACT = [1.0]
for i in range(1, 35):
    FACT.append(FACT[-1] * i)

def ln_gamma_int(n):
    if n > 1 and n < len(FACT):
        return math.log(FACT[n - 1])
    return s_general_lngamma0(float(n))

def ln_factorial(x):
    return 0.0 if x <= 0.0 else s_general_lngamma0(x + 1.0)

def expm1_blast(x):
    ax = abs(x)
    if ax > .33:
        return math.exp(x) - 1.0
    if ax < 1e-16:
        return x
    return x * (1.0 + x * (0.5 + x * (1. / 6 + x * (1. / 24 + x * (1. / 120 + x * (1. / 720 + x * (1. / 5040 + x * (
        1. / 40320 + x * (1. / 362880 + x * (1. / 3628800 + x * (1. / 39916800 + x * (1. / 479001600 + x / 6227020800.))))))))))))

def log1p_blast(x):
    if abs(x) >= 0.2:
        return math.log(x + 1.0)
    s, y, i = 0.0, x, 0
    while i < 500:
        i += 1
        s += y / i
        if abs(y) < DBL_EPS:
            break
        y *= x
        i += 1
        s -= y / i
        if y < DBL_EPS:
            break
        y *= x
    return s

def romberg(f, p, q, eps, epsit, itmin):
    MAXD = 20
    itmin = min(max(1, itmin), MAXD - 1)
    epsit = min(max(epsit, 1), 3)
    epsck = itmin - epsit
    epsit_cnt = 0
    romb = [0.0] * MAXD
    npts = 1
    h = q - p
    x = f(p)
    if abs(x) == math.inf: return x
    y = f(q)
    if abs(y) == math.inf: return y
    romb[0] = 0.5 * h * (x + y)
    i = 1
    while i < MAXD:
        s = 0.0
        x = p + 0.5 * h
        for _ in range(npts):
            y = f(x)
            if abs(y) == math.inf: return y
            s += y
            x += h
        romb[i] = 0.5 * (romb[i - 1] + h * s)
        n = 4
        for j in range(i - 1, -1, -1):
            romb[j] = (n * romb[j + 1] - romb[j]) / (n - 1)
            n *= 4
        if i > epsck:
            if abs(romb[1] - romb[0]) > eps * abs(romb[0]):
                epsit_cnt = 0
                i += 1; npts *= 2; h *= 0.5
                continue
            epsit_cnt += 1
            if i >= itmin and epsit_cnt >= epsit:
                return romb[0]
        i += 1; npts *= 2; h *= 0.5
    return math.inf

# ---- blast_stat.c -------------------------------------------------------------------------------------------------------
TAB2 = [0.01669, 0.0249, 0.03683, 0.05390, 0.07794, 0.1111, 0.1559, 0.2146, 0.2890, 0.3794, 0.4836, 0.5965, 0.7092, 0.8114, 0.8931, 0.9490,
        0.9806, 0.9944, 0.9989]
TAB3 = [0.9806, 0.9944, 0.9989, 0.0001682, 0.0002542, 0.0003829, 0.0005745, 0.0008587, 0.001278, 0.001893, 0.002789, 0.004088, 0.005958,
        0.008627, 0.01240, 0.01770, 0.02505, 0.03514, 0.04880, 0.06704, 0.09103, 0.1220, 0.1612, 0.2097, 0.2682, 0.3368, 0.4145, 0.4994,
        0.5881, 0.6765, 0.7596, 0.8326, 0.8922, 0.9367, 0.9667, 0.9846, 0.9939, 0.9980]
TAB4 = [2.658e-07, 4.064e-07, 6.203e-07, 9.450e-07, 1.437e-06, 2.181e-06, 3.302e-06, 4.990e-06, 7.524e-06, 1.132e-05, 1.698e-05, 2.541e-05,
        3.791e-05, 5.641e-05, 8.368e-05, 0.0001237, 0.0001823, 0.0002677, 0.0003915, 0.0005704, 0.0008275, 0.001195, 0.001718, 0.002457,
        0.003494, 0.004942, 0.006948, 0.009702, 0.01346, 0.01853, 0.02532, 0.03431, 0.04607, 0.06128, 0.08068, 0.1051, 0.1352, 0.1719,
        0.2157, 0.2669, 0.3254, 0.3906, 0.4612, 0.5355, 0.6110, 0.6849, 0.7544, 0.8168, 0.8699, 0.9127, 0.9451, 0.9679, 0.9827, 0.9915, 0.9963]

def sum_p_calc(r, s):
    EPS = 0.002
    if r == 1:
        return math.exp(-s) if s > 8. else -expm1_blast(-math.exp(-s))
    if r < 1: return 0.0
    if r < 8:
        if s <= -2.3 * r: return 1.0
    elif r < 15:
        if s <= -2.5 * r: return 1.0
    elif r < 27:
        if s <= -3.0 * r: return 1.0
    elif r < 51:
        if s <= -3.4 * r: return 1.0
    elif r < 101:
        if s <= -4.0 * r: return 1.0
    stddev = math.sqrt(r)
    stddev4 = 4. * stddev
    r1 = r - 1
    if r > 100:
        if s <= -r * r1 - stddev4: return 1.0
    logr = math.log(r)
    mean = r * (1. - logr) - 0.5
    if s <= mean - stddev4: return 1.0
    if s >= mean:
        t = s + 6. * stddev; itmin = 1
    else:
        t = mean + 6. * stddev; itmin = 2
    adj1 = (r - 2) * logr - ln_gamma_int(r1) - ln_gamma_int(r)
    st = {}
    def outer(x):
        y = math.exp(x - st["sdvir"]) if x - st["sdvir"] < 709.78 else math.inf
        if y == math.inf: return 0.0
        if r - 2 == 0: return math.exp(st["adj2"] - y)
        if x == 0.: return 0.0
        return math.exp((r - 2) * math.log(x) + st["adj2"] - y)
    def inner(sv):
        st["adj2"] = adj1 - sv
        st["sdvir"] = sv / r
        mx = st["sdvir"] + 3. if sv > 0. else 3.
        return romberg(outer, 0., mx, EPS, 0, 1)
    while True:
        d = romberg(inner, s, t, EPS, 0, itmin)
        if d == math.inf: return d
        cont = s < mean and d < 0.4 and itmin < 4
        itmin += 1
        if not cont: break
    return d if d < 1. else 1.

def sum_p(r, s):
    if r == 1: return -expm1_blast(-math.exp(-s))
    if r <= 4:
        if r < 1: return 0.0
        r1 = r - 1
        if s >= r * r + r1:
            a = ln_gamma_int(r + 1)
            return r * math.exp(r1 * math.log(s) - s - a - a)
        if s > -2 * r:
            a = s + s + 4 * r
            i = int(a)
            a -= i
            tab = [TAB2, TAB3, TAB4][r - 2]
            i = (len(tab) - 1) - i
            return a * tab[i - 1] + (1. - a) * tab[i]
        return 1.0
    return sum_p_calc(r, s)

def karlin_p_to_e(p):
    if p < 0.0 or p > 1.0: return -2147483648
    if p == 1.0: return INT4_MAX
    return -log1p_blast(-p)

def finish(sum_e, wd):
    if wd == 0.0: return INT4_MAX
    sum_e /= wd
    return INT4_MAX if sum_e > INT4_MAX else sum_e

def small_gap(sp, num, xsum, ql, sl, ss, wd):
    if num == 1: e = ss * math.exp(-xsum)
    else:
        pss = float(sl) * float(ql)
        xsum -= math.log(pss) + 2 * (num - 1) * math.log(float(sp))
        xsum -= ln_factorial(float(num))
        e = karlin_p_to_e(sum_p(num, xsum)) * (float(ss) / pss)
    return finish(e, wd)

def uneven_gap(qsp, ssp, num, xsum, ql, sl, ss, wd):
    if num == 1: e = ss * math.exp(-xsum)
    else:
        pss = float(sl) * float(ql)
        xsum -= math.log(pss) + (num - 1) * (math.log(float(qsp)) + math.log(float(ssp)))
        xsum -= ln_factorial(float(num))
        e = karlin_p_to_e(sum_p(num, xsum)) * (float(ss) / pss)
    return finish(e, wd)

def large_gap(num, xsum, ql, sl, ss, wd):
    if num == 1: e = ss * math.exp(-xsum)
    else:
        xsum -= num * math.log(float(sl) * float(ql)) - ln_factorial(float(num))
        e = karlin_p_to_e(sum_p(num, xsum)) * (float(ss) / (float(ql) * float(sl)))
    return finish(e, wd)

# ---- composition_adjustment.c -------------------------------------------------------------------------------------------
JOINT, BG, FR, ALPHA_CONVERT = cbs.JOINT, cbs.BG, cbs.FREQ_RATIOS, cbs.ALPHA_CONVERT
SCORE_MIN = cbs.SCORE_MIN

def lam_of(score, rp, cp):
    """positive root of sum rp_i cp_j exp(lambda s_ij) = 1 over the rows/cols with non-zero probability (scipy brentq), -1 if none."""
    mask = np.outer(rp > 0, cp > 0)
    w = np.outer(rp, cp)[mask]; s = score[mask]
    if s.max() <= 0.0 or float(np.sum(w * s)) >= 0: return -1.0
    return brentq(lambda l: float(np.sum(w * np.exp(l * s)) - 1.0), 1e-12, 5.0, xtol=1e-15, rtol=1e-15)

def main():
    out, seed = sys.argv[1], int(sys.argv[2])
    rng = random.Random(seed)
    rows = []
    # --- sum statistics (num 1..8 hit the closed form, the tables and the Romberg integral; large xsum / small xsum hit the p = 1 cut)
    for kind in ("small", "uneven", "large"):
        for num in (1, 2, 3, 4, 5, 6, 8):
            for _ in range(5 if num > 4 else 8):
                xsum = rng.uniform(-6.0, 45.0) if num <= 4 else rng.uniform(-8.0, 40.0)
                ql, sl = rng.randint(40, 900), rng.randint(60, 4000)
                ss = rng.randint(10**4, 10**9)
                wd = rng.choice([0.9, 0.09, 0.009, 0.0009])
                a = dict(kind=kind, num=num, xsum=xsum, ql=ql, sl=sl, ss=ss, wd=wd)
                if kind == "small":
                    a["sp"] = rng.choice([49, 50, 60]); a["e"] = small_gap(a["sp"], num, xsum, ql, sl, ss, wd)
                elif kind == "uneven":
                    a["qsp"] = rng.choice([50, 60]); a["ssp"] = rng.choice([41, 51]); a["e"] = uneven_gap(a["qsp"], a["ssp"], num, xsum, ql, sl, ss, wd)
                else:
                    a["e"] = large_gap(num, xsum, ql, sl, ss, wd)
                rows.append(dict(op="sumE", **a))
    rows.append(dict(op="sumE", kind="large", num=1, xsum=1.0, ql=100, sl=100, ss=10**4, wd=0.0, e=large_gap(1, 1.0, 100, 100, 10**4, 0.0)))
    for p in (0.0, 1e-12, 1e-5, 0.01, 0.15, 0.3, 0.9, 1.0, 1.5, -0.5):
        rows.append(dict(op="ptoe", p=p, e=karlin_p_to_e(p)))
    for r in (1, 2, 3, 4, 5, 6, 7, 9, 12):
        for s in (-12.0, -3.0, -1.0, 0.0, 2.5, 7.0, 12.0, 25.0):
            rows.append(dict(op="sumP", r=r, s=s, p=sum_p(r, s)))
    for x in (0.0, -1.0, 1.0, 2.0, 5.0, 10.0, 33.0, 34.0, 35.0, 60.0, 150.5, 1000.0):
        rows.append(dict(op="lnfact", x=x, v=ln_factorial(x)))
    # --- composition helpers
    for _ in range(12):
        a = np.array([rng.random() ** 2 for _ in range(20)]); a /= a.sum()
        b = np.array([rng.random() ** 2 for _ in range(20)]); b /= b.sum()
        if rng.random() < 0.4: a[rng.randrange(20)] = 0.0; a /= a.sum()
        rows.append(dict(op="relent", a=a.tolist(), b=b.tolist(), v=cbs.rel_entropy(a, b)))
        n = rng.choice([0, 1, 40, 500]); pc = rng.choice([20, 50]) if n == 0 else rng.choice([0, 20, 50])
        bgd = BG / BG.sum()
        sc = a.sum() if a.sum() != 0 else 1.0
        w = pc / (n + pc) if (n + pc) else 0.0
        rows.append(dict(op="pseudo", p=a.tolist(), n=n, bg=bgd.tolist(), pc=pc, v=((1 - w) * a / sc + w * bgd).tolist()))
    # lambda: random integer score matrices with negative mean
    for _ in range(10):
        sc = np.array(cbs.B62) + np.array([[rng.uniform(-0.4, 0.4) for _ in range(20)] for _ in range(20)])
        rp = np.array([rng.random() + .05 for _ in range(20)]); rp /= rp.sum()
        cp = np.array([rng.random() + .05 for _ in range(20)]); cp /= cp.sum()
        lam = lam_of(sc, rp, cp)
        ent = float(np.sum(lam * sc * np.exp(lam * sc) * np.outer(rp, cp)))
        rows.append(dict(op="lamfp", score=sc.tolist(), rp=rp.tolist(), cp=cp.tolist(), lam=lam, ent=ent))
    rows.append(dict(op="lamfp", score=(-np.ones((20, 20))).tolist(), rp=(np.ones(20) / 20).tolist(), cp=(np.ones(20) / 20).tolist(), lam=-1.0, ent=0.0))
    # integer score distribution lambda (s_CalcLambda = Blast_KarlinLambdaNR): normalised p over [lo, hi]
    for lo, hi in ((-4, 11), (-3, 5), (-6, 2)):
        for _ in range(4):
            sc = np.arange(lo, hi + 1)
            while True:
                p = np.array([rng.random() * (2.0 ** (-abs(v) / 2.0 if v < 0 else -v / 1.5)) + 1e-9 for v in sc]); p /= p.sum()
                if float(np.sum(p * sc)) < 0: break
            lam = brentq(lambda l: float(np.sum(p * np.exp(l * sc)) - 1.0), 1e-12, 5.0, xtol=1e-15, rtol=1e-15)
            rows.append(dict(op="calclambda", p=p.tolist(), lo=lo, hi=hi, lam=lam))
    # ideal ungapped lambda
    rows.append(dict(op="ideal", v=cbs.IDEAL_LAMBDA))
    # target-frequency entropy, old-freq-new-context
    tf_re = float(np.sum(JOINT * np.log(JOINT / np.outer(JOINT.sum(1), JOINT.sum(0)))))
    rows.append(dict(op="tfent", freq=JOINT.tolist(), v=tf_re))
    for _ in range(6):
        rp = np.array([rng.random() + .02 for _ in range(20)]); rp /= rp.sum()
        cp = np.array([rng.random() + .02 for _ in range(20)]); cp /= cp.sum()
        # scores = ln(freq / (oldrow oldcol)), lambda = 1.0-scale root against the NEW marginals
        sco = np.log(JOINT / np.outer(JOINT.sum(1), JOINT.sum(0)))
        lam = lam_of(sco, rp, cp)
        ent = float(np.sum(lam * sco * np.exp(lam * sco) * np.outer(rp, cp)))
        rows.append(dict(op="entold", freq=JOINT.tolist(), rp=rp.tolist(), cp=cp.tolist(), lam=lam, ent=ent))
    # TrueAaToStd + Int4MatrixFromFreq
    std = np.zeros((28, 28))
    s = JOINT.sum()
    for A in range(28):
        if ALPHA_CONVERT[A] < 0: continue
        for Bc in range(28):
            if ALPHA_CONVERT[Bc] >= 0: std[A, Bc] = JOINT[ALPHA_CONVERT[A], ALPHA_CONVERT[Bc]] / s
        std[A, cbs.B] = std[A, cbs.D] + std[A, cbs.N]; std[A, cbs.Z] = std[A, cbs.E] + std[A, cbs.Q]; std[A, cbs.J] = std[A, cbs.I] + std[A, cbs.L]
    for k, (u, v) in ((cbs.B, (cbs.D, cbs.N)), (cbs.Z, (cbs.E, cbs.Q)), (cbs.J, (cbs.I, cbs.L))):
        std[k, :] = std[u, :] + std[v, :]
    rows.append(dict(op="std", freq=JOINT.tolist(), v=std.tolist()))
    lam = cbs.UNG_LAMBDA
    m = [[cbs.nint(SCORE_MIN if FR[i, j] == 0.0 else math.log(FR[i, j]) / lam) if (FR[i, j] == 0.0 or math.log(FR[i, j]) / lam >= -2**31) else -2**31
          for j in range(28)] for i in range(28)]
    rows.append(dict(op="int4", freq=FR.tolist(), lam=lam, v=m))
    # CompositionBasedStats = scale_old on random compositions (start matrix / ratio / scaled matrix)
    for _ in range(14):
        lq, ls = rng.choice([30, 120, 400]), rng.choice([30, 150, 700])
        fq = rng.sample(cbs.ORD20, rng.choice([2, 4, 6])) if rng.random() < 0.6 else None
        fs = rng.sample(cbs.ORD20, rng.choice([2, 4, 6])) if rng.random() < 0.6 else None
        q = cbs.rand_protein(rng, lq, fq, rng.choice([0.3, 0.6])); sj = cbs.rand_protein(rng, ls, fs, rng.choice([0.3, 0.6]))
        qp, _n = cbs.read_composition(q); sp, _m = cbs.read_composition(sj)
        M, ratio = cbs.scale_old(qp, sp)
        rows.append(dict(op="cbstats", q=q, s=sj, ratio=ratio, matrix=M.tolist()))
    # CompositionMatrixAdj, all four constrained/unconstrained rules, from random compositions: target freq via the tilt oracle
    def tilted(row, col, t):
        rc = np.outer(row, col); base = JOINT ** t * rc ** (1 - t)
        a = np.ones(20); b = np.ones(20)
        for _ in range(100000):
            an = row / (base @ b); bn = col / (base.T @ an)
            done = max(np.max(np.abs(an - a)), np.max(np.abs(bn - b))) < 1e-15
            a, b = an, bn
            if done: break
        return base * np.outer(a, b)
    for _ in range(10):
        lq, ls = rng.choice([60, 150]), rng.choice([80, 400])
        fq = rng.sample(cbs.ORD20, 4); fs = rng.sample(cbs.ORD20, 4)
        q = cbs.rand_protein(rng, lq, fq, 0.5); sj = cbs.rand_protein(rng, ls, fs, 0.5)
        qp, qn = cbs.read_composition(q); sp, sn = cbs.read_composition(sj)
        pq, pm = cbs.gather(qp), cbs.gather(sp)
        row = (1 - 20 / (qn + 20)) * pq / pq.sum() + 20 / (qn + 20) * JOINT.sum(1)
        col = (1 - 20 / (sn + 20)) * pm / pm.sum() + 20 / (sn + 20) * JOINT.sum(0)
        rule = rng.choice([1, 2, 3, 4])
        if rule == 1:
            x = tilted(row, col, 1.0)
        else:
            if rule == 2:   # RE of the old matrix in the new context (EntropyOldFreqNewContext on the un-pseudocounted marginals)
                rp0, cp0 = pq, pm
                sco = np.log(JOINT / np.outer(JOINT.sum(1), JOINT.sum(0)))
                lamn = lam_of(sco, rp0, cp0)
                re_t = float(np.sum(lamn * sco * np.exp(lamn * sco) * np.outer(rp0, cp0))) if lamn > 0 else 0.0
            elif rule == 3:
                re_t = tf_re
            else:
                re_t = 0.44
            if re_t <= 0:
                x = tilted(row, col, 1.0)
            else:
                x, _t = cbs.target_freqs(row, col, re_t)
        M = cbs.std_scores(x, row, col, cbs.START, cbs.UNG_LAMBDA)
        rows.append(dict(op="cma", rule=rule, q=q, s=sj, matrix=M.tolist()))
    with open(out, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    print(len(rows), "rows")

if __name__ == "__main__":
    main()
