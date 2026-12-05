#!/usr/bin/env python3
"""Independent oracle for B10 R4-WP11b (A21-37): HMMER3 pipeline filters on Plan7 profiles (numpy, natural-log space).

Transcribed from the HMMER 3.4 sources read as text from raw.githubusercontent.com/EddyRivasLab/hmmer/master/src and easel:
  generic_msv.c  p7_GMSV          (multihit nu = 2, tbmk = 2/(M(M+1)), tloop = L/(L+3), tmove = 3/(L+3))
  generic_viterbi.c p7_GViterbi   (local, multihit nj = 1)
  generic_fwdback.c p7_GForward   (local, multihit)
  modelconfig.c p7_ProfileConfig (local entry occ[k]/sum_i occ[i](M-i+1)), p7_ReconfigLength
  p7_bg.c p7_bg_SetFilter / p7_bg_SetLength / p7_bg_FilterScore, easel esl_hmm.c esl_hmm_Forward / esl_hmm_Configure
  p7_pipeline.c p7_Pipeline       (F1 0.02 MSV, bias, F2 1e-3 Viterbi [skipped when the MSV P <= F2], F3 1e-5 Forward)
  easel esl_gumbel_surv / esl_exp_surv.
The full DP matrices MMX/IMX/DMX/XMX are kept as numpy arrays indexed [i][k], like the C macros; no C# code is shared.

Usage (python3 -I): plan7_filters_oracle.py <seed> <n> <out.jsonl>
JSONL line: {"hmm": "<HMMER3/f text>", "seq": "...", "opts": {"on","f1","f2","f3","bias"}, "msv": nats, "vit": nats, "fwd": nats,
             "filter": nats, "null": nats, "res": {"passed","stage","msvP","biasP","vitP","fwdP"}}
(P-values are null when the stage is not run.)
"""
import json
import math
import random
import sys

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
BG = np.array([0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
               0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
               0.0540687, 0.0673417, 0.0114135, 0.0304133])
NEG = -np.inf
LN2 = math.log(2.0)


def parse(text):
    lines = text.splitlines()
    head = {}
    i = 0
    stats = {}
    while not lines[i].startswith("HMM "):
        f = lines[i].split()
        if f and f[0] == "LENG":
            head["M"] = int(f[1])
        if f and f[0] == "STATS":
            stats[f[2]] = (float(f[3]), float(f[4]))
        i += 1
    M = head["M"]
    i += 2
    num = lambda t: NEG if t == "*" else -float(t)          # file stores -ln p ('*' = 0)
    compo = None
    if lines[i].split()[0] == "COMPO":
        compo = np.exp([num(t) for t in lines[i].split()[1:21]])
        i += 1
    i += 1                                                  # insert-0 line
    t0 = [num(t) for t in lines[i].split()[:7]]
    i += 1
    mat = np.full((M + 1, 20), NEG)
    tr = np.full((M + 1, 7), NEG)
    tr[0] = t0
    for k in range(1, M + 1):
        mat[k] = [num(t) for t in lines[i].split()[1:21]]
        tr[k] = [num(t) for t in lines[i + 2].split()[:7]]
        i += 3
    return M, mat, tr, compo, stats


def local_entry(M, tr):
    occ = np.zeros(M + 1)
    occ[1] = math.exp(tr[0][0]) + math.exp(tr[0][1])        # t0 MM + MI
    for k in range(2, M + 1):
        occ[k] = occ[k - 1] * (math.exp(tr[k - 1][0]) + math.exp(tr[k - 1][1])) + (1 - occ[k - 1]) * math.exp(tr[k - 1][5])
    z = sum(occ[k] * (M - k + 1) for k in range(1, M + 1))
    bm = np.full(M + 1, NEG)
    for k in range(1, M + 1):
        bm[k] = math.log(occ[k] / z)
    return bm


def msc(mat, M, x):
    """rsc[x][k*2+MSC] = log(e_Mk(x)/bg(x)) (p7_ProfileConfig); residue code -1 scores 0."""
    out = np.zeros(M + 1)
    if x >= 0:
        with np.errstate(divide="ignore"):
            out = mat[:, x] - math.log(BG[x])
    return out


def gmsv(mat, M, seq):
    L = len(seq)
    nu = 2.0
    tloop, tmove = math.log(L / (L + 3)), math.log(3.0 / (L + 3))
    tbmk = math.log(2.0 / (M * (M + 1)))
    tej, tec = math.log((nu - 1) / nu), math.log(1 / nu)
    mmx = np.full((L + 1, M + 1), NEG)
    xN = np.full(L + 1, NEG); xB = xN.copy(); xE = xN.copy(); xC = xN.copy(); xJ = xN.copy()
    xN[0] = 0.0
    xB[0] = tmove
    for i in range(1, L + 1):
        r = msc(mat, M, AA.index(seq[i - 1]))
        for k in range(1, M + 1):
            mmx[i, k] = r[k] + max(mmx[i - 1, k - 1], xB[i - 1] + tbmk)
            xE[i] = max(xE[i], mmx[i, k])
        xJ[i] = max(xJ[i - 1] + tloop, xE[i] + tej)
        xC[i] = max(xC[i - 1] + tloop, xE[i] + tec)
        xN[i] = xN[i - 1] + tloop
        xB[i] = max(xN[i] + tmove, xJ[i] + tmove)
    return xC[L] + tmove


def run_dp(mat, tr, M, seq, viterbi):
    L = len(seq)
    bm = local_entry(M, tr)
    pmove = 3.0 / (L + 3.0)
    lp, lm = math.log(1 - pmove), math.log(pmove)
    em = -LN2                                               # multihit E->J, E->C
    comb = (lambda *a: max(a)) if viterbi else (lambda *a: float(np.logaddexp.reduce(np.array(a))))
    mm = np.full((L + 1, M + 1), NEG); im = mm.copy(); dm = mm.copy()
    xN = np.full(L + 1, NEG); xB = xN.copy(); xE = xN.copy(); xC = xN.copy(); xJ = xN.copy()
    xN[0] = 0.0
    xB[0] = lm
    for i in range(1, L + 1):
        r = msc(mat, M, AA.index(seq[i - 1]))
        for k in range(1, M + 1):
            mm[i, k] = r[k] + comb(mm[i - 1, k - 1] + tr[k - 1][0], im[i - 1, k - 1] + tr[k - 1][3],
                                    dm[i - 1, k - 1] + tr[k - 1][5], xB[i - 1] + bm[k])
            if k < M:
                im[i, k] = comb(mm[i - 1, k] + tr[k][1], im[i - 1, k] + tr[k][4])
            if k > 1:
                dm[i, k] = comb(mm[i, k - 1] + tr[k - 1][2], dm[i, k - 1] + tr[k - 1][6])
        # E: M_k (esc 0) for all k; D_k only counts in Forward (and D_M in Viterbi)
        if viterbi:
            xE[i] = max(max(mm[i, 1:]), dm[i, M])
        else:
            xE[i] = float(np.logaddexp.reduce(np.concatenate([mm[i, 1:], dm[i, 1:]])))
        xJ[i] = comb(xJ[i - 1] + lp, xE[i] + em)
        xC[i] = comb(xC[i - 1] + lp, xE[i] + em)
        xN[i] = xN[i - 1] + lp
        xB[i] = comb(xN[i] + lm, xJ[i] + lm)
    return xC[L] + lm


def filter_score(compo, M, seq):
    """p7_bg_FilterScore: two-state filter HMM Forward (esl_hmm_Forward, rescaled) + null1 length term."""
    L = len(seq)
    p1 = L / (L + 1)
    L1 = M / 8.0
    t = np.array([[p1, 1 - p1], [1 / (L1 + 1), L1 / (L1 + 1)]])
    pi = np.array([0.999, 0.001])
    e = np.vstack([BG, compo])                              # e[state][residue]
    eo = e / BG                                             # esl_hmm_Configure: e / fq
    dp = None
    logsc = 0.0
    for i in range(1, L + 1):
        x = AA.index(seq[i - 1])
        cur = (pi if dp is None else dp @ t) * eo[:, x]
        mx = cur.max()
        dp = cur / mx
        logsc += math.log(mx)
    logsc += math.log(dp.sum())                             # t[k][end] = 1
    return logsc + L * math.log(p1) + math.log(1 - p1)


def gumbel_surv(x, mu, lam):
    y = lam * (x - mu)
    ey = -math.exp(-y)
    return -ey if abs(ey) < 5e-9 else 1.0 - math.exp(ey)


def exp_surv(x, mu, lam):
    return 1.0 if x < mu else math.exp(-lam * (x - mu))


def cascade(msv, vit_fn, fwd_fn, filt, null, stats, o):
    res = {"passed": True, "stage": 0, "msvP": None, "biasP": None, "vitP": None, "fwdP": None}
    if not o["on"]:
        return res
    bits = (msv - null) / LN2
    p = gumbel_surv(bits, *stats["MSV"])
    res["msvP"] = p
    if p > o["f1"]:
        return dict(res, passed=False, stage=1)
    fs = null
    if o["bias"]:
        fs = filt()
        p = gumbel_surv((msv - fs) / LN2, *stats["MSV"])
        res["biasP"] = p
        if p > o["f1"]:
            return dict(res, passed=False, stage=2)
    if p > o["f2"]:
        p = gumbel_surv((vit_fn() - fs) / LN2, *stats["VITERBI"])
        res["vitP"] = p
        if p > o["f2"]:
            return dict(res, passed=False, stage=3)
    p = exp_surv((fwd_fn() - fs) / LN2, *stats["FORWARD"])
    res["fwdP"] = p
    if p > o["f3"]:
        return dict(res, passed=False, stage=4)
    return res


def dirichlet(rng, n, a=1.0):
    g = [rng.gammavariate(a, 1.0) for _ in range(n)]
    s = sum(g)
    return [x / s for x in g]


def nl(p):
    return "*" if p <= 0 else "%.5f" % -math.log(p)


def gen_hmm(rng, M):
    compo = dirichlet(rng, 20, 2.0)
    cons = [rng.randrange(20) for _ in range(M + 1)]
    sharp = rng.choice([0.3, 0.6, 0.85])
    lines = ["HMMER3/f [3.4 | Aug 2023]", "NAME  T%d" % rng.randrange(10 ** 6), "LENG  %d" % M, "ALPH  amino", "RF    no",
             "MM    no", "CONS  yes", "CS    no", "MAP   yes", "DATE  x", "NSEQ  1", "EFFN  1.0", "CKSUM 1"]
    mu1, mu2, tau = rng.uniform(-11, -6), rng.uniform(-11, -6), rng.uniform(-6, -1)
    lines += ["STATS LOCAL MSV       %.4f  %.5f" % (mu1, rng.uniform(0.6, 0.8)),
              "STATS LOCAL VITERBI   %.4f  %.5f" % (mu2, rng.uniform(0.6, 0.8)),
              "STATS LOCAL FORWARD   %.4f  %.5f" % (tau, rng.uniform(0.6, 0.8)),
              "HMM          " + "     ".join(AA), "            m->m     m->i     m->d     i->m     i->i     d->m     d->d",
              "  COMPO   " + " ".join(nl(p) for p in compo)]
    ins = dirichlet(rng, 20, 5.0)
    lines.append("          " + " ".join(nl(p) for p in ins))
    mi, md = rng.uniform(0.01, 0.08), rng.uniform(0.01, 0.08)
    lines.append("          " + " ".join(nl(p) for p in [1 - mi - md, mi, md, 1 - 0.3, 0.3, 1 - 0.4, 0.4]))
    for k in range(1, M + 1):
        e = [(1 - sharp) / 19] * 20
        e[cons[k]] = sharp
        e = [0.6 * x + 0.4 * y for x, y in zip(e, dirichlet(rng, 20, 1.5))]
        s = sum(e); e = [x / s for x in e]
        lines.append("  %5d   " % k + " ".join(nl(p) for p in e) + "      %d %s - - -" % (k, AA[cons[k]]))
        lines.append("          " + " ".join(nl(p) for p in ins))
        if k < M:
            mi, md = rng.uniform(0.005, 0.1), rng.uniform(0.005, 0.1)
            im = rng.uniform(0.5, 0.9); dd = rng.uniform(0.1, 0.5)
            t = [1 - mi - md, mi, md, im, 1 - im, 1 - dd, dd]
        else:
            t = [1.0, 0, 0, 1.0, 0.0, 1.0, 0.0]
        lines.append("          " + " ".join(nl(p) for p in t))
    lines.append("//")
    return "\n".join(lines) + "\n", compo, cons


def gen_seq(rng, M, compo, cons, mat_text):
    kind = rng.choice(["bg", "dom", "dom", "bias", "dombias"])
    n = rng.randint(30, 160)
    if kind == "bg":
        return "".join(rng.choices(AA, weights=BG, k=n))
    if kind == "bias":
        f = dirichlet(rng, 20, 0.3)
        return "".join(rng.choices(AA, weights=f, k=n))
    dom = "".join(AA[cons[k]] if rng.random() < 0.7 else rng.choice(AA) for k in range(1, M + 1))
    flank = lambda m: "".join(rng.choices(AA, weights=BG, k=m))
    if kind == "dombias":
        f = dirichlet(rng, 20, 0.3)
        flank = lambda m: "".join(rng.choices(AA, weights=f, k=m))
    return flank(rng.randint(5, 60)) + dom + flank(rng.randint(5, 60))


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    hist = {}
    with open(out, "w") as f:
        for _ in range(n):
            M = rng.randint(4, 16)
            text, _compo, cons = gen_hmm(rng, M)
            _, mat, tr, compo, stats = parse(text)
            seq = gen_seq(rng, M, compo, cons, text)
            L = len(seq)
            o = rng.choice([
                {"on": True, "f1": 0.02, "f2": 1e-3, "f3": 1e-5, "bias": True},
                {"on": True, "f1": 0.02, "f2": 1e-3, "f3": 1e-5, "bias": True},
                {"on": True, "f1": 0.02, "f2": 1e-3, "f3": 1e-5, "bias": False},
                {"on": True, "f1": 0.3, "f2": 0.05, "f3": 1e-3, "bias": True},
                {"on": True, "f1": 1.0, "f2": 1e-4, "f3": 1e-2, "bias": True},
                {"on": False, "f1": 1.0, "f2": 1.0, "f3": 1.0, "bias": False},
            ])
            null = L * math.log(L / (L + 1)) + math.log(1 - L / (L + 1))
            msv = gmsv(mat, M, seq)
            vit = run_dp(mat, tr, M, seq, True)
            fwd = run_dp(mat, tr, M, seq, False)
            filt = filter_score(compo, M, seq)
            res = cascade(msv, lambda: vit, lambda: fwd, lambda: filt, null, stats, o)
            hist[res["stage"]] = hist.get(res["stage"], 0) + 1
            f.write(json.dumps({"hmm": text, "seq": seq, "opts": o, "msv": msv, "vit": vit, "fwd": fwd, "filter": filt,
                                "null": null, "res": res}) + "\n")
    print("stage histogram (0 = passed):", dict(sorted(hist.items())))


if __name__ == "__main__":
    main()
