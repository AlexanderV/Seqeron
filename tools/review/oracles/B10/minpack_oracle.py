"""R2-WP8 (A19-19 remainder): MINPACK port oracle for GenomeAssemblyAnalyzer.MinpackLeastSquares / FitGenomeScopeModel(Minpack).

Sources opened (cran/minpack.lm master src/, text fetched from raw.githubusercontent.com, read, not compiled): lmdif.f, lmder.f, fdjac2.f,
lmpar.f, qrfac.f, qrsolv.f, enorm.f, dpmpar.f, nls_lm.c, fcn_lmdif.c, fcn_lmder.c; R/nls.lm.R, R/nlsLM.R (control defaults; `jac = NULL` => lmdif).
Contents:
  * a second, numpy-based transcription of lmdif/lmder (`lm`) and of the nls_lm.c driver (in-place clamping of the trial point, iteration
    counter stop with info = -1) — this is what bounded cases are checked against;
  * the unbounded problems are cross-checked against scipy.optimize.leastsq (wraps MINPACK lmdif / lmder): x, |fvec|, info, nfev agree;
  * generates minpack_unbounded_oracle.jsonl (scipy results) and minpack_bounded_oracle.jsonl (transcription results).
Usage: python3 -I minpack_oracle.py OUTDIR
"""
import json, math, random, sys, warnings
import numpy as np
warnings.simplefilter('ignore')

EPSMCH = 2.22044604926e-16      # dpmpar(1) of minpack.lm
DWARF = 2.22507385852e-308      # dpmpar(2)
RDWARF, RGIANT = 3.834e-20, 1.304e19


def enorm(v):
    v = np.asarray(v, dtype=float)
    n = len(v)
    if n == 0:
        return 0.0
    a = np.abs(v)
    agiant = RGIANT / n
    if np.all(a == 0) or (np.all((a > RDWARF) | (a == 0)) and np.all(a < agiant)):
        return math.sqrt(float(np.dot(a, a)))
    s1 = s2 = s3 = x1max = x3max = 0.0                 # literal three-accumulator version for extreme magnitudes
    for xabs in a:
        if RDWARF < xabs < agiant:
            s2 += xabs ** 2
        elif xabs > RDWARF:
            if xabs > x1max:
                s1 = 1 + s1 * (x1max / xabs) ** 2; x1max = xabs
            else:
                s1 += (xabs / x1max) ** 2
        elif xabs > x3max:
            s3 = 1 + s3 * (x3max / xabs) ** 2; x3max = xabs
        elif xabs != 0:
            s3 += (xabs / x3max) ** 2
    if s1 != 0:
        return x1max * math.sqrt(s1 + (s2 / x1max) / x1max)
    if s2 != 0:
        if s2 >= x3max:
            return math.sqrt(s2 * (1 + (x3max / s2) * (x3max * s3)))
        return math.sqrt(x3max * ((s2 / x3max) + (x3max * s3)))
    return x3max * math.sqrt(s3)


def qrfac(a, pivot=True):
    m, n = a.shape
    ipvt = np.arange(n)
    acnorm = np.array([enorm(a[:, j]) for j in range(n)])
    rdiag = acnorm.copy(); wa = rdiag.copy()
    for j in range(min(m, n)):
        if pivot:
            kmax = j + int(np.argmax(rdiag[j:]))          # first maximum, as the strict '>' scan
            if kmax != j:
                a[:, [j, kmax]] = a[:, [kmax, j]]
                rdiag[kmax] = rdiag[j]; wa[kmax] = wa[j]
                ipvt[[j, kmax]] = ipvt[[kmax, j]]
        ajnorm = enorm(a[j:, j])
        if ajnorm != 0:
            if a[j, j] < 0: ajnorm = -ajnorm
            a[j:, j] /= ajnorm
            a[j, j] += 1.0
            for k in range(j + 1, n):
                s = float(np.dot(a[j:, j], a[j:, k]))
                t = s / a[j, j]
                a[j:, k] -= t * a[j:, j]
                if not pivot or rdiag[k] == 0: continue
                t = a[j, k] / rdiag[k]
                rdiag[k] = rdiag[k] * math.sqrt(max(0.0, 1.0 - t * t))
                if 0.05 * (rdiag[k] / wa[k]) ** 2 > EPSMCH: continue
                rdiag[k] = enorm(a[j + 1:, k]); wa[k] = rdiag[k]
        rdiag[j] = -ajnorm
    return ipvt, rdiag, acnorm


def qrsolv(r, ipvt, diag, qtb):
    n = r.shape[1]
    x = np.zeros(n); sdiag = np.zeros(n)
    for j in range(n):
        r[j:n, j] = r[j, j:n]
        x[j] = r[j, j]
    wa = qtb.copy()
    for j in range(n):
        l = ipvt[j]
        if diag[l] != 0:
            sdiag[j:] = 0.0
            sdiag[j] = diag[l]
            qtbpj = 0.0
            for k in range(j, n):
                if sdiag[k] == 0: continue
                if abs(r[k, k]) < abs(sdiag[k]):
                    cotan = r[k, k] / sdiag[k]
                    sn = 0.5 / math.sqrt(0.25 + 0.25 * cotan ** 2); cs = sn * cotan
                else:
                    tn = sdiag[k] / r[k, k]
                    cs = 0.5 / math.sqrt(0.25 + 0.25 * tn ** 2); sn = cs * tn
                r[k, k] = cs * r[k, k] + sn * sdiag[k]
                t = cs * wa[k] + sn * qtbpj
                qtbpj = -sn * wa[k] + cs * qtbpj
                wa[k] = t
                t_col = cs * r[k + 1:n, k] + sn * sdiag[k + 1:]
                sdiag[k + 1:] = -sn * r[k + 1:n, k] + cs * sdiag[k + 1:]
                r[k + 1:n, k] = t_col
        sdiag[j] = r[j, j]
        r[j, j] = x[j]
    nsing = n
    for j in range(n):
        if sdiag[j] == 0 and nsing == n: nsing = j
        if nsing < n: wa[j] = 0.0
    for j in range(nsing - 1, -1, -1):
        s = float(np.dot(r[j + 1:nsing, j], wa[j + 1:nsing]))
        wa[j] = (wa[j] - s) / sdiag[j]
    x_out = np.zeros(n)
    x_out[ipvt] = wa
    return x_out, sdiag


def lmpar(r, ipvt, diag, qtb, delta, par):
    n = r.shape[1]
    nsing = n
    wa1 = qtb.copy()
    for j in range(n):
        if r[j, j] == 0 and nsing == n: nsing = j
        if nsing < n: wa1[j] = 0.0
    for j in range(nsing - 1, -1, -1):
        wa1[j] = wa1[j] / r[j, j]
        t = wa1[j]
        wa1[:j] -= r[:j, j] * t
    x = np.zeros(n); x[ipvt] = wa1
    it = 0
    wa2 = diag * x
    dxnorm = enorm(wa2)
    fp = dxnorm - delta
    if fp <= 0.1 * delta:
        return x, 0.0
    parl = 0.0
    if nsing >= n:
        wa1 = diag[ipvt] * (wa2[ipvt] / dxnorm)
        for j in range(n):
            s = float(np.dot(r[:j, j], wa1[:j]))
            wa1[j] = (wa1[j] - s) / r[j, j]
        t = enorm(wa1)
        parl = ((fp / delta) / t) / t
    for j in range(n):
        s = float(np.dot(r[:j + 1, j], qtb[:j + 1]))
        wa1[j] = s / diag[ipvt[j]]
    gnorm = enorm(wa1)
    paru = gnorm / delta
    if paru == 0: paru = DWARF / min(delta, 0.1)
    par = max(par, parl); par = min(par, paru)
    if par == 0: par = gnorm / dxnorm
    while True:
        it += 1
        if par == 0: par = max(DWARF, 0.001 * paru)
        t = math.sqrt(par)
        x, sdiag = qrsolv(r, ipvt, t * diag, qtb)
        wa2 = diag * x
        dxnorm = enorm(wa2)
        temp = fp
        fp = dxnorm - delta
        if abs(fp) <= 0.1 * delta or (parl == 0 and fp <= temp and temp < 0) or it == 10:
            break
        wa1 = diag[ipvt] * (wa2[ipvt] / dxnorm)
        for j in range(n):
            wa1[j] = wa1[j] / sdiag[j]
            wa1[j + 1:] -= r[j + 1:n, j] * wa1[j]
        t = enorm(wa1)
        parc = ((fp / delta) / t) / t
        if fp > 0: parl = max(parl, par)
        if fp < 0: paru = min(paru, par)
        par = max(parl, par + parc)
    if it == 0: par = 0.0
    return x, par


class Driver:
    """nls_lm.c + fcn_lmdif.c / fcn_lmder.c: clamps in place, counts iterations at iflag = 0, info -1 at maxiter."""
    def __init__(self, fun, jac, lower, upper, maxiter):
        self.fun, self.jac, self.lo, self.hi, self.maxiter, self.niter = fun, jac, lower, upper, maxiter, 0

    def call(self, par, iflag):          # returns (fvec | fjac | None, iflag); par clamped in place
        if self.lo is not None: np.maximum(par, self.lo, out=par)
        if self.hi is not None: np.minimum(par, self.hi, out=par)
        out = None
        if iflag == 0:
            self.niter += 1
        elif iflag == 1 or (iflag == 2 and self.jac is None):
            out = np.asarray(self.fun(par.copy()), dtype=float)
        elif iflag == 2:
            out = np.asarray(self.jac(par.copy()), dtype=float)
        if self.niter == self.maxiter: iflag = -1
        return out, iflag


def lm(drv, x, ftol, xtol, gtol, maxfev, epsfcn, factor, analytic):
    n = len(x); nfev = 0; njev = 0; info = 0
    def finish(iflag):
        nonlocal info
        if iflag < 0: info = iflag
        drv.call(x, 0)
    fv, iflag = drv.call(x, 1)
    fvec = fv; nfev = 1
    if iflag < 0: finish(iflag); return x, fvec, info, nfev, njev
    m = len(fvec)
    fnorm = enorm(fvec); par = 0.0; it = 1; delta = 0.0; xnorm = 0.0; diag = np.zeros(n)
    while True:
        iflag = 2
        if analytic:
            fjac, iflag = drv.call(x, 2); fjac = fjac.copy(); njev += 1
        else:
            fjac = np.zeros((m, n)); eps = math.sqrt(max(epsfcn, EPSMCH))
            for j in range(n):
                temp = x[j]; h = eps * abs(temp)
                if h == 0: h = eps
                x[j] = temp + h
                wa, iflag = drv.call(x, iflag)
                if iflag < 0: break
                x[j] = temp
                fjac[:, j] = (wa - fvec) / h
            nfev += n
        if iflag < 0: finish(iflag); return x, fvec, info, nfev, njev
        _, iflag = drv.call(x, 0)
        if iflag < 0: finish(iflag); return x, fvec, info, nfev, njev
        ipvt, wa1, wa2 = qrfac(fjac, True)
        if it == 1:
            diag = np.where(wa2 == 0, 1.0, wa2)
            xnorm = enorm(diag * x); delta = factor * xnorm
            if delta == 0: delta = factor
        wa4 = fvec.copy(); qtf = np.zeros(n)
        for j in range(n):
            if fjac[j, j] != 0:
                s = float(np.dot(fjac[j:, j], wa4[j:]))
                t = -s / fjac[j, j]
                wa4[j:] += fjac[j:, j] * t
            fjac[j, j] = wa1[j]; qtf[j] = wa4[j]
        gnorm = 0.0
        if fnorm != 0:
            for j in range(n):
                l = ipvt[j]
                if wa2[l] != 0:
                    s = float(np.dot(fjac[:j + 1, j], qtf[:j + 1] / fnorm))
                    gnorm = max(gnorm, abs(s / wa2[l]))
        if gnorm <= gtol: info = 4
        if info != 0: break
        diag = np.maximum(diag, wa2)
        while True:
            wa1, par = lmpar(fjac, ipvt, diag, qtf, delta, par)
            wa1 = -wa1; wa2 = x + wa1; wa3 = diag * wa1
            pnorm = enorm(wa3)
            if it == 1: delta = min(delta, pnorm)
            wa4, iflag = drv.call(wa2, 1)
            nfev += 1
            if iflag < 0: finish(iflag); return x, fvec, info, nfev, njev
            fnorm1 = enorm(wa4)
            actred = -1.0
            if 0.1 * fnorm1 < fnorm: actred = 1.0 - (fnorm1 / fnorm) ** 2
            wa3 = np.zeros(n)
            for j in range(n):
                wa3[:j + 1] += fjac[:j + 1, j] * wa1[ipvt[j]]
            temp1 = enorm(wa3) / fnorm
            temp2 = (math.sqrt(par) * pnorm) / fnorm
            prered = temp1 ** 2 + temp2 ** 2 / 0.5
            dirder = -(temp1 ** 2 + temp2 ** 2)
            ratio = actred / prered if prered != 0 else 0.0
            if ratio <= 0.25:
                temp = 0.5 if actred >= 0 else 0.5 * dirder / (dirder + 0.5 * actred)
                if 0.1 * fnorm1 >= fnorm or temp < 0.1: temp = 0.1
                delta = temp * min(delta, pnorm / 0.1)
                par = par / temp
            elif not (par != 0 and ratio < 0.75):
                delta = pnorm / 0.5
                par = 0.5 * par
            if ratio >= 1.0e-4:
                x[:] = wa2
                wa2 = diag * x
                fvec = wa4.copy()
                xnorm = enorm(wa2); fnorm = fnorm1; it += 1
            if abs(actred) <= ftol and prered <= ftol and 0.5 * ratio <= 1: info = 1
            if delta <= xtol * xnorm: info = 2
            if abs(actred) <= ftol and prered <= ftol and 0.5 * ratio <= 1 and info == 2: info = 3
            if info != 0: finish(iflag); return x, fvec, info, nfev, njev
            if nfev >= maxfev: info = 5
            if abs(actred) <= EPSMCH and prered <= EPSMCH and 0.5 * ratio <= 1: info = 6
            if delta <= EPSMCH * xnorm: info = 7
            if gnorm <= EPSMCH: info = 8
            if info != 0: finish(iflag); return x, fvec, info, nfev, njev
            if ratio >= 1.0e-4: break
    finish(iflag)
    return x, fvec, info, nfev, njev


def nls_lm(fun, start, lower=None, upper=None, jac=None, ftol=1.4901161193847656e-8, ptol=1.4901161193847656e-8, gtol=0.0,
           epsfcn=0.0, factor=100.0, maxfev=0, maxiter=50):
    n = len(start)
    if maxfev <= 0: maxfev = 100 * (n + 1)
    drv = Driver(fun, jac, None if lower is None else np.asarray(lower, float), None if upper is None else np.asarray(upper, float),
                 min(maxiter, 1024))
    x = np.array(start, dtype=float)
    x, fvec, info, nfev, njev = lm(drv, x, ftol, ptol, gtol, maxfev, epsfcn, factor, jac is not None)
    return x, fvec, info, nfev, njev


# ---------------------------------------------------------------- problem families (residual and analytic Jacobian)
def make(kind, c):
    t = np.array(c.get('t', []), float); y = np.array(c.get('y', []), float)
    if kind == 'exp':      # a exp(-b t) + c0 - y
        f = lambda q: q[0] * np.exp(-q[1] * t) + q[2] - y
        j = lambda q: np.column_stack([np.exp(-q[1] * t), -q[0] * t * np.exp(-q[1] * t), np.ones_like(t)])
    elif kind == 'gauss':  # a exp(-(t-b)^2/(2 c^2)) - y
        def f(q): return q[0] * np.exp(-(t - q[1]) ** 2 / (2 * q[2] ** 2)) - y
        def j(q):
            e = np.exp(-(t - q[1]) ** 2 / (2 * q[2] ** 2))
            return np.column_stack([e, q[0] * e * (t - q[1]) / q[2] ** 2, q[0] * e * (t - q[1]) ** 2 / q[2] ** 3])
    elif kind == 'logistic':  # a / (1 + exp(-b (t - c))) - y
        def f(q): return q[0] / (1 + np.exp(-q[1] * (t - q[2]))) - y
        def j(q):
            e = np.exp(-q[1] * (t - q[2])); s = 1 + e
            return np.column_stack([1 / s, q[0] * (t - q[2]) * e / s ** 2, -q[0] * q[1] * e / s ** 2])
    elif kind == 'rosen':
        f = lambda q: np.array([10 * (q[1] - q[0] ** 2), 1 - q[0]])
        j = lambda q: np.array([[-20 * q[0], 10.0], [-1.0, 0.0]])
    elif kind == 'powell':
        f = lambda q: np.array([q[0] + 10 * q[1], math.sqrt(5) * (q[2] - q[3]), (q[1] - 2 * q[2]) ** 2, math.sqrt(10) * (q[0] - q[3]) ** 2])
        j = lambda q: np.array([[1, 10, 0, 0], [0, 0, math.sqrt(5), -math.sqrt(5)], [0, 2 * (q[1] - 2 * q[2]), -4 * (q[1] - 2 * q[2]), 0],
                                [2 * math.sqrt(10) * (q[0] - q[3]), 0, 0, -2 * math.sqrt(10) * (q[0] - q[3])]])
    elif kind == 'poly':   # sum_j q_j t^j - y
        deg = len(c['x0'])
        f = lambda q: sum(q[i] * t ** i for i in range(deg)) - y
        j = lambda q: np.column_stack([t ** i for i in range(deg)])
    else:
        raise ValueError(kind)
    return f, j


def gen_cases(rng):
    cases = []
    def ts(n, a, b): return [round(a + (b - a) * i / (n - 1), 6) for i in range(n)]
    for i in range(30):
        n = rng.randint(8, 30); t = ts(n, 0, rng.uniform(2, 8)); a, b, c0 = rng.uniform(1, 6), rng.uniform(0.2, 2), rng.uniform(-1, 1)
        y = [round(a * math.exp(-b * x) + c0 + rng.gauss(0, 0.03), 6) for x in t]
        cases.append(dict(kind='exp', t=t, y=y, x0=[rng.uniform(0.5, 8), rng.uniform(0.05, 3), rng.uniform(-2, 2)]))
    for i in range(30):
        n = rng.randint(12, 40); t = ts(n, -5, 5); a, b, c0 = rng.uniform(1, 5), rng.uniform(-1.5, 1.5), rng.uniform(0.6, 1.8)
        y = [round(a * math.exp(-(x - b) ** 2 / (2 * c0 ** 2)) + rng.gauss(0, 0.02), 6) for x in t]
        cases.append(dict(kind='gauss', t=t, y=y, x0=[a * rng.uniform(0.6, 1.4), b + rng.uniform(-1, 1), c0 * rng.uniform(0.6, 1.5)]))
    for i in range(25):
        n = rng.randint(10, 30); t = ts(n, 0, 10); a, b, c0 = rng.uniform(1, 4), rng.uniform(0.5, 2), rng.uniform(3, 7)
        y = [round(a / (1 + math.exp(-b * (x - c0))) + rng.gauss(0, 0.02), 6) for x in t]
        cases.append(dict(kind='logistic', t=t, y=y, x0=[a * rng.uniform(0.6, 1.5), b * rng.uniform(0.5, 1.8), c0 + rng.uniform(-1.5, 1.5)]))
    for i in range(20):
        cases.append(dict(kind='rosen', x0=[rng.uniform(-2, 2), rng.uniform(-2, 2)]))
    for i in range(15):
        cases.append(dict(kind='powell', x0=[rng.uniform(-3, 3) for _ in range(4)]))
    for i in range(20):
        deg = rng.randint(2, 4); n = rng.randint(deg + 2, 20); t = ts(n, -1, 2); co = [rng.uniform(-2, 2) for _ in range(deg)]
        y = [round(sum(co[k] * x ** k for k in range(deg)) + rng.gauss(0, 0.05), 6) for x in t]
        cases.append(dict(kind='poly', t=t, y=y, x0=[rng.uniform(-3, 3) for _ in range(deg)]))
    return cases


def main(out):
    from scipy.optimize import leastsq
    rng = random.Random(20261212)
    cases = gen_cases(rng)
    worst_x = 0.0; mism = 0
    with open(out + '/minpack_unbounded_oracle.jsonl', 'w') as fu, open(out + '/minpack_bounded_oracle.jsonl', 'w') as fb:
        for idx, c in enumerate(cases):
            f, jf = make(c['kind'], c)
            for analytic in (False, True):
                if analytic and idx % 2: continue
                if not analytic and idx % 2 == 0 and idx % 4 == 0: continue
                x0 = np.array(c['x0'], float)
                kw = dict(ftol=1.4901161193847656e-8, xtol=1.4901161193847656e-8, gtol=0.0, maxfev=100 * (len(x0) + 1), factor=100.0)
                if analytic: kw['Dfun'] = jf
                else: kw['epsfcn'] = EPSMCH
                sx, cov, info_d, msg, ier = leastsq(f, x0, full_output=True, **kw)
                px, pf, pinfo, pnfev, pnjev = nls_lm(f, x0, jac=jf if analytic else None, maxiter=10 ** 9)
                same = (ier == pinfo and info_d['nfev'] == pnfev)
                # conditioning: the (info, nfev) outcome must survive a 1e-12 relative perturbation of the start (termination tests sit at ~1e-8)
                for pert in (1 + 1e-12, 1 - 1e-12):
                    _, _, qi, qn, _ = nls_lm(f, x0 * pert, jac=jf if analytic else None, maxiter=10 ** 9)
                    same = same and (qi == pinfo and qn == pnfev)
                dx = float(np.max(np.abs(sx - px) / np.maximum(1, np.abs(sx))))
                worst_x = max(worst_x, dx)
                if not same: mism += 1
                row = dict(c); row.update(analytic=analytic, x=[float(v) for v in sx], fnorm=float(np.linalg.norm(info_d['fvec'])),
                                          info=int(ier), nfev=int(info_d['nfev']), njev=int(info_d.get('njev', 0) if analytic else 0),
                                          port_matches_scipy=bool(same))   # = port equals scipy AND the outcome is insensitive to a 1e-12 start perturbation
                fu.write(json.dumps(row) + '\n')
            # bounded (transcription of nls_lm.c clamping), lmdif and lmder
            for analytic in (False, True):
                if analytic and idx % 3: continue
                x0 = np.array(c['x0'], float)
                lo = [-math.inf] * len(x0); hi = [math.inf] * len(x0)
                for k in range(len(x0)):
                    if rng.random() < 0.7:
                        lo[k] = x0[k] - rng.uniform(0.2, 3.0) if rng.random() < 0.5 else -math.inf
                        hi[k] = x0[k] + rng.uniform(0.2, 3.0) if rng.random() < 0.5 else math.inf
                if c['kind'] in ('gauss',): lo[2] = max(lo[2], 0.05)
                if c['kind'] == 'exp': lo[1] = max(lo[1], 0.0)
                maxiter = rng.choice([3, 5, 10, 50, 200])
                fc = rng.choice([100.0, 0.1])
                bx, bf, binfo, bnfev, bnjev = nls_lm(f, x0, lo, hi, jac=jf if analytic else None, factor=fc, maxiter=maxiter)
                bstable = True
                for pert in (1 + 1e-12, 1 - 1e-12):
                    _, _, qi, qn, _ = nls_lm(f, x0 * pert, lo, hi, jac=jf if analytic else None, factor=fc, maxiter=maxiter)
                    bstable = bstable and (qi == binfo and qn == bnfev)
                row = dict(c); row.update(analytic=analytic, lower=[None if math.isinf(v) else v for v in lo], upper=[None if math.isinf(v) else v for v in hi],
                                          maxiter=maxiter, factor=fc, stable=bool(bstable), x=[float(v) for v in bx], fnorm=float(np.linalg.norm(bf)), info=int(binfo), nfev=int(bnfev),
                                          njev=int(bnjev))
                fb.write(json.dumps(row) + '\n')
    print('cases', len(cases), 'port vs scipy: max rel dx', worst_x, 'info/nfev mismatches', mism)


if __name__ == '__main__':
    main(sys.argv[1])
