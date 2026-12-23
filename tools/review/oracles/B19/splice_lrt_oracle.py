"""Independent check of TestDifferentialSplicingByLikelihoodRatio (TRANS-SPLICE-001): the model of Shen et al. 2014 (PNAS
111:E5593, Eq. 3 and 4) written directly with scipy from the paper. No rMATS code was read or run (non-commercial licence).

  splice_lrt_oracle.py cases OUT [N] [SEED]    N random unpaired events, tab-separated counts
  splice_lrt_oracle.py unpaired CASES OUT      free and restricted maxima by nested one-dimensional searches on scipy.integrate.quad
  splice_lrt_oracle.py paired CASES OUT        the same events as pairs: Nelder-Mead on a fixed 2-D grid sum, many starts

Case columns: id, I1, S1, I2, S2 (comma lists), inclusion length, skipping length, threshold.
The 2-D grid step of 0.1 is too coarse for narrow peaks (case e13 of the default set: 4e-4 in the statistic, gone at 0.04).
Output columns: id, psi1, psi2, log-likelihood ratio statistic, p. splice_lrt_oracle.R checks the free maxima with lme4.
"""
import math
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import integrate, optimize, stats
from scipy.special import expit, log_expit, logit

SD_LIMIT, MEAN_LIMIT = 25.0, 30.0


def binomial(x, i, s, offset):
    return i * log_expit(x + offset) + s * log_expit(-x - offset)


def marginal(mean, sd, i, s, offset):
    """ln of the integral of the binomial likelihood over logit(psi) ~ N(mean, sd)."""
    if sd < 1e-9:
        return binomial(mean, i, s, offset)
    f = lambda u: binomial(mean + sd * u, i, s, offset) - u * u / 2
    top = optimize.minimize_scalar(lambda u: -f(u), bracket=(-1, 1), tol=1e-10).x
    curvature = 1 + sd * sd * (i + s) * expit(mean + sd * top + offset) * expit(-mean - sd * top - offset)
    w, peak = 1 / math.sqrt(curvature), f(top)
    edges = [top - 40, top - 10, top - 10 * w, top - 3 * w, top, top + 3 * w, top + 10 * w, top + 10, top + 40]
    edges = sorted(set(edges))
    total = sum(integrate.quad(lambda u: math.exp(f(u) - peak), a, b, epsabs=1e-13, epsrel=1e-11, limit=200)[0]
                for a, b in zip(edges, edges[1:]))
    return peak + math.log(total / math.sqrt(2 * math.pi))


class Group:
    """Profile log-likelihood of one condition in its mean, the standard deviation maximised out."""

    def __init__(self, inclusion, skipping, offset):
        self.data = [(i, s) for i, s in zip(inclusion, skipping) if i + s > 0]
        self.offset = offset
        self.cache = {}

    def at(self, mean, sd):
        return sum(marginal(mean, sd, i, s, self.offset) for i, s in self.data)

    def profile(self, mean):
        if len(self.data) < 2:
            return self.at(mean, 0)
        if mean not in self.cache:
            grid = [0, 0.03, 0.1, 0.2, 0.4, 0.8, 1.5, 3, 6, 12, SD_LIMIT]
            values = [self.at(mean, sd) for sd in grid]
            k = int(np.argmax(values))
            low, high = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
            fit = optimize.minimize_scalar(lambda sd: -self.at(mean, sd), bounds=(low, high), method="bounded",
                                           options={"xatol": 1e-6})
            self.cache[mean] = max(values[k], -fit.fun)
        return self.cache[mean]

    def span(self):
        x = [math.log((i + 0.5) / (s + 0.5)) - self.offset for i, s in self.data]
        return min(x) - 1.5, max(x) + 1.5


def search(function, low, high, points=21):
    """Global maximum of a one-dimensional function: grid, then bounded refinement around the best points."""
    grid = np.linspace(low, high, points)
    values = [function(x) for x in grid]
    best = (max(values), grid[int(np.argmax(values))])
    for k in np.argsort(values)[-2:]:
        fit = optimize.minimize_scalar(lambda x: -function(x), method="bounded", options={"xatol": 1e-7},
                                       bounds=(grid[max(k - 1, 0)], grid[min(k + 1, points - 1)]))
        best = max(best, (-fit.fun, fit.x))
    return best


def test_unpaired(case):
    name, i1, s1, i2, s2, li, ls, c = case
    offset = math.log(li / ls)
    g1, g2 = Group(i1, s1, offset), Group(i2, s2, offset)
    (v1, m1), (v2, m2) = (search(g.profile, *g.span()) for g in (g1, g2))
    psi1, psi2 = expit(m1), expit(m2)
    if abs(psi1 - psi2) <= c:
        return name, psi1, psi2, 0.0, 1.0
    spans = (*g1.span(), *g2.span())
    low, high = min(spans), max(spans)
    if c == 0:
        null = search(lambda m: g1.profile(m) + g2.profile(m), low, high)[0]
    else:
        # psi of the lower condition in (0, 1 - c); both orders
        def along(sign):
            def f(t):
                p = (1 - c) * expit(t)
                a, b = logit(p), math.log((c + (1 - c) * expit(t)) / ((1 - c) * expit(-t)))
                return g1.profile(a) + g2.profile(b) if sign > 0 else g1.profile(b) + g2.profile(a)
            return f
        null = max(search(along(sign), low - 1, high + 1)[0] for sign in (1, -1))
    ratio = 2 * (v1 + v2 - null)
    return name, psi1, psi2, ratio, stats.chi2.sf(ratio, 1)


U = np.arange(-8, 8.0001, 0.1)
WEIGHT = -U * U / 2 + math.log(0.1 / math.sqrt(2 * math.pi))


def paired_loglik(m1, m2, a, b, d, pairs, offset):
    """Sum over a fixed grid of two independent standard normal variables."""
    x1, x2 = m1 + a * U, m2 + b * U[:, None] + d * U[None, :]
    total = 0.0
    for i1, s1, i2, s2 in pairs:
        g = (binomial(x1, i1, s1, offset) + WEIGHT)[:, None] + binomial(x2, i2, s2, offset) + WEIGHT[None, :]
        top = g.max()
        total += top + math.log(np.exp(g - top).sum())
    return total


def test_paired(case):
    name, i1, s1, i2, s2, li, ls, c = case
    offset = math.log(li / ls)
    pairs = [p for p in zip(i1, s1, i2, s2) if sum(p)]
    rough = lambda i, s: np.array([math.log((x + 0.5) / (y + 0.5)) - offset for x, y in zip(i, s)])
    x1, x2 = rough(i1, s1), rough(i2, s2)

    def maximise(function, starts):
        best = (-math.inf, None)
        for start in starts:
            x = np.array(start, float)
            for _ in range(4):
                fit = optimize.minimize(lambda v: -function(v), x, method="Nelder-Mead",
                                        options={"xatol": 1e-6, "fatol": 1e-9, "maxiter": 3000, "maxfev": 3000})
                moved, x = np.abs(fit.x - x).max(), fit.x
                if moved < 1e-4:
                    break
            best = max(best, (-fit.fun, tuple(x)))
        return best

    scales = [(0.3, 0.05, 0.3), (0.3, 0.3, 0.1), (1.0, 0.5, 1.0), (0.3, -0.3, 0.1)]
    value, free = maximise(lambda v: paired_loglik(*v, pairs, offset), [(x1.mean(), x2.mean(), *s) for s in scales])
    psi1, psi2 = expit(free[0]), expit(free[1])
    if abs(psi1 - psi2) <= c:
        return name, psi1, psi2, 0.0, 1.0

    def restricted(sign):
        def f(v):
            t = v[0]
            low, high = logit((1 - c) * expit(t)), math.log((c + (1 - c) * expit(t)) / ((1 - c) * expit(-t)))
            return paired_loglik(*((low, high) if sign > 0 else (high, low)), *v[1:], pairs, offset)
        return f

    sign = 1 if psi2 > psi1 else -1
    middle = (free[0] + free[1]) / 2
    wide = abs(free[0] - free[1])
    null = maximise(restricted(sign), [(middle, *free[2:]), (free[0], free[2], free[3], abs(free[4]) + wide),
                                       (free[1], abs(free[2]) + wide, free[3], free[4])])[0]
    ratio = max(0.0, 2 * (value - null))
    return name, psi1, psi2, ratio, stats.chi2.sf(ratio, 1)


def write_cases(path, count, seed):
    rng = np.random.default_rng(seed)
    with open(path, "w") as out:
        for k in range(count):
            n = int(rng.choice([2, 3, 3, 4, 6]))
            li, ls = (float(v) for v in rng.integers(50, 300, 2))
            center = rng.normal(0, 1.2)
            means = center, center + rng.choice([0, 0.5, 1.5]) * rng.choice([-1, 1])
            sd = rng.choice([0, 0.1, 0.3, 0.8])
            depth = rng.choice([10, 40, 150])
            columns = []
            for mean in means:
                total = rng.poisson(depth, n)
                inclusion = rng.binomial(total, expit(rng.normal(mean, sd, n) + math.log(li / ls)))
                columns += [inclusion, total - inclusion]
            c = float(rng.choice([0, 0.05, 0.1]))
            out.write("\t".join([f"e{k}", *(",".join(map(str, v)) for v in columns), str(li), str(ls), str(c)]) + "\n")


def read_cases(path):
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        yield (f[0], *([int(v) for v in x.split(",")] for x in f[1:5]), *map(float, f[5:8]))


if __name__ == "__main__":
    if sys.argv[1] == "cases":
        write_cases(sys.argv[2], *(int(v) for v in (sys.argv[3:] + ["200", "31"][len(sys.argv) - 3:])))
    else:
        with ProcessPoolExecutor() as pool, open(sys.argv[3], "w") as out:
            for row in pool.map({"unpaired": test_unpaired, "paired": test_paired}[sys.argv[1]], read_cases(sys.argv[2])):
                out.write("\t".join([row[0], *(repr(float(v)) for v in row[1:])]) + "\n")
                out.flush()
