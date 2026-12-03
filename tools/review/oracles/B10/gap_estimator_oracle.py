"""R1-WP11 (A5-5): scaffold gap-size estimators.

(1) Huson, Reinert & Myers 2002 (J. ACM 49:603), sec. 2.1 / 2.2 (publications.mpi-cbg.de/Huson_2002_6349.pdf, opened):
      mate-edge length  l(e) := m - (l(Bi) - p1(f)) - p1(g)
      bundling: greedily pick a median-length mate-edge e of M, bundle every e' with |l(e') - l(e)| <= 3 sigma(e) with e,
      repeat on the rest; bundle: p = sum l(ei)/sigma(ei)^2, q = sum 1/sigma(ei)^2, l = p/q, sigma = 1/sqrt(q), w = sum w(ei).
(2) Sahlin, Street, Lundeberg & Arvestad 2012 (GapEst, Bioinformatics 28:2215) ML estimator. Model: the pair's outer
    insert X = o1 + o2 + d ~ N(mu, sigma^2); the observed o = o1 + o2 of a spanning pair has density
        f(o | d) = N(o + d; mu, sigma) * w(o) / G(d),   G(d) = integral w(o) N(o + d) do,
    w(o) = number of (o1, o2) with r <= o1 <= c1, r <= o2 <= c2: piecewise linear on [2r-1, c1+c2+1] with the break
    points c_min + r and c_max + r (read inside the contig).  Setting d logL / d d = 0 gives
        mu - mean(o) = d + sigma^2 G'(d) / G(d)     (the naive gap mu - mean(o) corrected for the truncation).
    GapEst searches d in [int(-c1-c2) + int(max(mu-2s, 2r)), int(mu+2s-2r)]; outside it the estimate is the bracket end
    (`ml` is None when the root lies outside; the C# result must then equal BESST's within its 0.1 bp bisection).
    `score_root` solves this with scipy.integrate.quad + brentq; `besst_ml` is a literal transcription of the authors'
    `mathstats/normaldist/truncatedskewed/param_est.py` (`funcDGeneral`, `CalcMLvaluesOfdGeneral`; BESST 2.2.8 sdist,
    GPL-3, read not executed): bisection on func_of_d(d) = d + A(d) sigma^2 > naive_gap with 0.1 bp accuracy.
Usage: python3 -I gap_estimator_oracle.py SEED N cases.json expected.json
"""
import json, math, random, sys, warnings
warnings.simplefilter('ignore')
from scipy import integrate, optimize
from math import erf, exp, pi


def w(o, r, c1, c2):
    cmin, cmax = min(c1, c2), max(c1, c2)
    a, b, c, e = 2 * r - 1, cmin + r, cmax + r, cmin + cmax + 1
    if o <= a or o >= e: return 0.0
    if o <= b: return o - a
    if o <= c: return b - a
    return e - o


def npdf(x, mu, s): return exp(-((x - mu) / s) ** 2 / 2) / (s * math.sqrt(2 * pi))


def G(d, mu, s, r, c1, c2):
    cmin, cmax = min(c1, c2), max(c1, c2)
    pts = [2 * r - 1, cmin + r, cmax + r, cmin + cmax + 1]
    return integrate.quad(lambda o: w(o, r, c1, c2) * npdf(o + d, mu, s), pts[0], pts[3], points=pts[1:3], epsabs=1e-13, epsrel=1e-13, limit=200)[0]


def dG(d, mu, s, r, c1, c2):
    cmin, cmax = min(c1, c2), max(c1, c2)
    pts = [2 * r - 1, cmin + r, cmax + r, cmin + cmax + 1]
    return integrate.quad(lambda o: w(o, r, c1, c2) * (-(o + d - mu) / s ** 2) * npdf(o + d, mu, s), pts[0], pts[3], points=pts[1:3], epsabs=1e-13, epsrel=1e-13, limit=200)[0]


def score_root(mu, s, r, c1, c2, mean_obs):
    """d logL/dd = -(mean_o + d - mu)/s^2 - G'(d)/G(d) with G'(d) = d/dd G = integral w(o) N'(o+d) do."""
    def sc(d):
        Gd = G(d, mu, s, r, c1, c2)
        dGd = dG(d, mu, s, r, c1, c2)          # integral w * N'(o+d)
        return -(mean_obs + d - mu) / s ** 2 - dGd / Gd
    # GapEst's search bracket: no pair can span a gap above mu + 2 sigma - 2r; lower end as in CalcMLvaluesOfdGeneral
    hi = int(mu + 2 * s - 2 * r); lo = int(-c1 - c2) + int(max(mu - 2 * s, 2 * r))
    return optimize.brentq(sc, lo, hi, xtol=1e-10, rtol=1e-13, maxiter=500)


def besst_ml(mean, sd, r, c1, naive_gap, c2):
    """Transcription of param_est.CalcMLvaluesOfdGeneral + funcDGeneral (c2Len given)."""
    def func_of_d(d):
        c_min, c_max = min(c1, c2), max(c1, c2)
        E = lambda x: erf(x)
        s2 = 2 ** 0.5 * float(sd)
        t1 = -0.5 * (E((c_min + c_max + d + 1 - mean) / s2) + E((d + 2 * r - 1 - mean) / s2))
        t2 = +0.5 * (E((d + c_max + r - mean) / s2) + E((d + c_min + r - mean) / s2))
        nominator = -(t1 + t2)
        term1 = (c_min - r + 1) / 2.0 * (E((c_max + d + r - mean) / s2) - E((c_min + d + r - mean) / s2))
        term2 = (c_min + c_max + d - mean + 1) / 2.0 * (E((c_min + c_max + d + 1 - mean) / s2) - E((c_max + r + d - mean) / s2))
        term3 = (d + 2 * r - mean - 1) / 2.0 * (E((d + 2 * r - 1 - mean) / s2) - E((c_min + d + r - mean) / s2))
        term4 = sd / ((2 * pi) ** 0.5) * (exp(-((c_min + c_max + d + 1 - mean) ** 2) / (float(2 * sd ** 2))) + exp(-((d + 2 * r - 1 - mean) ** 2) / (float(2 * sd ** 2))))
        term5 = -sd / ((2 * pi) ** 0.5) * (exp(-((c_max + r + d - mean) ** 2) / (float(2 * sd ** 2))) + exp(-((c_min + r + d - mean) ** 2) / (float(2 * sd ** 2))))
        denominator = term1 + term2 + term3 + term4 + term5
        try:
            A = nominator / denominator
        except ZeroDivisionError:
            A = 0.0000000001
        return d + A * sd ** 2
    d_upper = int(mean + 2 * sd - 2 * r)
    d_lower = int(-c1 - c2) + int(max(mean - 2 * sd, 2 * r))
    while d_upper - d_lower > 0.1:
        d = (d_upper + d_lower) / 2.0
        if func_of_d(d) > naive_gap: d_upper = d
        else: d_lower = d
    return (d_upper + d_lower) / 2.0


def huson_bundle(edges):
    """edges: list of (length, sigma, weight). Returns bundles (length, sigma, weight) in the order they are formed."""
    rest = list(edges); out = []
    while rest:
        order = sorted(range(len(rest)), key=lambda i: (rest[i][0], i))
        e = rest[order[(len(rest) - 1) // 2]]            # median-length edge (lower median for even counts)
        grp = [x for x in rest if abs(x[0] - e[0]) <= 3 * e[1]]
        rest = [x for x in rest if abs(x[0] - e[0]) > 3 * e[1]]
        p = sum(x[0] / x[1] ** 2 for x in grp); q = sum(1 / x[1] ** 2 for x in grp)
        out.append((p / q, 1 / math.sqrt(q), sum(x[2] for x in grp)))
    return out


def gen(rng):
    r = rng.choice([36, 50, 76, 100, 150])
    mu = rng.choice([200, 300, 500, 1000, 3000])
    s = mu * rng.choice([0.05, 0.1, 0.15])
    c1 = rng.randint(max(int(2 * s) + 1, r + 1), 6000); c2 = rng.randint(max(int(2 * s) + 1, r + 1), 6000)
    lo, hi = 2 * r + 1, min(c1 + c2, mu + 3 * s)
    mean_obs = rng.uniform(lo + 5, max(lo + 6, hi))
    return dict(mu=mu, sd=s, r=r, c1=c1, c2=c2, mean_obs=mean_obs)


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1])); n = int(sys.argv[2])
    cases = [gen(rng) for _ in range(n)]
    expd = []
    for c in cases:
        try:
            ml = score_root(c['mu'], c['sd'], c['r'], c['c1'], c['c2'], c['mean_obs'])
        except ValueError:
            ml = None
        b = besst_ml(c['mu'], c['sd'], c['r'], c['c1'], c['mu'] - c['mean_obs'], c['c2'])
        expd.append(dict(ml=ml, besst=b))
    json.dump(cases, open(sys.argv[3], 'w')); json.dump(expd, open(sys.argv[4], 'w'))
    ok = [(e['ml'], e['besst']) for e in expd if e['ml'] is not None]
    print(len(ok), 'cases with a root;', 'max |ml - besst| =', max(abs(a - b) for a, b in ok))
