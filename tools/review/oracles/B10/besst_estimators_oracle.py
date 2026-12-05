"""R2-WP7 (A19-16 a, b): BESST estimators — own transcription of the opened sources.

Sources opened (read, not executed as a package; GPL-3 code is transcribed here as an oracle only):
  * mathstats 0.2.6.5 sdist (files.pythonhosted.org) `mathstats/normaldist/truncatedskewed/param_est.py`:
      stddev_given_d / mean_given_d / a1..a3, b1..b3, g_d1..g_d3  (supplement of Sahlin et al. 2014 BMC Bioinformatics 15:281,
      "variance = b/g - (a/g)^2", integration limits x1..x4 clamped at mean + 5 sigma).
  * BESST 2.2.8 sdist `BESST/libmetrics.py`: AdjustInsertsizeDist (k = 1.5 * MaxObsDistr(n, 0.95)), the iterative outlier filter in
      get_metrics, getdistr (contig-length bias weights, median, windowed mode), log-normal decision
      (skew_adj > 0.5 and log(median) > log(mode); mu = log(median), sigma = sqrt(mu - log(mode))).
  * mathstats `normaldist/normal.py` MaxObsDistr (A&S 26.2.23 rational approximation of the normal quantile).
Independent check of (a): scipy.integrate.quad of the same piecewise-linear weight (max deviation printed).
Usage: python3 -I besst_estimators_oracle.py OUTDIR   -> besst_stddev_oracle.jsonl, besst_insert_oracle.jsonl
"""
import json, math, random, sys, warnings
from math import erf, exp, pi, sqrt
warnings.simplefilter('ignore')


# ---------------------------------------------------------------- (a) stddev_given_d, literal transcription
def erf_norm(x, mu, s): return erf((x - mu) / (sqrt(2.0) * s))
def e_norm_neg(x, mu, s): return exp(-(x - mu) ** 2 / (2 * s ** 2))
def e_norm_pos(x, mu, s): return exp((x - mu) ** 2 / (2 * s ** 2))
import decimal
def _dexp(v):
    try:
        return exp(v)
    except OverflowError:                       # as in the source: Decimal fallback, 60 digits
        decimal.getcontext().prec = 60
        return float(decimal.Decimal(v).exp())
def e_sq_norm_pos(x, mu, s): return _dexp((mu ** 2 + x ** 2) / (2 * s ** 2))
def e_sq_norm_neg(x, mu, s): return _dexp(-(mu ** 2 + x ** 2) / (2 * s ** 2))
def e_times_pos(x, mu, s): return _dexp((mu * x) / s ** 2)


def b1(x, mu, s, r, d, cmin, cmax):
    return (1 / 2.0) * s * e_sq_norm_neg(x, mu, s) * (sqrt(2 * pi) * e_sq_norm_pos(x, mu, s) * ((-mu ** 2 + -s ** 2) * (d + 2 * r - 1) + mu ** 3 + 3 * mu * s ** 2) * erf_norm(x, mu, s) - 2 * s * e_times_pos(x, mu, s) * (-mu * (d + 2 * r - 1) + x * (-d + mu - 2 * r + 1) + mu ** 2 + 2 * s ** 2 + x ** 2))
def b2(x, mu, s, r, d, cmin, cmax):
    return (1 / 2.0) * s * e_sq_norm_neg(x, mu, s) * (cmin - r + 1) * (sqrt(2 * pi) * (mu ** 2 + s ** 2) * e_sq_norm_pos(x, mu, s) * erf_norm(x, mu, s) - 2 * s * (mu + x) * e_times_pos(x, mu, s))
def b3(x, mu, s, r, d, cmin, cmax):
    return (1 / 2.0) * s * e_sq_norm_neg(x, mu, s) * (2 * s * e_times_pos(x, mu, s) * (-mu * (cmin + cmax + d + 1) - x * (cmin + cmax + d - mu + 1) + mu ** 2 + 2 * s ** 2 + x ** 2) - sqrt(2 * pi) * e_sq_norm_pos(x, mu, s) * erf_norm(x, mu, s) * (-mu ** 2 * (cmin + cmax + d + 1) - s ** 2 * (cmin + cmax + d + 1) + mu ** 3 + 3 * mu * s ** 2))
def a1(x, mu, s, r, d, cmin, cmax):
    return sqrt(pi / 2.0) * s * (-mu * (d + 2 * r - 1) + mu ** 2 + s ** 2) * erf_norm(x, mu, s) - s ** 2 * e_norm_neg(x, mu, s) * (-d + mu - 2 * r + x + 1)
def a2(x, mu, s, r, d, cmin, cmax):
    return (cmin - r + 1) * (sqrt(pi / 2.0) * mu * s * erf_norm(x, mu, s) - s ** 2 * e_norm_neg(x, mu, s))
def a3(x, mu, s, r, d, cmin, cmax):
    return s ** 2 * (-e_norm_neg(x, mu, s)) * (cmin + cmax + d - mu - x + 1) - sqrt(pi / 2.0) * s * erf_norm(x, mu, s) * (-mu * (cmin + cmax + d + 1) + mu ** 2 + s ** 2)
def g_d1(x, mu, s, r, d, cmin, cmax):
    return s ** 2 * (-e_norm_neg(x, mu, s)) - sqrt(pi / 2.0) * s * (d - mu + 2 * r - 1) * erf_norm(x, mu, s)
def g_d2(x, mu, s, r, d, cmin, cmax):
    return sqrt(pi / 2.0) * s * erf_norm(x, mu, s) * (cmin - r + 1)
def g_d3(x, mu, s, r, d, cmin, cmax):
    return sqrt(pi / 2.0) * s * (cmin + cmax + d - mu + 1) * erf_norm(x, mu, s) + s ** 2 * e_norm_neg(x, mu, s)


def besst_stddev_given_d(mean, sd, r, c1, c2, d):
    sd = float(sd); mean = float(mean)
    cmin, cmax = min(c1, c2), max(c1, c2)
    x1 = d + 2 * r - 1
    x2 = cmin + d + r if cmin + d + r < mean + 5 * sd else mean + 5 * sd
    x3 = cmax + d + r if cmax + d + r < mean + 5 * sd else mean + 5 * sd
    x4 = cmax + cmin + d + 1 if cmin + cmax + d + 1 < mean + 5 * sd else mean + 5 * sd
    args = (mean, sd, r, d, cmin, cmax)
    try:
        return _std(args, x1, x2, x3, x4, mean, sd)
    except (OverflowError, ZeroDivisionError):
        return float('nan')


def _std(args, x1, x2, x3, x4, mean, sd):
    b = b1(x2, *args) - b1(x1, *args) + b2(x3, *args) - b2(x2, *args) + b3(x4, *args) - b3(x3, *args)
    a = a1(x2, *args) - a1(x1, *args) + a2(x3, *args) - a2(x2, *args) + a3(x4, *args) - a3(x3, *args)
    g = g_d1(x2, *args) - g_d1(x1, *args) + g_d2(x3, *args) - g_d2(x2, *args) + g_d3(x4, *args) - g_d3(x3, *args)
    var = b / g - (a / g) ** 2
    if var < 0 or math.isnan(var): return 0.0
    return sqrt(var)


def quad_stddev(mean, sd, r, c1, c2, d):
    """Independent check: the same piecewise-linear weight integrated numerically (segment limits as BESST)."""
    from scipy import integrate
    cmin, cmax = min(c1, c2), max(c1, c2)
    lim = mean + 5 * sd
    x1 = d + 2 * r - 1; x2 = min(cmin + d + r, lim); x3 = min(cmax + d + r, lim); x4 = min(cmin + cmax + d + 1, lim)
    pdf = lambda t: exp(-((t - mean) / sd) ** 2 / 2) / (sd * sqrt(2 * pi))
    segs = [(x1, x2, lambda t: t - d - (2 * r - 1)), (x2, x3, lambda t: cmin - r + 1), (x3, x4, lambda t: cmin + cmax + 1 + d - t)]
    def mom(k):
        return sum(integrate.quad(lambda t: (t - mean) ** k * w(t) * pdf(t), lo, hi, epsabs=1e-12, epsrel=1e-12, limit=200)[0] for lo, hi, w in segs)
    g, m1, m2 = mom(0), mom(1), mom(2)
    return sqrt(max(m2 / g - (m1 / g) ** 2, 0.0))


def gen_std(rng):
    r = rng.choice([36, 50, 76, 100, 150])
    mu = rng.choice([200, 300, 500, 1000, 3000, 5000])
    s = mu * rng.choice([0.05, 0.1, 0.15, 0.2])
    c1 = rng.randint(max(int(2 * s) + 1, r + 1), 8000); c2 = rng.randint(max(int(2 * s) + 1, r + 1), 8000)
    d = rng.uniform(-min(c1, c2) / 2, max(10, mu + 2 * s - 2 * r))
    d = round(d, 3)
    if d + 2 * r - 1 > mu + 3 * s:           # lower integration limit beyond 3 sigma: no pair spans such a gap (degenerate, BESST returns garbage)
        d = round(mu + 3 * s - 2 * r, 3)
    if min(c1, c2) + max(c1, c2) + d + 1 < mu - 3 * s:   # support ends > 3 sigma below the mean: no mass, no pairs (degenerate)
        return None
    return dict(mu=mu, sd=s, r=r, c1=c1, c2=c2, d=d)


# ---------------------------------------------------------------- (b) insert size estimation, literal transcription of libmetrics
def max_obs_distr(n, prob):
    def rat(t):
        c = [2.515517, 0.802853, 0.010328]; dd = [1.432788, 0.189269, 0.001308]
        return t - ((c[2] * t + c[1]) * t + c[0]) / (((dd[2] * t + dd[1]) * t + dd[0]) * t + 1.0)
    def inv(p):
        return -rat(sqrt(-2.0 * math.log(p))) if p < 0.5 else rat(sqrt(-2.0 * math.log(1.0 - p)))
    p = 1 - prob ** (1 / float(n))
    return inv(1 - p)


def mean_sd(lst):
    n = float(len(lst)); m = sum(lst) / n
    return m, (sum(x ** 2 - 2 * x * m + m ** 2 for x in lst) / (n - 1)) ** 0.5


def besst_insert(ins, cont_lengths):
    n = float(len(ins))
    m, s = mean_sd(ins)
    extreme = True
    while extreme:
        k = 1.5 * max_obs_distr(len(ins), 0.95)
        f = [x for x in ins if x < m + k * s and x > m - k * s]
        extreme = len(ins) > len(f)
        m, s = mean_sd(f)
        ins = f
    m, s = mean_sd(ins)
    n = float(len(ins))
    skew = sum((x - m) ** 3 for x in ins) / n / s ** 3
    # getdistr
    def argmax(it): return max(enumerate(it), key=lambda x: x[1])[0]
    def sum_chunks(l, c):
        for i in range(0, len(l), c): yield sum(l[i:i + c])
    largest = [int(x) for x in sorted(sorted(cont_lengths, reverse=True)[:1000])]
    max_isize = int(max(ins))
    adj = [0] * int(max_isize + 1)
    cur_sum = sum(largest); cur_nr = len(largest)
    larger = [(cur_nr, cur_sum)]
    cur_small = largest[0]; cur_idx = 0
    upper = min(max_isize + 1, largest[-1])
    for isize in range(upper):
        if isize <= cur_small:
            larger.append((cur_nr, cur_sum))
        else:
            while isize > largest[cur_idx]:
                cur_idx += 1; cur_nr -= 1; cur_sum -= cur_small
            larger.append((cur_nr, cur_sum))
            cur_small = largest[cur_idx]
    for o in ins:
        obs = int(o)
        if obs > upper: continue
        nr, sm = larger[obs]
        adj[obs] += 1 / float(max(sm - (obs - 1) * nr, 10000))
    tot = float(sum(adj))
    cum = 0; cur = 0; half = tot / 2.0
    while cum <= half:
        cum += adj[cur]; cur += 1
    median = cur
    modes = []
    for ch in range(1, 102, 5):
        chunked = list(sum_chunks(adj, ch))
        modes.append(int((argmax(chunked) + 0.5) * ch))
    mode = sorted(modes)[int(len(modes) / 2)]
    mu = sum(i * f for i, f in enumerate(adj)) / tot
    sg = math.sqrt(sum((i - mu) ** 2 * f for i, f in enumerate(adj)) / tot)
    m3 = sum((i - mu) ** 3 * f for i, f in enumerate(adj)) / tot
    sk_adj = m3 / sg ** 3
    ln = False; lm = ls = 0.0
    if sk_adj > 0.5 and math.log(median) > math.log(mode):
        ln = True; lm = math.log(median); ls = math.sqrt(lm - math.log(mode))
    return dict(retained=len(ins), unadj_mean=m, unadj_sd=s, unadj_skew=skew, mean=mu, sd=sg, skew=sk_adj,
                median=median, mode=mode, lognormal=ln, ln_mu=lm, ln_sigma=ls)


def gen_ins(rng):
    kind = rng.choice(['normal', 'lognormal', 'contam'])
    n = rng.randint(60, 160)
    if kind == 'normal':
        mu = rng.choice([300, 500, 800, 2000, 3000]); sd = mu * rng.choice([0.05, 0.1, 0.15])
        ins = [max(50, int(rng.gauss(mu, sd))) for _ in range(n)]
    elif kind == 'lognormal':
        mu = rng.choice([5.7, 6.2, 6.9, 7.6]); sg = rng.choice([0.2, 0.35, 0.5])
        ins = [max(50, int(rng.lognormvariate(mu, sg))) for _ in range(n)]
    else:
        mu = rng.choice([500, 1500, 3000]); sd = mu * 0.1
        ins = [max(50, int(rng.gauss(mu, sd))) for _ in range(n)] + [int(rng.uniform(50, mu * 4)) for _ in range(rng.randint(1, 8))]
    nctg = rng.randint(5, 40)
    ctgs = [int(max(200, rng.lognormvariate(8.5, 1.2))) for _ in range(nctg)]
    if rng.random() < 0.5:
        ctgs += [max(ins) + rng.randint(1000, 50000) for _ in range(3)]   # long contigs: whole insert range usable
    return ins, ctgs


if __name__ == '__main__':
    out = sys.argv[1]
    rng = random.Random(20260704)
    worst = 0.0
    with open(out + '/besst_stddev_oracle.jsonl', 'w') as f:
        n_std = 0
        while n_std < 240:
            c = gen_std(rng)
            if c is None: continue
            n_std += 1
            c['besst'] = besst_stddev_given_d(c['mu'], c['sd'], c['r'], c['c1'], c['c2'], c['d'])
            q = quad_stddev(c['mu'], c['sd'], c['r'], c['c1'], c['c2'], c['d'])
            c['quad'] = q
            c['besst_ok'] = bool(q > 0 and abs(q - c['besst']) <= 1e-6 * q)
            if math.isnan(c['besst']): c['besst'] = -1.0
            worst = max(worst, abs(q - c['besst']) / q) if c['besst_ok'] else worst
            f.write(json.dumps(c) + '\n')
    print('stddev: max relative |quad - besst| (besst_ok cases) =', worst)
    rng = random.Random(77)
    cnt = 0; ln = 0
    with open(out + '/besst_insert_oracle.jsonl', 'w') as f:
        while cnt < 220:
            ins, ctgs = gen_ins(rng)
            try:
                e = besst_insert(ins, ctgs)
            except (ZeroDivisionError, ValueError, IndexError):
                continue
            ln += e['lognormal']
            f.write(json.dumps(dict(inserts=ins, contigs=ctgs, **e)) + '\n'); cnt += 1
    print('insert cases', cnt, 'lognormal', ln)
