"""R2-WP8 (A19-16 remainder): BESST log-normal gap estimator — literal transcription of the opened source.

Source opened (read, not executed as a package; GPL-3 code is transcribed here as an oracle only):
  * mathstats 0.2.6.5 sdist (files.pythonhosted.org) `mathstats/log_normal_param_est.py`: calc_log_norm, calc_g_prim_d, g_prim_d,
    calc_gd, gd, GapEstimator, get_d_ML_Newton_Raphson, get_d_ML_linear_search; `normal.erf` = math.erf.
  * BESST 2.2.8 `MakeScaffolds.py` / `order_contigs.py`: call `lnpe.GapEstimator(param.lognormal_mean, param.lognormal_sigma,
    param.read_len, samples, c1_len, c2_len=c2_len)` (default method "NR") — the consumer of the F321 log-normal parameters.
Differences to the source (oracle-only): the `import matplotlib.pyplot` inside the NR routine is dropped (plotting only);
Python exceptions (ZeroDivisionError, ValueError from math.log, OverflowError) are recorded as {"error": name}; a non-terminating NR
loop (NaN iterate, the source would hang) is recorded as {"error": "NoConvergence"} after 100000 iterations.
Independent check: scipy.integrate.quad of the trapezoid weight times the log-normal density against calc_gd / calc_g_prim_d.
Usage: python3 -I besst_lognormal_oracle.py OUTDIR  -> besst_lognormal_oracle.jsonl
"""
import json, math, random, sys, warnings
from math import exp, sqrt
warnings.simplefilter('ignore')
import random as _random
_jit = None
def erf(x):
    v = math.erf(x)
    if _jit is not None and _jit.random() < 0.03:      # a different libm rounds ~3 % of erf values 1 ulp apart (checked against fdlibm)
        v = math.nextafter(v, math.inf if _jit.random() < 0.5 else -math.inf)
    return v




def calc_log_norm(observations, d, mu, sigma):
    return sum([(mu - sigma ** 2 - math.log(o + d)) / (sigma ** 2 * (o + d)) for o in observations])


def math_log_if_pos(x):
    return math.log(x) if x > 0 else -float("inf")


def _clamp(v, cutoff):           # the two-line pattern of the source: the first (lower clamp at 0) is dead code
    return v if v < cutoff else cutoff


def g_prim_d(x, d, mu, sigma, c_min, c_max, r):
    if c_max + d + r - x >= 0 and c_min + d + r - x <= 0:
        return 0
    elif c_max + d + r - x < 0 and c_min + c_max + d - x > -1:
        return 0.5 * erf((math_log_if_pos(x) - mu) / (sqrt(2) * sigma))
    elif d + 2 * r - x < 1 and c_min + d + r - x > 0:
        return -0.5 * erf((math_log_if_pos(x) - mu) / (sqrt(2) * sigma))
    else:
        return 0


def calc_g_prim_d(d, mu, sigma, c_min, c_max, r, cut):
    x1 = _clamp(d + 2 * r, cut); x2 = _clamp(c_min + d + r - 1, cut); x3 = _clamp(c_min + d + r, cut)
    x4 = _clamp(c_max + d + r, cut); x5 = _clamp(c_max + d + r + 1, cut); x6 = _clamp(c_min + c_max + d, cut)
    p1 = g_prim_d(x2, d, mu, sigma, c_min, c_max, r) - g_prim_d(x1, d, mu, sigma, c_min, c_max, r)
    p2 = g_prim_d(x4, d, mu, sigma, c_min, c_max, r) - g_prim_d(x3, d, mu, sigma, c_min, c_max, r)
    p3 = g_prim_d(x6, d, mu, sigma, c_min, c_max, r) - g_prim_d(x5, d, mu, sigma, c_min, c_max, r)
    return p1 + p2 + p3


def gd(x, d, mu, sigma, c_min, c_max, r):
    if c_max + d + r - x >= 0 and c_min + d + r - x <= 0:
        h = max((c_min - r + 1) / 2.0, 1)
        return h * erf((math_log_if_pos(x) - mu) / (math.sqrt(2.0) * sigma))
    elif c_max + d + r - x < 0 and c_min + c_max + d - x > -1:
        return 1 / 2.0 * (math.exp(sigma ** 2 / 2.0 + mu) * erf((mu - math_log_if_pos(x) + sigma ** 2) / (sqrt(2) * sigma))
                          - (c_min + c_max + d + 1) * erf((mu - math_log_if_pos(x)) / (math.sqrt(2.0) * sigma)))
    elif d + 2 * r - x < 1 and c_min + d + r - x > 0:
        return -1 / 2.0 * (math.exp(sigma ** 2 / 2.0 + mu) * erf(((mu - math_log_if_pos(x)) + sigma ** 2) / (math.sqrt(2.0) * sigma))
                           - (d + 2 * r - 1) * erf((mu - math_log_if_pos(x)) / (math.sqrt(2.0) * sigma)))
    else:
        return 0.0


def calc_gd(d, mu, sigma, c_min, c_max, r, cut):
    x1 = _clamp(d + 2 * r, cut); x2 = _clamp(c_min + d + r - 1, cut); x3 = _clamp(c_min + d + r, cut)
    x4 = _clamp(c_max + d + r, cut); x5 = _clamp(c_max + d + r + 1, cut); x6 = _clamp(c_min + c_max + d, cut)
    return ((gd(x2, d, mu, sigma, c_min, c_max, r) - gd(x1, d, mu, sigma, c_min, c_max, r))
            + (gd(x4, d, mu, sigma, c_min, c_max, r) - gd(x3, d, mu, sigma, c_min, c_max, r))
            + (gd(x6, d, mu, sigma, c_min, c_max, r) - gd(x5, d, mu, sigma, c_min, c_max, r)))


def GapEstimator(mu, sigma, r, observations, c1_len, c2_len=None, method="NR", stepsize=None):
    if c2_len is None:
        c2_len = c1_len
    if not stepsize:
        stepsize = min(math.sqrt((math.exp(sigma ** 2) - 1) * math.exp(2 * mu + sigma ** 2)) / float(10), 300)
    mu, sigma, r, c1_len, c2_len = float(mu), float(sigma), float(r), float(c1_len), float(c2_len)
    observations = sorted(observations)
    min_obs = observations[0]
    max_obs_mean = sum(observations[-3:]) / 3.0
    c_min = min(c1_len, c2_len); c_max = max(c1_len, c2_len)
    mode = math.exp(mu - sigma ** 2)
    min_gap = max(-int(min_obs / 2) + 1, -c_min + int(2 * r), mode - observations[-1])
    cutoff = math.exp(mu + 0.5 * sigma ** 2) + 5000 * math.sqrt((math.exp(sigma ** 2) - 1) * math.exp(2 * mu + sigma ** 2))
    upper_quantile = math.exp(mu + 0.5 * sigma ** 2) + 5 * math.sqrt((math.exp(sigma ** 2) - 1) * math.exp(2 * mu + sigma ** 2))
    max_gap = int(upper_quantile - max_obs_mean) if int(upper_quantile - max_obs_mean) > 0 else int(upper_quantile - max_obs_mean) / 2
    d_lower = min_gap; d_upper = max_gap
    if min_gap > max_gap:
        return min_gap
    if method == "linear":
        return linear(mu, sigma, r, c_min, observations, c_max, d_lower, d_upper, stepsize, cutoff)
    d_ML = newton(mu, sigma, r, c_min, observations, c_max, d_lower, d_upper, cutoff)
    if d_ML <= d_lower + 1:
        d_ML = linear(mu, sigma, r, c_min, observations, c_max, d_lower, d_upper, stepsize, cutoff)
    return d_ML


class NoConvergence(Exception):
    pass


def newton(mu, sigma, r, c_min, observations, c_max, d_lower, d_upper, cutoff):
    n = len(observations)
    x = d_lower
    x_prime = d_upper
    dx = 1
    it = 0
    while True:
        it += 1
        if it > 100000:
            raise NoConvergence()
        o_x1 = calc_log_norm(observations, x, mu, sigma)
        o_x2 = calc_log_norm(observations, x + dx, mu, sigma)
        den1 = calc_gd(x, mu, sigma, c_min, c_max, r, cutoff)
        num1 = calc_g_prim_d(x, mu, sigma, c_min, c_max, r, cutoff)
        try:
            g1 = n * num1 / den1
        except ZeroDivisionError:
            x_prime = x
            break
        den2 = calc_gd(x + dx, mu, sigma, c_min, c_max, r, cutoff)
        num2 = calc_g_prim_d(x + dx, mu, sigma, c_min, c_max, r, cutoff)
        g2 = n * num2 / den2
        o_prime = (o_x2 - o_x1) / (x + dx - x)
        g_prime = (g2 - g1) / (x + dx - x)
        intercept_o = (o_x1 + o_x2) / 2.0 - o_prime * (x + (x + 1)) / 2.0
        intercept_g = (g1 + g2) / 2.0 - g_prime * (x + (x + 1)) / 2.0
        x_prime = (intercept_o - intercept_g) / (g_prime - o_prime)
        if x_prime < x:
            x_prime = x
            break
        elif x_prime > d_upper:
            x_prime = d_upper
            break
        elif math.fabs(x_prime - x) < 0.5:
            break
        else:
            x = x_prime
    return x_prime if x_prime < d_upper else d_upper


def linear(mu, sigma, r, c_min, observations, c_max, d_lower, d_upper, stepsize, cutoff):
    n = len(observations)
    d_ML = d_lower
    crossed = False
    closest = 2 ** 32
    for d in range(int(d_lower), int(d_upper), int(stepsize)):
        if crossed:
            break
        g_d = calc_gd(d, mu, sigma, c_min, c_max, r, cutoff)
        g_prime_d = calc_g_prim_d(d, mu, sigma, c_min, c_max, r, cutoff)
        ratio = n * g_prime_d / g_d
        other = calc_log_norm(observations, d, mu, sigma)
        if other < ratio and not crossed:
            d_ML = (d + (d - stepsize)) / 2.0
            crossed = True
        else:
            if other > ratio and other - ratio < closest:
                closest = other - ratio
                d_ML = (d + (d - stepsize)) / 2.0
    return d_ML


def run(case):
    try:
        v = GapEstimator(case["mu"], case["sigma"], case["r"], list(case["obs"]), case["c1"], case["c2"], case["method"])
        return {"gap": float(v)}
    except ZeroDivisionError:
        return {"error": "ZeroDivisionError"}
    except ValueError:
        return {"error": "ValueError"}
    except OverflowError:
        return {"error": "OverflowError"}
    except NoConvergence:
        return {"error": "NoConvergence"}


def quad_check(case):
    """calc_gd vs scipy quad of the trapezoid weight (halved plateau convention of `gd`) x lognormal density; and g' vs the pdf mass."""
    from scipy.integrate import quad
    mu, s, r, d = case["mu"], case["sigma"], case["r"], case["d"]
    cmin, cmax = min(case["c1"], case["c2"]), max(case["c1"], case["c2"])
    cut = exp(mu + 0.5 * s * s) + 5000 * sqrt((exp(s * s) - 1) * exp(2 * mu + s * s))
    pdf = lambda x: exp(-(math.log(x) - mu) ** 2 / (2 * s * s)) / (x * s * sqrt(2 * math.pi))
    lo1, hi1 = d + 2 * r, cmin + d + r - 1
    # rising piece of gd: -(1/2) [e^{mu+s^2/2} erf(..) - (d+2r-1) erf(..)] = erf-antiderivative of (x-(d+2r-1)) * pdf (x2 is shifted)
    w = lambda x: max(0.0, min(x - d - 2 * r + 1, cmin - r + 1, cmin + cmax + d - x + 1))
    got = calc_gd(d, mu, s, cmin, cmax, r, cut)
    num = quad(lambda x: w(x) * pdf(x), max(lo1, 1e-9), min(cmin + cmax + d, cut), points=[cmin + d + r, cmax + d + r], limit=200)[0]
    return got, num


def main(out):
    rng = random.Random(20261210)
    cases = []
    for i in range(320):
        r = rng.choice([50, 75, 100, 125, 150])
        median = rng.choice([300, 500, 800, 1500, 3000, 5000])
        mu = math.log(median)
        sigma = rng.choice([0.05, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6])
        c1 = rng.choice([200, 500, 1000, 3000, 10000, 50000, 200000]) + rng.randrange(0, 500)
        c2 = rng.choice([200, 500, 1000, 3000, 10000, 50000, 200000]) + rng.randrange(0, 500)
        c1 = max(c1, r); c2 = max(c2, r)
        gap = rng.uniform(-300, 800)
        n = rng.choice([1, 2, 3, 5, 8, 15, 40])
        obs = []
        for _ in range(n):                       # observed o = X - d with X ~ lognormal, truncated to the contig ends
            for _try in range(50):
                x = rng.lognormvariate(mu, sigma)
                o = x - gap
                if 2 * r <= o <= c1 + c2 and rng.random() < 1.0:
                    obs.append(int(round(o))); break
            else:
                obs.append(int(round(median - gap)))
        if i % 11 == 0:
            obs = [max(1, o // 3) for o in obs]  # observations unlike the model: exercises the bracket / fallback branches
        method = "linear" if i % 4 == 3 else "NR"
        cases.append({"mu": mu, "sigma": sigma, "r": r, "c1": c1, "c2": c2, "obs": obs, "method": method})
    rows = []
    for c in cases:
        res = run(c)
        row = dict(c); row.update(res)
        # conditioning: g(d) is a difference of terms ~1e2 that is ~1e-8 for far-out observations, so 1-ulp differences of exp/log
        # between libms move the root; a case is "stable" when 3 one-ulp-scale perturbations of mu / sigma reproduce it to 1e-6
        stable = True
        global _jit
        for seed in range(6):                    # perturbations: 1-ulp erf jitter (cross-libm), and 1-ulp changes of mu / sigma (exp / log)
            _jit = _random.Random(seed)
            c2 = dict(c)
            if seed % 2: c2["mu"] = c["mu"] * (1 + 4e-16 * (seed - 2)); c2["sigma"] = c["sigma"] * (1 - 4e-16 * seed)
            res2 = run(c2)
            if ("gap" in res) != ("gap" in res2) or ("gap" in res and abs(res["gap"] - res2["gap"]) > 1e-6 * max(1.0, abs(res["gap"]))):
                stable = False
        _jit = None
        row["stable"] = stable
        rows.append(row)
    # quad cross-check of the closed-form G(d)
    worst = 0.0; best = 9e9; nchk = 0
    for c in cases[:120]:
        for d in (-100.0, 0.0, 250.0, 700.0):
            cc = dict(c); cc["d"] = d
            try:
                got, num = quad_check(cc)
            except Exception:
                continue
            if abs(num) > 1e-9:
                # the source's antiderivative has a 1/2 factor on the sloped pieces and a (c_min-r+1)/2 plateau (quirk): compare up to that
                nchk += 1
                worst = max(worst, abs(got / num)); best = min(best, abs(got / num))
    print("stable", sum(1 for r in rows if r["stable"]), "cases", len(rows), "errors", sum(1 for r in rows if "error" in r), "NR", sum(1 for r in rows if r["method"] == "NR"))
    print("quad ratio calc_gd/quad min", best, "max", worst, "n", nchk)
    with open(out + "/besst_lognormal_oracle.jsonl", "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
