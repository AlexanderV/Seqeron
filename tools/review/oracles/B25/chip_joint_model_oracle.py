"""ONCO-CHIP-001 oracle: joint cfDNA-WBC posterior P(AF_cf >= k*AF_wbc), US 11,961,589 B2 section VI.

Independent of the C# code: the patent's double integral with scipy adaptive quadrature over
f(AF) ~ sum_i Poisson(i; AF*depth) * NB(AD-i; size r, mean m*depth), uniform priors on [0, 1]. For zero noise and
negligible truncation also the closed form I_{Dw/(Dw+k*Dc)}(ADw+1, ADc+1) (ratio of two gamma variables).
usage: python3 chip_joint_model_oracle.py
"""
import numpy as np
from scipy import integrate, special, stats


def pdf(ad, depth, m, r):
    i = np.arange(ad + 1)
    if m == 0:
        w = (i == ad).astype(float)
    elif np.isinf(r):
        w = stats.poisson.pmf(ad - i, m * depth)
    else:
        w = stats.nbinom.pmf(ad - i, r, r / (r + m * depth))
    keep = w > 0
    i, w = i[keep], w[keep]
    return lambda x: float(np.sum(w * stats.poisson.pmf(i, x * depth)))


def quad(f, a, b, pts):
    pts = sorted({a, b, *[p for p in pts if a < p < b]})
    return sum(integrate.quad(f, lo, hi, epsabs=0, epsrel=1e-11, limit=400)[0] for lo, hi in zip(pts, pts[1:]))


def grid(ad, depth):
    c, s = (ad + 1) / max(depth, 1), np.sqrt(ad + 1) / max(depth, 1)
    return [c + z * s for z in (-12, -8, -5, -3, -1.5, 0, 1.5, 3, 5, 8, 12, 20, 40)]


def posterior(adc, dc, adw, dw, k0=1.9, mc=0, rc=np.inf, mw=0, rw=np.inf):
    af = adw / dw if dw else 0
    k = 3.0 if af >= 1 / 3 else k0 + (3 - k0) * af * 3
    fc, fw = pdf(adc, dc, mc, rc), pdf(adw, dw, mw, rw)
    gc, gw = grid(adc, dc), grid(adw, dw)
    nc, nw = quad(fc, 0, 1, gc), quad(fw, 0, 1, gw)
    # outer over the cfDNA frequency (the C# code integrates over the WBC frequency)
    cdfw = lambda y: quad(fw, 0, y, gw) if y > 0 else 0.0
    p = quad(lambda x: fc(x) * cdfw(min(1, x / k)), 0, 1, gc + [k * g for g in gw]) / nc / nw
    closed = special.betainc(adw + 1, adc + 1, dw / (dw + k * dc)) if dw and mc == mw == 0 else float("nan")
    return p, closed


if __name__ == "__main__":
    cases = [
        dict(adc=250, dc=5000, adw=240, dw=5000), dict(adc=250, dc=5000, adw=100, dw=5000),
        dict(adc=250, dc=5000, adw=1, dw=5000), dict(adc=5, dc=3000, adw=0, dw=3000),
        dict(adc=5, dc=3000, adw=0, dw=800), dict(adc=20, dc=4000, adw=6, dw=4000),
        dict(adc=20, dc=4000, adw=6, dw=4000, k0=1.7), dict(adc=1, dc=300, adw=0, dw=0),
        dict(adc=30, dc=50, adw=2, dw=20), dict(adc=50, dc=2000, adw=0, dw=20),
        dict(adc=12, dc=4000, adw=2, dw=3500, mc=5e-4, rc=2.5, mw=2e-4, rw=1.5),
        dict(adc=12, dc=4000, adw=2, dw=3500, mc=5e-4, mw=2e-4),
    ]
    for c in cases:
        p, closed = posterior(**c)
        print(c, "%.12f" % p, "closed %.12f" % closed)
