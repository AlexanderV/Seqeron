"""ONCO-IMMUNE-001 oracle: scipy.optimize.nnls (Lawson-Hanson, the algorithm of ImmuneAnalyzer.SolveNnls) on random systems.

Writes N systems (a mix of well-conditioned, noisy, rank-deficient, wide, ill-conditioned and all-negative right-hand sides)
with the scipy solution and residual norm, as text:
    SYSTEM <id> <kind> <m> <n>
    A  (m lines of n numbers, 17 significant digits)
    B  (one line)
    X  (scipy solution, one line)
    RNORM <scipy residual norm>
usage: python3 nnls_systems.py OUT.txt [N=240] [seed=20260923]
"""
import sys

import numpy as np
from scipy.optimize import nnls


def make(rng, kind):
    if kind == "full":            # tall, full rank, planted non-negative solution with exact zeros
        m, n = int(rng.integers(12, 60)), int(rng.integers(2, 11))
        a = rng.random((m, n)) * 10
        x = rng.random(n) * (rng.random(n) > 0.35)
        return a, a @ x
    if kind == "noisy":           # tall, noisy right-hand side
        m, n = int(rng.integers(20, 80)), int(rng.integers(3, 15))
        a = np.abs(rng.standard_normal((m, n))) * 5 + 0.1
        x = rng.random(n)
        return a, a @ x + rng.standard_normal(m) * 0.5
    if kind == "signed":          # signed design: the unconstrained solution has negative entries
        m, n = int(rng.integers(10, 40)), int(rng.integers(2, 9))
        a = rng.standard_normal((m, n))
        return a, rng.standard_normal(m)
    if kind == "rankdef":         # duplicated and zero columns
        m, n = int(rng.integers(10, 40)), int(rng.integers(4, 10))
        a = rng.random((m, n)) * 4
        a[:, 1] = a[:, 0]
        a[:, n - 1] = 0.0
        return a, a @ rng.random(n) + rng.standard_normal(m) * 0.1
    if kind == "wide":            # fewer equations than unknowns
        m, n = int(rng.integers(3, 8)), int(rng.integers(9, 16))
        a = rng.random((m, n)) * 3
        return a, rng.random(m) * 5
    if kind == "illcond":         # nearly collinear columns
        m, n = int(rng.integers(20, 50)), int(rng.integers(3, 8))
        base = rng.random((m, 1)) * 5
        a = base + rng.random((m, n)) * 1e-4
        return a, a @ rng.random(n) + rng.standard_normal(m) * 1e-3
    if kind == "negb":            # right-hand side below the cone: solution 0
        m, n = int(rng.integers(5, 30)), int(rng.integers(2, 8))
        return rng.random((m, n)) + 0.1, -(rng.random(m) + 0.1)
    raise ValueError(kind)


def write_systems(out, count=240, seed=20260923):
    rng = np.random.default_rng(seed)
    kinds = ["full", "noisy", "signed", "rankdef", "wide", "illcond", "negb"]
    with open(out, "w") as o:
        for i in range(count):
            kind = kinds[i % len(kinds)]
            a, b = make(rng, kind)
            x, rnorm = nnls(a, b, maxiter=10000)
            o.write("SYSTEM %d %s %d %d\n" % (i, kind, a.shape[0], a.shape[1]))
            for row in a:
                o.write(" ".join(repr(float(v)) for v in row) + "\n")
            o.write(" ".join(repr(float(v)) for v in b) + "\n")
            o.write(" ".join(repr(float(v)) for v in x) + "\n")
            o.write("RNORM %r\n" % float(rnorm))


if __name__ == "__main__":
    out = sys.argv[1]
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 240
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20260923
    write_systems(out, count, seed)
