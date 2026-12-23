"""ONCO-IMMUNE-001 oracle: scipy.optimize.nnls on HARSH near-collinear systems (columns that agree to ~1e-6 / 1e-7 / 1e-8).

Every column is `base + amp * U(0,1)` (a common profile plus a tiny private part), so cond(A) is about 1/amp; the right-hand
side is a positive mixture plus noise of 1e-3. 60 systems, 20 for each amp in (1e-6, 1e-7, 1e-8). Same text format as
nnls_systems.py (SYSTEM / A rows / B / X / RNORM, 17 significant digits). Deterministic: numpy default_rng(5).
usage: python3 nnls_harsh_systems.py OUT.txt
"""
import sys

import numpy as np
from scipy.optimize import nnls


def main(path):
    rng = np.random.default_rng(5)
    with open(path, "w") as o:
        i = 0
        for amp in (1e-6, 1e-7, 1e-8):
            for _ in range(20):
                m, n = int(rng.integers(20, 50)), int(rng.integers(3, 8))
                base = rng.random((m, 1)) * 5
                a = base + rng.random((m, n)) * amp
                b = a @ rng.random(n) + rng.standard_normal(m) * 1e-3
                x, rn = nnls(a, b, maxiter=10000)
                o.write("SYSTEM %d illcond%g %d %d\n" % (i, amp, m, n))
                i += 1
                for row in a:
                    o.write(" ".join(repr(float(v)) for v in row) + "\n")
                o.write(" ".join(repr(float(v)) for v in b) + "\n")
                o.write(" ".join(repr(float(v)) for v in x) + "\n")
                o.write("RNORM %r\n" % float(rn))


if __name__ == "__main__":
    main(sys.argv[1])
