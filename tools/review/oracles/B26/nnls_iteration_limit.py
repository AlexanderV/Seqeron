"""ONCO-IMMUNE-001 oracle: how many inner (secondary-loop) iterations does Lawson-Hanson NNLS need?

Decides the inner-iteration limit that ImmuneAnalyzer.SolveNnls passes to the canonical solver (OncologyAnalyzer.SolveNonNegativeLeastSquares):
the reference default is 3n (nnls.f: ITMAX = 3*N); the old public parameter default of DeconvoluteImmuneCells was 1000.

scipy.optimize.nnls 1.18 raises RuntimeError when `iteration >= maxiter` inside the secondary loop (nnls.c; the original nnls.f
tests `ITER .GT. ITMAX`, i.e. one iteration later), so the number of inner iterations a system needs is
(smallest maxiter that does not raise) - 1.  Also prints, for the small hand-sized systems of nnls_unit_cases.py, the iteration count
used by the C# contract test "too small an iteration limit throws InvalidOperationException".

usage: python3 nnls_iteration_limit.py            (writes nothing; deterministic)
"""
import os
import tempfile

import numpy as np
from scipy.optimize import nnls

import nnls_harsh_systems
import nnls_systems


def parse(path):
    lines = open(path).read().split("\n")
    i = 0
    out = []
    while i < len(lines):
        if lines[i].startswith("SYSTEM"):
            p = lines[i].split()
            sid, kind, m, n = int(p[1]), p[2], int(p[3]), int(p[4])
            a = np.array([list(map(float, lines[i + 1 + k].split())) for k in range(m)])
            b = np.array(list(map(float, lines[i + 1 + m].split())))
            x = np.array(list(map(float, lines[i + 2 + m].split())))
            out.append((sid, kind, a, b, x))
            i += 4 + m
        else:
            i += 1
    return out


def inner_iterations(a, b):
    n = a.shape[1]
    for maxiter in range(1, 3 * n + 3):
        try:
            nnls(a, b, maxiter=maxiter)
            return maxiter - 1
        except RuntimeError:
            continue
    return None


def report(name, systems):
    rows = [(inner_iterations(a, b), a.shape[1], int((x > 0).sum())) for _, _, a, b, x in systems]
    failed = [r for r in rows if r[0] is None]
    ok = [r for r in rows if r[0] is not None]
    print("%-8s systems=%3d  needing more than 3n inner iterations=%d  max iterations/n=%.3f  systems with iterations>n=%d  "
          "max (iterations - nonzeros)=%d" % (name, len(rows), len(failed), max(k / n for k, n, _ in ok),
                                               sum(1 for k, n, _ in ok if k > n), max(k - z for k, _, z in ok)))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        harsh, rnd = os.path.join(tmp, "h.txt"), os.path.join(tmp, "r.txt")
        nnls_harsh_systems.main(harsh)
        nnls_systems.write_systems(rnd, 280, 20260923)
        report("harsh", parse(harsh))
        report("random", parse(rnd))


if __name__ == "__main__":
    main()
