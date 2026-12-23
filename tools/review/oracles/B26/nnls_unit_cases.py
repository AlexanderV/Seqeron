"""ONCO-IMMUNE-001 oracle: small, hand-sized NNLS systems for the unit tests, solved with scipy.optimize.nnls (Lawson & Hanson).

All matrix / right-hand-side entries are multiples of 1/4 (1/16 in the nearly collinear case): exact in binary and in the C# source. Prints the C# literals of
ImmuneAnalyzer_NnlsReference_Tests (x = scipy solution, rnorm = scipy residual norm ||A x - b||).
usage: python3 nnls_unit_cases.py
"""
import numpy as np
from scipy.optimize import nnls


def q(a, step=4.0):
    return np.round(np.asarray(a) * step) / step


def emit(name, a, b):
    x, rnorm = nnls(a, b, maxiter=10000)
    print("        // %s: %d x %d" % (name, a.shape[0], a.shape[1]))
    rows = ",\n            ".join("{ " + ", ".join(repr(float(v)) for v in r) + " }" for r in a)
    print("        new(\"%s\",\n            new double[,]\n            {\n            %s,\n            }," % (name, rows))
    print("            new[] { %s }," % ", ".join(repr(float(v)) for v in b))
    print("            new[] { %s }, %s)," % (", ".join(repr(float(v)) for v in x), repr(float(rnorm))))


rng = np.random.default_rng(20260923)
# signed design: the unconstrained solution has negative entries, so the non-negativity constraint is active
a = q(rng.standard_normal((7, 3)) * 3)
emit("signed", a, q(rng.standard_normal(7) * 3))
# noisy, positive design (the CIBERSORT/Abbas setting): a planted non-negative solution plus noise
a = q(np.abs(rng.standard_normal((9, 4))) * 5 + 0.5)
x = np.array([1.0, 0.0, 2.0, 0.5])
emit("noisy", a, q(a @ x + rng.standard_normal(9) * 0.5))
# rank deficient: duplicated and zero column (the solution is not unique; the fitted values and the residual are)
a = q(rng.random((8, 5)) * 6)
a[:, 1] = a[:, 0]
a[:, 4] = 0.0
emit("rankdef", a, q(a @ np.array([1.0, 1.0, 0.5, 2.0, 3.0]) + rng.standard_normal(8) * 0.25))
# wide: fewer equations than unknowns
a = q(rng.random((3, 6)) * 4)
emit("wide", a, q(rng.random(3) * 6))
# right-hand side below the cone: the solution is 0
a = q(rng.random((6, 3)) * 3 + 0.25)
emit("negb", a, q(-(rng.random(6) * 3 + 0.25)))
# nearly collinear columns: one common profile plus independent perturbations of 1/16 (column correlation > 0.9999, condition number ~1e3)
base = q(rng.random((10, 1)) * 8 + 1.0, 16.0)
a = base + q(rng.random((10, 3)) * 0.0625, 16.0) * np.array([[1.0, 2.0, 3.0]])
emit("nearcollinear", a, q(a @ np.array([0.5, 1.0, 0.25]) + rng.standard_normal(10) * 0.0625, 16.0))
