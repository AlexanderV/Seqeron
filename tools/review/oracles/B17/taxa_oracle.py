"""META-TAXA-001 reference values (scipy): Mann-Whitney U, Welch t-test, Benjamini-Hochberg.

    python3 taxa_oracle.py                 # print the values locked in the unit tests
    python3 taxa_oracle.py sweep OUT.tsv   # write a random corpus for a library comparison
"""
import sys
import numpy as np
from scipy import stats


def mwu(x, y, cc=True, method="auto"):
    r = stats.mannwhitneyu(x, y, use_continuity=cc, alternative="two-sided", method=method)
    return float(r.statistic), float(r.pvalue)


def welch(x, y):
    return float(stats.ttest_ind(x, y, equal_var=False).pvalue)


def locked():
    sx, sy = [19, 22, 16, 29, 24], [20, 11, 17, 12]
    for m in ("auto", "exact", "asymptotic"):
        for cc in (True, False):
            print("scipy-docs", m, cc, mwu(sx, sy, cc, m))
    for name, x, y in [("3v3", [1, 2, 3], [10, 11, 12]), ("4v4", [1, 2, 3, 4], [10, 11, 12, 13]),
                       ("tied", [5, 6, 5], [6, 5, 6]), ("2v2-zero", [0, 0], [50, 60]),
                       ("tied-112-122", [1, 1, 2], [1, 2, 2]), ("8v20", list(range(8)), [v + 3.5 for v in range(20)]),
                       ("9v9", list(range(9)), [v + 4.5 for v in range(9)])]:
        print(name, "auto", mwu(x, y), "exact", mwu(x, y, method="exact"), "asym", mwu(x, y, method="asymptotic"))
    for name, x, y in [("123-456", [1, 2, 3], [4, 5, 6]), ("123-789", [1, 2, 3], [7, 8, 9]),
                       ("mcp", [0.10, 0.12, 0.11], [0.9, 0.88, 0.91]), ("const-diff", [2, 2, 2], [9, 9, 9]),
                       ("zero-base", [0, 0, 0], [4, 5, 6])]:
        print(name, "welch", welch(x, y))
    # Three-taxon study used by the BH tests (4 samples per condition).
    a = {"up": [1, 2, 3, 4], "flat": [5, 7, 6, 8], "gone": [3, 4, 5, 6]}
    b = {"up": [9, 12, 11, 14], "flat": [6, 5, 8, 7], "gone": [0, 0, 0, 0]}
    for label, f in (("welch", welch), ("mwu", lambda x, y: mwu(x, y)[1])):
        p = [f(a[t], b[t]) for t in a]
        print(label, dict(zip(a, p)), "BH", dict(zip(a, stats.false_discovery_control(p, method="bh").tolist())))


def sweep(path):
    rng = np.random.default_rng(20261223)
    with open(path, "w") as out:
        for _ in range(3000):
            n1, n2 = (int(v) for v in rng.integers(1, 16, 2))
            kind = int(rng.integers(0, 3))
            if kind == 0:
                x, y = rng.random(n1), rng.random(n2)
            elif kind == 1:
                x, y = rng.integers(0, 5, n1).astype(float), rng.integers(0, 5, n2).astype(float)
            else:
                x, y = rng.lognormal(0, 1, n1), rng.lognormal(1, 1, n2)
            values = [",".join(map(repr, map(float, x))), ",".join(map(repr, map(float, y)))]
            for cc in (True, False):
                for method in ("auto", "exact", "asymptotic"):
                    with np.errstate(all="ignore"):
                        u, p = mwu(x, y, cc, method)
                    values += [repr(u), repr(p)]
            with np.errstate(all="ignore"):
                values.append(repr(welch(x, y)) if n1 > 1 and n2 > 1 else "1.0")
            out.write("\t".join(values) + "\n")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "sweep":
        sweep(sys.argv[2])
    else:
        locked()
