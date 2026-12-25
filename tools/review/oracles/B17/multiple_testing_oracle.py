"""WP7 oracle (A1-8, A1-11): pathway multiple testing (p.adjust, qvalue pi0 / q-values) and one-sided tests.

References: StoreyLab/qvalue 2.15.0 R/pi0est.R + R/qvalue.R (raw.githubusercontent.com/StoreyLab/qvalue/master),
R 4.3.3 p.adjust / t.test, SciPy mannwhitneyu(alternative=) / hypergeom.sf; enrichit 0.2.8 R/utilities.R
calculate_qvalue (qvalue(p, lambda = 0.05), the FixedLambda default).

  python multiple_testing_oracle.py <dir with pi0est.R and qvalue.R> <work dir outside the repository>
  python multiple_testing_oracle.py fixed <dir with pi0est.R and qvalue.R> <work dir>   # values locked by the tests
"""
import json, random, subprocess, sys
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom, mannwhitneyu

HERE = Path(__file__).resolve().parent


def close(a, b, rel=1e-9):
    if a is None or b is None or a == "NA" or b == "NA":
        return (a is None or a == "NA") and (b is None or b == "NA")
    return abs(a - b) <= rel * max(abs(a), abs(b)) + 1e-300


def cases(seed=7):
    rng = random.Random(seed)
    pvalues = []
    for _ in range(300):
        m = rng.randint(1, 200)
        kind = rng.randrange(4)
        p = [rng.random() for _ in range(m)]
        if kind == 1: p = [x ** 4 for x in p]
        if kind == 2: p = [x * 0.9 for x in p]
        if kind == 3: p = [round(x, 1) for x in p]
        pvalues.append(p)
    tests = []
    for _ in range(600):
        n1, n2 = rng.randint(1, 14), rng.randint(1, 14)
        ties = rng.random() < 0.4
        draw = (lambda: float(rng.randint(0, 4))) if ties else (lambda: rng.random())
        x, y = [draw() for _ in range(n1)], [draw() for _ in range(n2)]
        method = rng.choice(["Auto", "Auto", "Asymptotic", "Exact"])
        if len(set(x + y)) == 1: continue
        tests.append(dict(x=x, y=y, alternative=rng.choice(["TwoSided", "Less", "Greater"]), method=method,
                          continuity=rng.random() < 0.7))
    paths = []
    genes = [f"g{i}" for i in range(120)]
    for _ in range(300):
        query = rng.sample(genes, rng.randint(1, 40))
        db = {}
        for k in range(rng.randint(1, 25)):
            members = rng.sample(genes, rng.randint(1, 30))
            if rng.random() < 0.2: members += rng.sample(query, max(1, len(query) // 2))
            db[f"P{k}"] = sorted(set(members))
        paths.append(dict(query=query, db=db, background=genes, all=rng.random() < 0.3,
                          adjust=rng.choice(["Bonferroni", "Holm", "BenjaminiHochberg"]),
                          pi0=rng.choice(["FixedLambda", "Smoother", "Bootstrap"])))
    return pvalues, tests, paths


def ora(c):
    """(pathway, p) in the order C# reports: ascending p, database order for ties."""
    query, bg = set(c["query"]), set(c["background"])
    rows = []
    for name, members in c["db"].items():
        m = set(members) & bg
        x = len(query & m)
        if x or c["all"]:
            rows.append((name, min(1.0, float(hypergeom.sf(x - 1, len(bg), len(m), len(query)))) if x else 1.0))
    return rows


def run(qvalue_dir, work, pvalues, tests, paths):
    work.mkdir(parents=True, exist_ok=True)
    (work / "cases.json").write_text(json.dumps(dict(pvalues=pvalues, tests=tests, pathways=paths)))
    driver = (HERE / "multiple_testing_driver.cs").read_text().replace("../../../../", str(HERE.parents[3]) + "/")
    (work / "driver.cs").write_text(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "driver.cs", "--", "cases.json", "cs.json"], cwd=work, check=True)
    cs = json.loads((work / "cs.json").read_text())
    # R adjusts the p-values C# computed (checked against SciPy separately), per pathway case.
    adjust = [dict(p=[r[1] for r in rows], adjust=c["adjust"], pi0=c["pi0"]) for c, rows in zip(paths, cs["pathways"])]
    (work / "r_in.json").write_text(json.dumps(dict(pvalues=pvalues, tests=tests, adjust=adjust)))
    subprocess.run(["Rscript", str(HERE / "multiple_testing_oracle.R"), str(qvalue_dir), str(work / "r_in.json"),
                    str(work / "r.json")], check=True)
    return cs, json.loads((work / "r.json").read_text())


def main():
    qvalue_dir, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    pvalues, tests, paths = cases()
    cs, r = run(qvalue_dir, work, pvalues, tests, paths)
    bad, n = [], 0
    for i, (a, b) in enumerate(zip(cs["pvalues"], r["pvalues"])):
        for key in ("lambda", "lambda5", "boot"):
            n += 1
            if not close(a[key], b[key]): bad.append(("pi0", i, key, a[key], b[key]))
    for i, (c, a) in enumerate(zip(tests, cs["tests"])):
        n += 2
        alt = {"TwoSided": "two-sided", "Less": "less", "Greater": "greater"}[c["alternative"]]
        ties = len(set(c["x"] + c["y"])) < len(c["x"]) + len(c["y"])
        method = c["method"].lower()
        ref = mannwhitneyu(c["x"], c["y"], alternative=alt, method=method, use_continuity=c["continuity"])
        if not close(a["p"], float(ref.pvalue)) or a["u1"] != ref.statistic: bad.append(("mwu", i, c, ties, a, ref))
        welch = r["welch"][i]
        # Where R stops (fewer than two values / constant data) C# returns NaN.
        if not close(a["welch"], welch): bad.append(("welch", i, a["welch"], welch))
    for i, (c, rows, ref) in enumerate(zip(paths, cs["pathways"], r["adjust"])):
        expected = dict(ora(c))
        assert len(rows) == len(expected), (i, rows, expected)
        # A qvalue error is one NA: C# then reports NaN (null) for every tested pathway.
        ref_q = ref["q"] if len(ref["q"]) == len(rows) else [None] * len(rows)
        for k, (name, p, padj, q) in enumerate(rows):
            n += 3
            if not (close(p, expected[name], 1e-8) and close(padj, ref["padj"][k], 1e-12)
                    and close(q, ref_q[k])):
                bad.append(("path", i, c["adjust"], c["pi0"], name, p, expected[name], padj, ref["padj"][k], q, ref_q[k]))
    for b in bad[:10]: print(b)
    print(f"{n} comparisons ({len(pvalues)} p-vectors, {len(tests)} two-sample cases, {len(paths)} pathway cases), "
          f"{len(bad)} mismatches")


def fixed():
    qvalue_dir, work = Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
    p = [0.0001, 0.0004, 0.0019, 0.0095, 0.0201, 0.0278, 0.0298, 0.0344, 0.0459, 0.3240, 0.4262, 0.5719, 0.6528,
         0.7590, 1.0000]  # Benjamini & Hochberg (1995) Table
    x, y = [19, 22, 16, 29, 24], [20, 11, 17, 12]  # scipy mannwhitneyu documentation-sized example
    tests = [dict(x=x, y=y, alternative=a, method=m, continuity=True)
             for a in ("TwoSided", "Less", "Greater") for m in ("Exact", "Asymptotic")]
    genes = [f"g{i}" for i in range(20)]
    db = {"A": genes[0:4], "B": genes[2:9], "C": genes[8:14], "D": genes[14:20]}
    paths = [dict(query=genes[0:5], db=db, background=genes, all=al, adjust=a, pi0=m)
             for al in (False, True) for a in ("BenjaminiHochberg", "Holm") for m in ("FixedLambda", "Smoother", "Bootstrap")]
    cs, r = run(qvalue_dir, work, [p], tests, paths)
    print("BH95 pi0", r["pvalues"][0])
    for c, a, w in zip(tests, cs["tests"], r["welch"]):
        alt = {"TwoSided": "two-sided", "Less": "less", "Greater": "greater"}[c["alternative"]]
        print(c["alternative"], c["method"], repr(float(mannwhitneyu(x, y, alternative=alt, method=c["method"].lower()).pvalue)), "welch", w)
    for c, rows in zip(paths, r["adjust"]):
        print(c["all"], c["adjust"], c["pi0"], rows)
    print([[row[0], row[1]] for row in cs["pathways"][0]])


if __name__ == "__main__":
    fixed() if sys.argv[1] == "fixed" else main()
