"""Black-box fit of the five get_amr logistic coefficients: feed a grid of (Score, Length, Max_cg, Ratio) to `AIMER get_amr`,
read the printed Prob, regress logit(Prob) on [1, Score, Length, Max_cg, Ratio]. Writes the grid with the program output
(aimer_get_amr_grid.tsv) and prints the coefficients, the residual and the number of printed digits of Prob."""
import subprocess, sys, random, math, numpy as np
out_dir = sys.argv[1]
rnd = random.Random(20261226)
rows = []
for i in range(600):
    score = round(rnd.uniform(0.3, 1.0), 2); length = rnd.randint(300, 8000)
    cg = rnd.randint(10, 80); ratio = round(rnd.uniform(0.25, 0.5), 2)
    start = 10000 * i + 1000
    rows.append(("chr1", start, start + length, score, length, cg, ratio))
with open("grid.bed", "w") as f:
    f.write("#Chr\tStart\tEnd\tScore\tLength\tMax_cg\tRatio\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
subprocess.run(["AIMER", "get_amr", "-i", "grid.bed", "-o", "grid_out"], check=True)
res = [l.rstrip("\n").split("\t") for l in open("grid_out") if not l.startswith("#") and l.strip()]
byrow = {(r[1], r[2]): float(r[7]) for r in res}
X, y, kept = [], [], []
digits = 0
for r in rows:
    p = byrow.get((str(r[1]), str(r[2])))
    if p is None: continue
    s = [x for x in res if x[1] == str(r[1])][0][7]
    digits = max(digits, len(s.split(".")[1]) if "." in s else 0)
    kept.append((r, p))
    if 1e-6 < p < 1 - 1e-6:
        X.append([1, r[3], r[4], r[5], r[6]]); y.append(math.log(p / (1 - p)))
with open(out_dir + "/aimer_get_amr_grid.tsv", "w") as f:
    f.write("# AIMER 0.1.1 get_amr black-box run: Chr Start End Score Length Max_cg Ratio Prob (as printed)\n")
    for r, p in kept: f.write("\t".join(map(str, r)) + f"\t{p!r}\n")
print(f"rows kept {len(kept)} of {len(rows)} (get_amr may drop rows); unsaturated rows used in the fit: {len(X)}; digits of Prob: {digits}")
if len(X) >= 5:
    A = np.array(X); b = np.array(y)
    coef, *_ = np.linalg.lstsq(A, b, rcond=None)
    print("Intercept Score Length CpG Ratio =", " ".join(f"{c:.10g}" for c in coef))
    print("max |logit residual| =", float(np.max(np.abs(A @ coef - b))))
