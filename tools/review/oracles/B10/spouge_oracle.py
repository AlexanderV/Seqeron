#!/usr/bin/env python3
"""Independent transcription of NCBI BLAST_SpougeStoE + Blast_GumbelBlkLoadFromTables (blast_stat.c).
Usage: spouge_oracle.py BLAST_STAT_C_TEXT  -> prints JSON cases. The table is parsed from the fetched TEXT (never compiled)."""
import re, sys, json, math

src = open(sys.argv[1], encoding="utf-8", errors="replace").read()
m = re.search(r"blosum62_values\[BLOSUM62_VALUES_MAX\]\s*=\s*\{(.*?)\n\};", src, re.S)
rows = []
for r in re.findall(r"\{([^{}]*)\}", m.group(1)):
    vals = [v.strip().replace("(double) INT2_MAX", "inf") for v in r.split(",")]
    rows.append([float("inf") if v == "inf" else float(v) for v in vals])
un = rows[0]

def gumbel(gap_open, gap_ext):
    for v in rows[1:]:
        if round(v[0]) == gap_open and round(v[1]) == gap_ext:
            G = gap_open + gap_ext
            a, alpha, sigma = v[6], v[9], v[10]
            return dict(Lambda=v[3], K=v[4], a=a, b=2.0 * G * (un[6] - a), Alpha=alpha,
                        Beta=2.0 * G * (un[9] - alpha), Sigma=sigma, Tau=2.0 * G * (un[9] - sigma))
    raise KeyError

def spouge(y, g, m, n, db_length):
    db_scale = db_length / n if db_length else 1.0
    lam, k = g["Lambda"], g["K"]
    a, b, al, be, sg, tau = g["a"], g["b"], g["Alpha"], g["Beta"], g["Sigma"], g["Tau"]
    c = 0.39894228040143267793994605993438
    m_li = m - (a * y + b); vi = max(2.0 * al / lam, al * y + be); sv = math.sqrt(vi)
    mF = m_li / sv; PmF = math.erfc(-mF / math.sqrt(2.0)) / 2.0
    p1 = m_li * PmF + sv * c * math.exp(-0.5 * mF * mF)
    n_lj = n - (a * y + b); vj = max(2.0 * al / lam, al * y + be); sj = math.sqrt(vj)
    nF = n_lj / sj; PnF = math.erfc(-nF / math.sqrt(2.0)) / 2.0
    p2 = n_lj * PnF + sj * c * math.exp(-0.5 * nF * nF)
    cy = max(2.0 * sg / lam, sg * y + tau)
    area = p1 * p2 + cy * PmF * PnF
    return area * k * math.exp(-lam * y) * db_scale

out = {"params": {}, "evalues": []}
for v in rows[1:]:
    go, ge = round(v[0]), round(v[1])
    out["params"][f"{go}/{ge}"] = gumbel(go, ge)
cases = [(11, 1, 60, 150, 300, 1_000_000), (11, 1, 120, 300, 450, 5_000_000), (11, 1, 456, 250, 5000, 20_000_000),
         (11, 1, 35, 80, 200, 0), (11, 1, 200, 500, 700, 100_000_000), (10, 1, 90, 200, 400, 2_000_000),
         (12, 1, 90, 200, 400, 2_000_000), (13, 1, 70, 150, 330, 1_000_000), (9, 1, 55, 100, 220, 500_000),
         (11, 2, 85, 180, 360, 3_000_000), (10, 2, 75, 140, 300, 1_500_000), (9, 2, 65, 120, 260, 800_000),
         (8, 2, 60, 110, 250, 900_000), (7, 2, 50, 100, 230, 700_000), (6, 2, 45, 90, 200, 600_000)]
for go, ge, y, m_, n_, db in cases:
    out["evalues"].append(dict(open=go, ext=ge, score=y, m=m_, n=n_, db=db, e=spouge(y, gumbel(go, ge), m_, n_, db)))
print(json.dumps(out, indent=1))
