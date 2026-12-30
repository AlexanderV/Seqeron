#!/usr/bin/env python3
"""R6-A5: builds the embedded tables of the further published clocks and cross-checks them.
Usage: gen_published_clocks_r6.py <work> <data-dir>
<work> holds: exp/ (export_primary_r6.R output), knight_s3.dat (Genome Biol 2016 Additional file 3), blup.coef (qzhang314),
 pya_r6.json (pyaging 0.6.6 weights), mef/.../coefs.csv (MiAge), biolearn 0.10.1 installed."""
import csv, gzip, json, os, sys
work, out = sys.argv[1], sys.argv[2]
B = "/usr/local/lib/python3.13/site-packages/biolearn/data/"
pya = json.load(open(os.path.join(work, "pya_r6.json")))
def bl(name):
    rows = list(csv.reader(open(B + name + ".csv", encoding="utf-8-sig")))[1:]
    return {r[0]: float(r[1]) for r in rows}
tables = {}   # key -> (intercept, {cpg: coef}, source)
def two_source(key, bname, pname, intercept=None):
    t = bl(bname); b0 = t.pop("intercept", None)
    p = pya[pname]; pw = dict(zip(p["features"], p["weights"]))
    assert set(pw) == set(t), (key, len(set(pw) ^ set(t)))
    d = max(abs(pw[c] - t[c]) for c in t)
    b = intercept if intercept is not None else b0
    if b is None: b = 0.0
    pb = p["bias"][0] if p["bias"] else 0.0
    print(f"{key:20s} n={len(t):4d} intercept={b!r:22s} max|pyaging-biolearn|={d:.2e} pyaging bias={pb:.9g}")
    tables[key] = (b, t)
two_source("bohlin", "Bohlin", "bohlin", 277.2421)
two_source("lee_control", "LeeControl", "leecontrol")
two_source("lee_robust", "LeeRobust", "leerobust")
two_source("lee_refined_robust", "LeeRefinedRobust", "leerefinedrobust")
two_source("mayne", "Mayne", "mayne", 24.99026)
two_source("hrsinch_phenoage", "HRSInCHPhenoAge", "hrsinchphenoage")
two_source("ying_adaptage", "YingAdaptAge", "yingadaptage")
two_source("ying_causage", "YingCausAge", "yingcausage")
two_source("ying_damage", "YingDamAge", "yingdamage")
two_source("stoch", "StocH", "stoch", 59.8015666314217)
two_source("stocp", "StocP", "stocp", 92.8310813279039)
two_source("stocz", "StocZ", "stocz", 64.8077188694894)
# Zhang 2017 mortality score: Supplementary Information of Nat Commun 8:14617 (score formula), == biolearn == pyaging
two_source("zhang_mortality", "Zhang_10", "zhangmortality", 0.0)
# Knight 2016: Additional file 3 (primary) -- biolearn rounds the intercept to 41.7
rows = [l.split(",") for l in open(os.path.join(work, "knight_s3.dat")).read().replace("\r", "\n").split("\n") if l.strip()][1:]
kn = {r[0]: float(r[1]) for r in rows}; kb0 = kn.pop("(Intercept)")
t = bl("Knight"); t.pop("intercept")
assert set(t) == set(kn)
print(f"knight n={len(kn)} intercept={kb0!r} (biolearn 41.7) max|biolearn-primary|={max(abs(t[c]-kn[c]) for c in kn):.2e}")
tables["knight"] = (kb0, kn)
# DunedinPoAm38: the authors' R package sysdata
pm = list(csv.reader(open(os.path.join(work, "exp/poam38_primary.csv"))))[1:]
poam = {r[0]: float(r[1]) for r in pm[1:]}; poam_means = {r[0]: float(r[2]) for r in pm[1:]}
t = bl("DunedinPoAm38"); t.pop("intercept")
print(f"dunedinpoam38 n={len(poam)} intercept={float(pm[0][1])!r} max|biolearn-primary|={max(abs(t[c]-poam[c]) for c in poam):.2e}")
tables["dunedinpoam38"] = (float(pm[0][1]), poam)
# DNAmClockCortical: authors' CorticalClockCoefs.txt + reference means
cc = list(csv.reader(open(os.path.join(work, "exp/cortical_primary.csv"))))[1:]
cort = {r[0]: float(r[1]) for r in cc}; cort_ref = {r[0]: float(r[2]) for r in cc}
t = bl("DNAmClockCortical")
print(f"dnamclockcortical n={len(cort)} max|biolearn-primary|={max(abs(t[c]-cort[c]) for c in cort):.2e}")
tables["dnamclockcortical"] = (0.577682570446177, cort)
# EpiTOC1: authors' CpG list (mean of beta); biolearn coefficient 1/385
e1 = [l.strip() for l in open(os.path.join(work, "exp/epitoc1_primary.txt")) if l.strip()]
assert set(e1) == set(bl("EpiTOC1")) and len(e1) == 385
tables["epitoc1"] = (0.0, {c: 1.0 / 385 for c in e1})
with open(os.path.join(out, "published_clock_coefficients_r6.csv"), "w", newline="\n") as f:
    f.write("# Further published epigenetic-clock coefficient tables (R6-A5). Columns: clock,term,coefficient. term '(Intercept)' = intercept.\n")
    f.write("# Provenance, cross-checks and licences: Data/published_clock_coefficients_r6.LICENSE.md\n")
    f.write("clock,term,coefficient\n")
    for k, (b0, t) in tables.items():
        f.write(f"{k},(Intercept),{b0!r}\n")
        for c, v in t.items():
            f.write(f"{k},{c},{v!r}\n")
# reference means that belong to the authors' tools
with open(os.path.join(out, "published_clock_reference_means_r6.csv"), "w", newline="\n") as f:
    f.write("# Reference means shipped with the authors' tools (R6-A5). Columns: clock,cpg,mean. Provenance: Data/published_clock_coefficients_r6.LICENSE.md\n")
    f.write("clock,cpg,mean\n")
    for c, v in poam_means.items(): f.write(f"dunedinpoam38,{c},{v!r}\n")
    for c, v in cort_ref.items(): f.write(f"dnamclockcortical,{c},{v!r}\n")
# mitotic clocks with per-CpG parameters
e2 = list(csv.reader(open(os.path.join(work, "exp/epitoc2_primary.csv"))))[1:]
t2 = list(csv.reader(open(B + "EpiTOC2.csv")))[1:]
assert [r[0] for r in e2] == [r[0] for r in t2] and all(abs(float(a[1]) - float(b[1])) < 1e-15 and abs(float(a[2]) - float(b[2])) < 1e-15 for a, b in zip(e2, t2))
mi = list(csv.reader(open(os.path.join(work, "mef/meffonym-master/inst/miage/coefs.csv"))))[1:]
mb = list(csv.reader(open(B + "MiAge.csv")))[1:]
assert [r[0] for r in mi] == [r[0] for r in mb] and max(abs(float(a[i]) - float(b[i])) for a, b in zip(mi, mb) for i in (1, 2, 3)) < 1e-14
with open(os.path.join(out, "published_mitotic_clock_parameters.csv"), "w", newline="\n") as f:
    f.write("# Per-CpG parameters of the mitotic clocks (R6-A5). Columns: clock,cpg,p1,p2,p3. epitoc2: p1=delta, p2=beta0; miage: p1=b, p2=c, p3=d.\n")
    f.write("clock,cpg,p1,p2,p3\n")
    for r in e2: f.write(f"epitoc2,{r[0]},{float(r[1])!r},{float(r[2])!r},\n")
    for r in mi: f.write(f"miage,{r[0]},{float(r[1])!r},{float(r[2])!r},{float(r[3])!r}\n")
# Zhang 2019 BLUP (qzhang314 blup.coef)
rows = [l.split() for l in open(os.path.join(work, "blup.coef")).read().strip().split("\n")][1:]
assert rows[0][0] == "Intercept" and len(rows) == 319608
p = pya["zhangblup"] if "zhangblup" in pya else None
with gzip.GzipFile(os.path.join(out, "zhang_blup_coefficients.csv.gz"), "wb", mtime=0) as g:
    g.write(b"# Zhang 2019 BLUP (Genome Med 11:54), authors' blup.coef (CC BY 4.0): term,coefficient\n")
    for a, b in rows: g.write(f"{'(Intercept)' if a=='Intercept' else a},{float(b)!r}\n".encode())
print("blup rows", len(rows) - 1, "intercept", rows[0][1])
# CpGs needed for imputation references
need = set()
for k, (b0, t) in tables.items(): need |= set(t)
need |= {r[0] for r in e2} | {r[0] for r in mi}
open(os.path.join(work, "need_cpgs.txt"), "w").write("\n".join(sorted(need)) + "\n")
print("CpGs needing a Sesame median:", len(need))
