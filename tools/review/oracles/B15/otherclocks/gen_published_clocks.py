#!/usr/bin/env python3
"""R5-A7: builds Data/published_clock_coefficients.csv and cross-checks every table against two independent
re-implementations (biolearn 0.10.1 CSVs, pyaging 0.6.6 model weights) and, where reachable, the primary source.

Usage: gen_published_clocks.py <work-dir> <out-csv>
  <work-dir> must contain (see README of this folder / the F182 entry of B15.md for the URLs):
    hannum_mmc2.xlsx        https://ars.els-cdn.com/content/image/1-s2.0-S1097276512008933-mmc2.xlsx (sheet Model_PrimaryData)
    ped_datcoefInteresting94.csv  raw.githubusercontent.com/kobor-lab/Public-Scripts/master/datcoefInteresting94.csv
    z_en.coef               raw.githubusercontent.com/qzhang314/DNAm-based-age-predictor/master/en.coef
    pya_models.json         dump of pyaging 0.6.6 models (dump_pyaging.py)
    biolearn_data/          biolearn 0.10.1 wheel, biolearn/data/*.csv
Weidner (Genome Biol 2014, text) and Vidal-Bralo (Front Genet 2016, Table 2) are typed from the opened papers.
"""
import csv, json, sys, os
import openpyxl

work, out = sys.argv[1], sys.argv[2]
BL = os.path.join(work, "biolearn_data")
pya = json.load(open(os.path.join(work, "pya_models.json")))

def bl(name):
    rows = list(csv.reader(open(os.path.join(BL, name + ".csv"))))[1:]
    return {a: float(b) for a, b in rows}

tables = {}  # clock -> (intercept, ordered dict cpg -> coef, source tag)

# Hannum 2013, Supplementary Table S3 (Mol Cell 49:359), sheet Model_PrimaryData: 71 markers, no intercept.
ws = openpyxl.load_workbook(os.path.join(work, "hannum_mmc2.xlsx"), data_only=True)["Model_PrimaryData"]
tables["hannum"] = (0.0, {r[0]: float(r[5]) for r in list(ws.iter_rows(values_only=True))[1:]}, "primary: Mol Cell Table S3")

# Weidner 2014 (Genome Biol 15:R24), text of Results: age = 38.0 - 26.4 a - 23.7 b + 164.7 g
tables["weidner"] = (38.0, {"cg02228185": -26.4, "cg25809905": -23.7, "cg17861230": 164.7}, "primary: Genome Biol text")

# Vidal-Bralo 2016 (Front Genet 7:126), Table 2, multiple linear regression (B column)
tables["vidal_bralo"] = (84.7, {"cg16386080": 59.5, "cg24768561": 33.9, "cg19761273": -44.0, "cg25809905": -19.7,
                                 "cg09809672": -22.8, "cg02228185": -16.8, "cg17471102": -17.7, "cg10917602": -11.4},
                         "primary: Front Genet Table 2")

# PedBE (McEwen 2019): authors' datcoefInteresting94.csv (first row = intercept)
rows = list(csv.reader(open(os.path.join(work, "ped_datcoefInteresting94.csv"))))
tables["pedbe"] = (float(rows[1][1]), {r[0]: float(r[1]) for r in rows[2:]}, "primary: kobor-lab/Public-Scripts datcoefInteresting94.csv")

# Zhang 2019 elastic net: authors' en.coef (first row Intercept)
rows = [l.split() for l in open(os.path.join(work, "z_en.coef")).read().strip().split("\n")][1:]
tables["zhang_en"] = (float(rows[0][1]), {a: float(b) for a, b in rows[1:]}, "primary: qzhang314/DNAm-based-age-predictor en.coef")

# Lin 2016 (99 CpG) and DNAmTL (Lu 2019): primary supplements are behind a captcha / 403; biolearn CSV (full precision,
# 'intercept' row) cross-checked with pyaging below.
for key, name in (("lin", "Lin"), ("dnamtl", "DNAmTL")):
    t = bl(name)
    b = t.pop("intercept")
    tables[key] = (b, t, "two re-implementations: biolearn CSV == pyaging")

# cross-checks against biolearn and pyaging
pmap = {"hannum": "hannum", "weidner": "weidner", "vidal_bralo": "vidalbralo", "pedbe": "pedbe", "zhang_en": "zhangen",
        "lin": "lin", "dnamtl": "dnamtl"}
bmap = {"hannum": "Hannum", "weidner": "Weidner", "vidal_bralo": "VidalBralo", "pedbe": "PEDBE", "zhang_en": "Zhang2019",
        "lin": "Lin", "dnamtl": "DNAmTL"}
for k, (b0, t, src) in tables.items():
    p = pya[pmap[k]]
    pw = dict(zip(p["features"], p["weights"]))
    assert set(pw) == set(t), (k, set(pw) ^ set(t))
    dp = max(abs(pw[c] - t[c]) for c in t)
    bt = bl(bmap[k]); bt.pop("intercept", None)
    assert set(bt) == set(t), k
    db = max(abs(bt[c] - t[c]) for c in t)
    print(f"{k:12s} n={len(t):4d} intercept={b0!r:24s} max|pyaging-table|={dp:.2e} (float32) max|biolearn-table|={db:.2e} "
          f"pyaging bias={p['bias'][0]:.9g}  [{src}]")

with open(out, "w", newline="\n") as f:
    f.write("# Published epigenetic-clock coefficient tables (R5-A7). Columns: clock,term,coefficient. term '(Intercept)' = intercept.\n")
    f.write("# Provenance, cross-checks and licences: Data/published_clock_coefficients.LICENSE.md\n")
    f.write("clock,term,coefficient\n")
    for k, (b0, t, _) in tables.items():
        f.write(f"{k},(Intercept),{b0!r}\n")
        for c, v in t.items():
            f.write(f"{k},{c},{v!r}\n")
