"""NEO-EXPR-001 oracle: pVACtools 7.1.1 expression / RNA-VAF / clonality filters and expression ranking, produced by
running pVACtools' OWN functions.

What it computes (every expected value is the return value of pVACtools code, never of the C# code)
    coverage   pvactools/tools/pvacseq/coverage_filter.py main()  (-> lib/filter.py Filter) on a TSV with the eight
               coverage columns: Normal Depth/VAF, Tumor DNA Depth/VAF, Tumor RNA Depth/VAF, Gene/Transcript Expression;
               default thresholds and three non-default sets; boundary values equal to a cutoff; NA; inf.
    coverage_real  the same on the shipped test file tests/test_data/coverage_filter/Test.combined.parsed.tsv (v7.1.1);
               the script first checks that main() reproduces the shipped Test.filtered.coverage.tsv byte for byte.
    allele_expr  PvacseqAggregateAllEpitopes.calculate_allele_expr  (Allele Expr = Gene Expression x Tumor RNA VAF,
               rounded to 3 decimals; NA propagation).
    allele_expr_real  the 316 rows of the shipped tests/test_data/update_tiers/HCC1395.all_epitopes.aggregated.tsv:
               RNA Expr, RNA VAF, Allele Expr as written by pVACseq.
    clonal_vaf PvacseqAggregateAllEpitopes.calculate_clonal_vaf  (tumour purity x 0.5, or estimate from the DNA VAFs).
    tier       PvacseqUpdateTiers.get_tier on rows copied from a shipped 'Pass' row of HCC1395 (every non-expression
               criterion passes) with the expression fields replaced: Pass / Subclonal / LowExpr / NoExpr / Poor.
    sort       lib/sort.py pvacseq_sort(file_type='aggregated') order within one tier: rank sum of the dense descending
               rank of Allele Expr and the dense ascending ranks of the -m2 metrics.
    top_score  the 'median' / 'lowest' scheme: statistics.median (output_parser.py line 816) / min of the per-algorithm
               scores.

Source and version (opened 2026-12-23)
    pvactools 7.1.1 wheel from PyPI (pip download pvactools==7.1.1 --no-deps), BSD-3-Clause-Clear; shipped test data
    fetched from https://raw.githubusercontent.com/griffithlab/pVACtools/v7.1.1/tests/test_data/... (sha256 recorded in
    the meta row).  Environment of the reference run: python 3.13, pandas 2.2.x, numpy 1.26.x (pvactools pins
    pandas<2.1, numpy==1.26.4: pandas differs only in the version; rank(method='dense'), sort_values and read_csv are
    unchanged).  The heavy imports of pvactools/lib/__init__.py (tkinter/turtle, vaxrank, varcode, vcfpy, mhcflurry,
    ...) are replaced by MagicMock modules because none is touched by the functions called here.

Independent of the C# code.  Nothing from src/ is read.  Synthetic inputs use random.Random(31).

usage
    python3 -m venv V && V/bin/pip install --no-deps pvactools==7.1.1 && V/bin/pip install "pandas<2.3" "numpy<2" biopython requests pyyaml
    V/bin/python -I neo_expr_oracle.py OUTPUT.jsonl      # then: gzip -n -9 OUTPUT.jsonl ; commit only the .gz
Reference run output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Pvactools/neo_expr_pvactools_7_1_1.jsonl.gz
"""
import csv
import hashlib
import io
import json
import math
import os
import random
import shutil
import statistics
import sys
import tempfile
import urllib.request
from unittest import mock

for _m in ["turtle", "tkinter", "vaxrank", "varcode", "vcfpy", "h5py", "pymp", "simanneal", "wget", "pysam", "networkx",
           "gtfparse", "pyfaidx", "mhcflurry", "mhcnuggets", "polars", "deepdiff", "PIL", "testfixtures", "mock",
           "openpyxl", "xlsxwriter", "sklearn", "imblearn"]:
    try:
        __import__(_m)
    except Exception:
        sys.modules[_m] = mock.MagicMock()

import pvactools  # noqa: E402
from pvactools.tools.pvacseq import coverage_filter  # noqa: E402
from pvactools.lib.aggregate_all_epitopes import PvacseqAggregateAllEpitopes  # noqa: E402
from pvactools.lib.update_tiers import PvacseqUpdateTiers  # noqa: E402
from pvactools.lib.sort import pvacseq_sort  # noqa: E402
import pandas as pd  # noqa: E402

BASE = "https://raw.githubusercontent.com/griffithlab/pVACtools/v7.1.1/tests/test_data/"
COLS = ["Normal Depth", "Normal VAF", "Tumor DNA Depth", "Tumor DNA VAF", "Tumor RNA Depth", "Tumor RNA VAF",
        "Gene Expression", "Transcript Expression"]
PARAM_SETS = {
    "default": [],
    "strict": ["--normal-cov", "8", "--tdna-cov", "20", "--trna-cov", "15", "--normal-vaf", "0.01", "--tdna-vaf", "0.3",
               "--trna-vaf", "0.4", "--expn-val", "5.0"],
    "lenient": ["--normal-cov", "1", "--tdna-cov", "3", "--trna-cov", "3", "--normal-vaf", "0.1", "--tdna-vaf", "0.05",
                "--trna-vaf", "0.05", "--expn-val", "0.1"],
    "zero": ["--normal-cov", "0", "--tdna-cov", "0", "--trna-cov", "0", "--normal-vaf", "1.0", "--tdna-vaf", "0.0",
             "--trna-vaf", "0.0", "--expn-val", "0.0"],
}


def fetch(rel, cache):
    path = os.path.join(cache, rel.replace("/", "_"))
    if not os.path.exists(path):
        req = urllib.request.Request(BASE + rel, headers={"User-Agent": "Seqeron-review/1.0"})
        with urllib.request.urlopen(req) as r, open(path, "wb") as f:
            f.write(r.read())
    return path


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def num(v):
    return None if v == "NA" else float(v)


def run_coverage(rows, params):
    """rows: list of dict col->str.  Returns list of bool (kept by pVACseq coverage_filter)."""
    d = tempfile.mkdtemp()
    src, dst = os.path.join(d, "in.tsv"), os.path.join(d, "out.tsv")
    with open(src, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["Id"] + COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i, r in enumerate(rows):
            w.writerow({"Id": str(i), **r})
    coverage_filter.main([src, dst] + params)
    kept = {r["Id"] for r in csv.DictReader(open(dst), delimiter="\t")}
    shutil.rmtree(d)
    return [str(i) in kept for i in range(len(rows))]


def fmt(x):
    return "NA" if x is None else repr(x)


def main(out_path):
    cache = tempfile.mkdtemp()
    rows_out = []
    meta = {"kind": "meta", "pvactools": __import__("importlib.metadata").metadata.version("pvactools"), "pandas": pd.__version__,
            "python": sys.version.split()[0], "params": PARAM_SETS}

    # ---- coverage_real: shipped file, byte-for-byte self check
    real_in = fetch("coverage_filter/Test.combined.parsed.tsv", cache)
    real_exp = fetch("coverage_filter/Test.filtered.coverage.tsv", cache)
    meta["sha256_Test.combined.parsed.tsv"] = sha(real_in)
    meta["sha256_Test.filtered.coverage.tsv"] = sha(real_exp)
    tmp_out = os.path.join(cache, "cov_out.tsv")
    coverage_filter.main([real_in, tmp_out])
    assert open(tmp_out).read() == open(real_exp).read(), "pVACtools coverage_filter does not reproduce its shipped output"
    allrows = list(csv.DictReader(open(real_in), delimiter="\t"))
    uniq = []
    seen = set()
    for r in allrows:
        k = tuple(r[c] for c in COLS)
        if k not in seen:
            seen.add(k)
            uniq.append({c: r[c] for c in COLS})
    flags = {n: run_coverage(uniq, p) for n, p in PARAM_SETS.items()}
    for i, r in enumerate(uniq):
        rows_out.append({"kind": "coverage_real", **{c: r[c] for c in COLS},
                         "keep": {n: flags[n][i] for n in PARAM_SETS}})

    # ---- coverage: synthetic boundary + random
    rng = random.Random(31)
    syn = []
    base = {"Normal Depth": "5", "Normal VAF": "0.02", "Tumor DNA Depth": "10", "Tumor DNA VAF": "0.25",
            "Tumor RNA Depth": "10", "Tumor RNA VAF": "0.25", "Gene Expression": "1.0", "Transcript Expression": "1.0"}
    syn.append(dict(base))  # every value exactly on the default cutoff
    for c in COLS:
        for v in ["NA", "inf", "0", "100000"]:
            r = dict(base)
            r[c] = v
            syn.append(r)
    eps = {"Normal Depth": ("4", "6"), "Normal VAF": ("0.0199", "0.0201"), "Tumor DNA Depth": ("9", "11"),
           "Tumor DNA VAF": ("0.2499", "0.2501"), "Tumor RNA Depth": ("9", "11"), "Tumor RNA VAF": ("0.2499", "0.2501"),
           "Gene Expression": ("0.999", "1.001"), "Transcript Expression": ("0.999", "1.001")}
    for c, (lo, hi) in eps.items():
        for v in (lo, hi):
            r = dict(base)
            r[c] = v
            syn.append(r)
    for _ in range(300):
        syn.append({"Normal Depth": str(rng.randint(0, 12)), "Normal VAF": "%.3f" % rng.uniform(0, 0.06),
                    "Tumor DNA Depth": str(rng.randint(0, 40)), "Tumor DNA VAF": "%.3f" % rng.uniform(0, 0.6),
                    "Tumor RNA Depth": str(rng.randint(0, 40)), "Tumor RNA VAF": "%.3f" % rng.uniform(0, 0.6),
                    "Gene Expression": "%.3f" % rng.choice([0, rng.uniform(0, 3), rng.uniform(0, 80)]),
                    "Transcript Expression": rng.choice(["NA", "%.3f" % rng.uniform(0, 3), "%.3f" % rng.uniform(0, 80)])})
    sflags = {n: run_coverage(syn, p) for n, p in PARAM_SETS.items()}
    for i, r in enumerate(syn):
        rows_out.append({"kind": "coverage", **{c: r[c] for c in COLS}, "keep": {n: sflags[n][i] for n in PARAM_SETS}})

    # ---- allele_expr (pVACtools function, unbound: it does not use self)
    ae = PvacseqAggregateAllEpitopes.calculate_allele_expr
    cases = [("NA", "0.5"), ("3.2", "NA"), ("NA", "NA"), ("0", "0.9"), ("2.5", "0"), ("10", "0.25"), ("1.0005", "1"),
             ("0.0005", "1")]
    for _ in range(60):
        cases.append(("%.4f" % rng.uniform(0, 60), "%.3f" % rng.uniform(0, 1)))
    for g, v in cases:
        res = ae(None, {"Gene Expression": g, "Tumor RNA VAF": v})
        rows_out.append({"kind": "allele_expr", "gene_expression": g, "rna_vaf": v,
                         "allele_expr": res if res == "NA" else float(res)})

    # ---- allele_expr_real
    agg = fetch("update_tiers/HCC1395.all_epitopes.aggregated.tsv", cache)
    meta["sha256_HCC1395.all_epitopes.aggregated.tsv"] = sha(agg)
    aggrows = list(csv.DictReader(open(agg), delimiter="\t"))
    for r in aggrows:
        rows_out.append({"kind": "allele_expr_real", "gene_expression": r["RNA Expr"], "rna_vaf": r["RNA VAF"],
                         "allele_expr": r["Allele Expr"]})

    # ---- clonal_vaf (calculate_clonal_vaf reads Tumor DNA VAF from the input file when purity is not given)
    def clonal(purity, vafs):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "in.tsv")
        pd.DataFrame({"Tumor DNA VAF": vafs}).to_csv(p, sep="\t", index=False)
        o = PvacseqAggregateAllEpitopes.__new__(PvacseqAggregateAllEpitopes)
        o.tumor_purity, o.input_file = purity, p
        with contextlib_redirect():
            o.calculate_clonal_vaf()
        shutil.rmtree(d)
        return o.vaf_clonal

    for purity in [0.2, 0.4, 0.5, 0.8, 1.0]:
        rows_out.append({"kind": "clonal_vaf", "purity": purity, "dna_vafs": [0.3], "vaf_clonal": clonal(purity, [0.3])})
    for vafs in [[0.45, 0.3, 0.1], [0.7, 0.6, 0.55], [0.7, 0.9], [0.59, 0.3], [0.6, 0.5], [0.3], [0.5, 0.5, 0.2],
                 [0.12, 0.08, 0.31, 0.77]]:
        # without purity the pVACtools method returns the value (and also sets self.vaf_clonal)
        d = tempfile.mkdtemp()
        p = os.path.join(d, "in.tsv")
        pd.DataFrame({"Tumor DNA VAF": vafs}).to_csv(p, sep="\t", index=False)
        o = PvacseqAggregateAllEpitopes.__new__(PvacseqAggregateAllEpitopes)
        o.tumor_purity, o.input_file = None, p
        with contextlib_redirect():
            o.calculate_clonal_vaf()
        shutil.rmtree(d)
        rows_out.append({"kind": "clonal_vaf", "purity": None, "dna_vafs": vafs, "vaf_clonal": o.vaf_clonal})

    # ---- tier: PvacseqUpdateTiers.get_tier on a shipped all-criteria-pass row with expression fields replaced
    tmp_agg = os.path.join(cache, "agg_copy.tsv")
    shutil.copy(agg, tmp_agg)

    def make_tiers(vaf_clonal, trna_vaf, trna_cov, expn_val):
        return PvacseqUpdateTiers(tmp_agg, vaf_clonal, trna_vaf=trna_vaf, trna_cov=trna_cov, expn_val=expn_val)

    probe = make_tiers(0.5, 0.25, 10, 1.0)
    pass_rows = [r for r in aggrows if probe.get_tier(dict(r)) == "Pass"]
    assert pass_rows, "no Pass row in the shipped HCC1395 file"
    template = pass_rows[0]
    meta["tier_template_row_id"] = template["ID"]
    tparams = [(0.5, 0.25, 10, 1.0), (0.4, 0.25, 10, 1.0), (0.5, 0.1, 5, 0.5), (0.3, 0.5, 20, 3.0)]
    exprs = [0, 0.4, 1.0, 2.5, 2.6, 10, 40]
    vafs_ = [0, 0.05, 0.1, 0.25, 0.26, 0.6]
    depths = [0, 5, 10, 11, 50]
    dnavafs = [0.1, 0.2, 0.249, 0.25, 0.26, 0.5]
    tier_rows = []
    for (vc, tv, tc, ev) in tparams:
        ut = make_tiers(vc, tv, tc, ev)
        for expr in exprs:
            for rv in vafs_:
                for dp in [None] if expr or rv else depths:
                    pass
                for dp in depths:
                    for dv in dnavafs:
                        if (dp, dv) not in {(10, 0.25), (11, 0.1), (0, 0.5), (50, 0.249), (5, 0.26), (11, 0.2)} \
                                and rng.random() > 0.08:
                            continue
                        allele = round(expr * rv, 3)
                        row = dict(template)
                        row.update({"RNA Expr": fmt(float(expr)), "RNA VAF": fmt(float(rv)), "Allele Expr": fmt(allele),
                                    "RNA Depth": str(dp), "DNA VAF": fmt(float(dv))})
                        tier_rows.append({"kind": "tier", "vaf_clonal": vc, "trna_vaf": tv, "trna_cov": tc, "expn_val": ev,
                                          "rna_expr": float(expr), "rna_vaf": float(rv), "allele_expr": allele,
                                          "rna_depth": dp, "dna_vaf": float(dv), "tier": ut.get_tier(row)})
    # NA combinations
    for (vc, tv, tc, ev) in tparams[:2]:
        ut = make_tiers(vc, tv, tc, ev)
        for rexpr, rvaf, dp, dv in [("NA", "NA", "NA", "0.4"), ("5.0", "NA", "20", "0.4"), ("NA", "0.5", "20", "0.4"),
                                    ("0.0", "0.5", "20", "0.4"), ("5.0", "0.5", "NA", "0.4"), ("5.0", "0.5", "20", "NA"),
                                    ("0.0", "0.0", "NA", "0.4"), ("3.0", "0.0", "20", "0.4")]:
            allele = "NA" if rexpr == "NA" or rvaf == "NA" else fmt(round(float(rexpr) * float(rvaf), 3))
            row = dict(template)
            row.update({"RNA Expr": rexpr, "RNA VAF": rvaf, "Allele Expr": allele, "RNA Depth": dp, "DNA VAF": dv})
            tier_rows.append({"kind": "tier", "vaf_clonal": vc, "trna_vaf": tv, "trna_cov": tc, "expn_val": ev,
                              "rna_expr": num(rexpr), "rna_vaf": num(rvaf), "allele_expr": num(allele),
                              "rna_depth": None if dp == "NA" else int(dp), "dna_vaf": num(dv), "tier": ut.get_tier(row)})
    rows_out += tier_rows

    # ---- sort (aggregated file type; one tier)
    for case in range(12):
        n = rng.randint(4, 9)
        recs = []
        for i in range(n):
            recs.append({"Tier": "Pass", "Gene": "G%d" % rng.randint(0, 3), "AA Change": "p%d" % i,
                         "Allele Expr": rng.choice(["NA", "%.3f" % rng.choice([0.0, 1.0, 2.5, rng.uniform(0, 40)])]),
                         "IC50 MT": "%.2f" % rng.choice([10.0, 55.5, rng.uniform(1, 800)]),
                         "%ile MT": "%.3f" % rng.choice([0.1, 0.5, rng.uniform(0, 3)]),
                         "IC50 %ile MT": "%.3f" % rng.uniform(0, 3)})
        m2 = [["ic50", "combined_percentile"], ["ic50"], ["combined_percentile", "ic50"], ["binding_percentile"]][case % 4]
        res = pvacseq_sort([dict(r) for r in recs], None, m2, file_type="aggregated")
        order = [r["AA Change"] for r in res.to_dict("records")]
        rows_out.append({"kind": "sort", "metric2": m2, "rows": recs, "order": order})

    # ---- top_score: median / lowest of per-algorithm scores (output_parser.py: statistics.median; Best = min)
    for _ in range(25):
        k = rng.randint(1, 6)
        sc = [round(rng.uniform(1, 3000), 2) for _ in range(k)]
        rows_out.append({"kind": "top_score", "scores": sc, "median": statistics.median(sc), "lowest": min(sc)})

    rows_out.insert(0, meta)
    with open(out_path, "w") as f:
        for r in rows_out:
            f.write(json.dumps(r, sort_keys=True, allow_nan=False) + "\n")
    print("rows:", len(rows_out), file=sys.stderr)


def contextlib_redirect():
    import contextlib
    return contextlib.redirect_stdout(io.StringIO())


if __name__ == "__main__":
    main(sys.argv[1])
