"""NEO-STABILITY-001 oracle: pMHC-I complex-stability conventions of NetMHCstabpan (Rasmussen et al. 2016).

Independent of the C# code. Research-grade, alpha, not for clinical or diagnostic use.

What it produces (all under tests/Seqeron/Seqeron.Genomics.Tests/TestData/NetMHCstabpan/, gzip jsonl):

  stability_transform.jsonl.gz        2^(-t0/th) target transform (Rasmussen 2016, "ANN training") and its inverse on a
                                      fixed grid of half-lives and rescaling thresholds t0. Closed form, Python math.
  stability_tool_consistency.jsonl.gz Rounded (Prediction, Thalf(h)) pairs printed by the real NetMHCstabpan 1.0 (quoted in
                                      the Apache-2.0 mhctools test-suite/docstring) checked against the transform: the
                                      reported Thalf must lie in the interval implied by the 3-decimal Prediction.
  stability_rank_cases.jsonl.gz       %Rank of a half-life against a background of random-peptide half-lives (empirical
                                      upper-tail fraction, ties counted as "at least as stable"). Background is a seeded
                                      synthetic list stored in the row (no DTU data).
  netmhcstabpan_output_parse.jsonl.gz stdout fixtures of the netMHCstabpan 1.0 standalone/web output and the records the
                                      reference parser mhctools 4.38.1 (openvax, Apache-2.0; `parse_netmhcstabpan`)
                                      extracts from them (offset, allele, peptide, Thalf, %Rank) - the wrapper that is
                                      itself tested against the real binary upstream.
  stability_dataset_stats.jsonl.gz    Facts about the published training set Stability.txt (Rasmussen 2016; DTU
                                      suppl/immunology/NetMHCstabpan-1.0): row/allele/peptide counts, floor values,
                                      per-allele counts cross-checked against the tool page's counts.xls. Only
                                      aggregates and the sha256 are committed - the file itself has no stated licence
                                      and is fetched at run time.

Usage:
  python3 neo_stability_oracle.py [--out DIR] [--fetch]      # --fetch downloads Stability.txt + counts.xls (needs network)
  # mhctools is optional: pip install mhctools==4.38.1  (without it the parse rows are not regenerated)
Recorded run (2026-12-23): python 3.11, mhctools 4.38.1, Stability.txt sha256
5f2c6e82d198705a66974b4e42a0ed1412124c4b1e8f7033c7cd43bbdac07f67.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import random
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "NetMHCstabpan"))
STAB_URL = "https://services.healthtech.dtu.dk/suppl/immunology/NetMHCstabpan-1.0/Stability.txt"
COUNTS_URL = "https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/counts.xls"


def write(out, name, rows):
    path = os.path.join(out, name + ".jsonl.gz")
    with gzip.GzipFile(path, "wb", mtime=0) as f:  # mtime=0: byte-reproducible
        for r in rows:
            f.write((json.dumps(r, sort_keys=True) + "\n").encode())
    print("wrote", path, len(rows), "rows")


# ---- 1. transform: s = 2^(-t0/th)  (Rasmussen 2016, J Immunol 197:1517, Materials and Methods "ANN training") -------
def score(th, t0=1.0):
    return 0.0 if th == 0 else 2.0 ** (-t0 / th)


def inverse(s, t0=1.0):
    if s == 0:
        return 0.0
    if s == 1:
        return math.inf
    return -t0 / math.log2(s)


def transform_rows():
    rows = []
    for t0 in (0.5, 1.0, 2.0):
        for th in (0.0, 0.05, 0.1, 0.27, 0.5, 1.0, 2.0, 4.6393, 10.0, 50.0, 256.7):
            s = score(th, t0)
            rows.append({"t0": t0, "halfLifeHours": th, "score": s,
                         "inverse": None if math.isinf(inverse(s, t0)) else inverse(s, t0)})
    return rows


# ---- 2. consistency with the printed tool output ---------------------------------------------------------------------
# (Prediction, Thalf(h)) pairs exactly as printed by NetMHCstabpan 1.0 and quoted in mhctools 4.38.1 docstring/tests.
TOOL_PAIRS = [(0.075, 0.27), (0.226, 0.47), (0.210, 0.44), (0.171, 0.39), (0.000, 0.00)]


def consistency_rows():
    rows = []
    for pred, th_rep in TOOL_PAIRS:
        lo_s, hi_s = max(pred - 0.0005, 0.0), pred + 0.0005   # Prediction printed with 3 decimals
        lo_t, hi_t = inverse(lo_s), inverse(hi_s)             # monotone increasing in s
        ok = (lo_t - 0.005) <= th_rep <= (hi_t + 0.005)       # Thalf printed with 2 decimals
        assert ok, (pred, th_rep, lo_t, hi_t)
        rows.append({"prediction": pred, "thalfReported": th_rep, "thalfLow": lo_t, "thalfHigh": hi_t,
                     "recomputedFromPrediction": inverse(pred), "consistent": ok})
    return rows


# ---- 3. %Rank against a background ---------------------------------------------------------------------------------
def pct_rank(q, bg):
    return 100.0 * sum(1 for b in bg if b >= q) / len(bg)


def rank_rows():
    rng = random.Random(31)
    bg = [0.0 if rng.random() < 0.4 else round(math.exp(rng.gauss(-0.3, 1.2)), 2) for _ in range(200)]
    queries = [0.0, 0.05, 0.27, 1.0, 2.0, 5.0, 20.0, max(bg), max(bg) + 1.0]
    return [{"background": bg, "query": q, "percentRank": pct_rank(q, bg), "n": len(bg)} for q in queries]


# ---- 4. output parsing, reference = mhctools.parsing.parse_netmhcstabpan -------------------------------------------
DASH = "-" * 100
FIXTURES = {
    # mhctools/parsing.py docstring of parse_netmhcstabpan (netMHCstabpan 1.0 peptide mode)
    "peptide_mode_full": "\n".join([
        "# NetMHCstabpan version 1.0", "", "# Input is in PEPTIDE format", "",
        "HLA-A02:01 : Distance to traning data  0.000 (using nearest neighbor HLA-A02:01)", "",
        "# Rank Threshold for Strong binding peptides   0.500",
        "# Rank Threshold for Weak binding peptides   2.000", DASH,
        " pos      HLA         peptide         Identity       Prediction     Thalf(h) %Rank_Stab BindLevel", DASH,
        "    0  HLA-A*02:01   AAAAAAAAAA         PEPLIST      0.075       0.27      19.00", DASH, "",
        "Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1",
        "", DASH, ""]),
    # mhctools tests/test_netmhc_stabpan.py (FASTA-mode rows)
    "fasta_mode_three_rows": "\n".join([
        "# NetMHCstabpan version 1.0", DASH,
        " pos      HLA         peptide         Identity       Pred     Thalf(h) %Rank_Stab BindLevel", DASH,
        "    0  HLA-A*02:01    SIINFEKLL              p1      0.226       0.47      10.00",
        "    1  HLA-A*02:01    IINFEKLLA              p1      0.210       0.44      11.00",
        "    2  HLA-A*02:01    INFEKLLAA              p1      0.171       0.39      12.00", DASH]),
    "zero_half_life": "\n".join([
        "# NetMHCstabpan version 1.0", DASH,
        " pos      HLA         peptide    Identity   Prediction  Thalf(h) %Rank_Stab", DASH,
        "    0  HLA-A*02:01   AAAAAAAAAA   PEPLIST      0.000      0.00      99.00", DASH]),
    "error_unknown_allele": "# NetMHCstabpan version 1.0\nError. NOT_AN_ALLELE cannot be found in hla_pseudo list\n",
}


def parse_rows():
    try:
        from mhctools.parsing import parse_netmhcstabpan
        import mhctools
    except Exception as e:  # pragma: no cover
        print("mhctools not installed - parse rows skipped:", e)
        return None
    rows = []
    for name, text in FIXTURES.items():
        try:
            preds = parse_netmhcstabpan(text)
            recs = [{"offset": p.offset, "allele": p.allele, "peptide": p.peptide, "thalfHours": p.score,
                     "percentRank": p.percentile_rank, "identity": p.source_sequence_name} for p in preds]
            rows.append({"case": name, "stdout": text, "records": recs, "error": False,
                         "reference": "mhctools " + mhctools.__version__})
        except ValueError as ex:
            rows.append({"case": name, "stdout": text, "records": [], "error": True, "message": str(ex),
                         "reference": "mhctools " + mhctools.__version__})
    return rows


# ---- 5. published training set facts -------------------------------------------------------------------------------
def dataset_rows(stab_path, counts_path):
    raw = open(stab_path, "rb").read()
    lines = raw.decode().splitlines()
    assert lines[0].split() == ["HLA", "Pep", "Thalf"]
    recs = [l.split() for l in lines[1:] if l.strip()]
    per_allele = {}
    for a, _, _ in recs:
        per_allele[a] = per_allele.get(a, 0) + 1
    th = [float(r[2]) for r in recs]
    tool = {}  # counts.xls: "<group>\tHLA-A02:01\t<n>\t..." -> compare to HLA-A*02:01
    for l in open(counts_path, encoding="latin-1"):
        f = l.rstrip("\n").split("\t")
        for i, c in enumerate(f):
            if c.startswith("HLA-") and i + 1 < len(f) and f[i + 1].strip().isdigit():
                tool[c] = int(f[i + 1])
    def norm(a):  # HLA-A*02:01 -> HLA-A02:01
        return a.replace("*", "")
    mism = {a: (n, tool.get(norm(a))) for a, n in per_allele.items() if tool.get(norm(a)) != n}
    return [{"sha256": hashlib.sha256(raw).hexdigest(), "rows": len(recs), "alleles": len(per_allele),
             "uniquePeptides": len({r[1] for r in recs}), "allLength9": all(len(r[1]) == 9 for r in recs),
             "zeroHalfLife": sum(1 for x in th if x == 0.0), "floor0p1": sum(1 for x in th if x == 0.1),
             "minPositive": min(x for x in th if x > 0), "max": max(th), "perAlleleA0201": per_allele["HLA-A*02:01"],
             "countsXlsAllelesCompared": len(per_allele) - len(mism) if not mism else None,
             "countsXlsMismatches": mism, "firstRow": recs[0]}]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--fetch", action="store_true", help="download Stability.txt + counts.xls to --workdir")
    ap.add_argument("--workdir", default=".")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    write(a.out, "stability_transform", transform_rows())
    write(a.out, "stability_tool_consistency", consistency_rows())
    write(a.out, "stability_rank_cases", rank_rows())
    pr = parse_rows()
    if pr:
        write(a.out, "netmhcstabpan_output_parse", pr)
    sp, cp = os.path.join(a.workdir, "Stability.txt"), os.path.join(a.workdir, "counts.xls")
    if a.fetch:
        for url, p in ((STAB_URL, sp), (COUNTS_URL, cp)):
            req = urllib.request.Request(url, headers={"User-Agent": "Seqeron-review/1.0"})
            open(p, "wb").write(urllib.request.urlopen(req, timeout=90).read())
    if os.path.exists(sp) and os.path.exists(cp):
        write(a.out, "stability_dataset_stats", dataset_rows(sp, cp))


if __name__ == "__main__":
    main()
