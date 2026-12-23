#!/usr/bin/env python3
"""
MHC-NN-001 percent-rank oracle (B26 audit round 1, WP6 / A1-10).

An INDEPENDENT numpy implementation of MHCflurry's per-allele percent-rank transform, written from the MHCflurry
source (openvax/mhcflurry 2.0.6 / 2.1.5 `percent_rank_transform.py::PercentRankTransform`; 2.5.45 / master
`histogram_percent_rank_transform.py::HistogramPercentRankTransform`, `percentile_calibration.py::read_percent_rank_entries`,
`class1_affinity_predictor.py::percentile_ranks / percent_rank_calibrated_allele / predict_to_dataframe`).
It never reads the C# port.  The two source files are byte-identical in `fit`, `transform`, `to_series`, `from_series`.

Dependencies: python3 stdlib + numpy only (mhcflurry itself is OPTIONAL and used only by --mhcflurry).
Deterministic; prints the numbers the C# tests lock.

Sub-commands
------------
  synthetic [--mhcflurry]      the small synthetic table of the C# tests: its `percent_ranks.csv` text (exactly as
                               `to_series().to_csv` writes it), every probe (index = searchsorted(edges, x), cdf[index],
                               result) and the equal-pseudosequence donor probes; with --mhcflurry the same numbers are
                               recomputed by the real `Class1AffinityPredictor.percentile_ranks` and compared.
  real --models DIR [--mhcflurry] [--rank-ic50 FLOAT ...]
                               the released `models_class1_pan.selected.20200610/models.combined`: structure of
                               percent_ranks.csv, the 9 cases of the [Explicit] C# test (numpy float64 ensemble IC50 ->
                               numpy transform; with --mhcflurry also the real `prediction` / `prediction_percentile`),
                               the equal-pseudosequence analysis, and a randomised comparison of the numpy transform with
                               the real one on 6417 alleles.
"""
import argparse
import csv
import importlib.util
import math
import os
import sys

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
BUNDLED_SEQUENCES = os.path.join(
    REPO, "src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/mhcflurry.allele_sequences.csv")


# ---------------------------------------------------------------------------------------------------------
# percent_rank_transform.py (2.0.6) == histogram_percent_rank_transform.py (2.5.45 / master), verbatim logic
# ---------------------------------------------------------------------------------------------------------
class PercentRankTransform(object):
    def __init__(self):
        self.cdf = None
        self.bin_edges = None

    def fit(self, values, bins):
        (hist, self.bin_edges) = np.histogram(values, bins=bins)
        self.cdf = np.ones(len(hist) + 3) * np.nan
        self.cdf[0] = 0.0
        self.cdf[1] = 0.0
        self.cdf[-1] = 100.0
        np.cumsum(hist * 100.0 / np.sum(hist), out=self.cdf[2:-1])
        assert not np.isnan(self.cdf).any()
        return self

    def indices(self, values):
        return np.searchsorted(self.bin_edges, values)          # side='left'

    def transform(self, values):
        values = np.asarray(values, dtype=float)
        indices = np.searchsorted(self.bin_edges, values)
        result = self.cdf[indices]
        result[np.isnan(values)] = np.nan                        # NaNs in input become NaNs in output
        return np.minimum(result, 100.0)

    def to_series_index(self):
        return [float("nan")] + [float(e) for e in self.bin_edges] + [float("nan")]

    @staticmethod
    def from_columns(index, column):
        """`from_series`: cdf = series.values, bin_edges = series.index.values[1:-1]."""
        result = PercentRankTransform()
        result.cdf = np.asarray(column, dtype=float)
        result.bin_edges = np.asarray(index, dtype=float)[1:-1]
        return result


def fmt(x):
    """pandas `to_csv` writes repr(float): empty cell for NaN."""
    return "" if isinstance(x, float) and math.isnan(x) else repr(float(x))


def read_percent_ranks_csv(path):
    """The released file: header `bin,<allele>...`; first and last `bin` cell empty (NaN).  Returns (index, {allele: cdf})."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        assert header[0] == "bin", header[:3]
        alleles = header[1:]
        index = []
        cols = [[] for _ in alleles]
        for row in reader:
            assert len(row) == len(header)
            index.append(float(row[0]) if row[0] != "" else float("nan"))
            for j in range(len(alleles)):
                cols[j].append(float(row[j + 1]))
    return np.array(index), {a: np.array(c) for a, c in zip(alleles, cols)}


def load_sequences(path):
    table = {}
    for line in open(path):
        line = line.rstrip("\n")
        if not line or line.startswith("#") or "," not in line:
            continue
        k, v = line.split(",", 1)
        if k == "allele":
            continue
        table[k] = v.strip()
    return table


def donor(allele, columns, sequences):
    """2.5.45 `percent_rank_calibrated_allele`: own column, else the first allele (sorted) with the same sequence that has one."""
    if allele in columns:
        return allele
    if allele not in sequences:
        return None
    for other in sorted(sequences):
        if sequences[other] == sequences[allele] and other in columns:
            return other
    return None


# ---------------------------------------------------------------------------------------------------------
# synthetic table (the C# tests embed exactly this CSV)
# ---------------------------------------------------------------------------------------------------------
SYN_EDGES = [1.0, 10.0, 100.0, 1000.0, 10000.0, 50000.0]          # 5 bins -> cdf has 5 + 3 = 8 entries
# one representative value per bin (geometric centre of the bin), counts per bin = the histogram of that allele
SYN_COUNTS = {
    "HLA-A*02:01": [10, 20, 30, 25, 15],      # sum 100: hist * 100 / 100 exact -> cumsum 10 30 60 85 100
    "HLA-B*07:02": [0, 0, 1, 4, 1],           # 100/6 steps: cumsum ends at 100.00000000000001 (stored > 100, as in the real file)
    "HLA-C*07:02": [0, 0, 1, 10, 1],          # 100/12 steps: cumsum ends at 99.99999999999999 (stored < 100, as HLA-B*07:02 of the real file)
    "HLA-A*24:05": [2, 2, 2, 2, 2],           # donor of HLA-A*24:02 (identical pseudosequence), 20 40 60 80 100
    "HLA-A*24:116": [5, 0, 0, 0, 5],          # a second column with the same pseudosequence: sorted order picks A*24:05
}
SYN_PROBES = [
    ("below the first edge", 0.5), ("exactly the first edge", 1.0), ("just above the first edge", 1.0000001),
    ("between edges 1 and 2", 5.0), ("exactly an interior edge (left insertion)", 10.0),
    ("just above an interior edge", 10.000001), ("inside bin 2", 50.0), ("exactly edge 3", 100.0),
    ("inside bin 4", 5000.0), ("exactly edge 5 (10000)", 10000.0),
    ("exactly the last edge", 50000.0), ("just above the last edge", 50000.000001), ("far above the last edge", 1e9),
    ("zero", 0.0), ("negative", -5.0), ("+Infinity", float("inf")), ("-Infinity", float("-inf")), ("NaN", float("nan")),
]
SYN_DONOR_QUERIES = [("HLA-A*24:02", 5.0), ("HLA-A*24:02", 50000.0), ("HLA-A*24:116", 5.0), ("HLA-A*24:05", 5.0)]
SYN_NO_TRANSFORM = ["HLA-A*01:01", "Not-An-Allele"]               # HLA-A*01:01 has a pseudosequence but no donor column


def synthetic_transforms():
    transforms = {}
    for allele, counts in SYN_COUNTS.items():
        values = []
        for b, n in enumerate(counts):
            values.extend([math.sqrt(SYN_EDGES[b] * SYN_EDGES[b + 1])] * n)       # strictly inside bin b
        transforms[allele] = PercentRankTransform().fit(np.array(values), bins=SYN_EDGES)
        assert list(np.histogram(values, bins=SYN_EDGES)[0]) == counts
    return transforms


def cmd_synthetic(a):
    transforms = synthetic_transforms()
    alleles = list(transforms)
    index = transforms[alleles[0]].to_series_index()
    print("# percent_ranks.csv text (pandas to_csv(index=True, index_label='bin') layout)")
    lines = ["bin," + ",".join(alleles)]
    n = len(transforms[alleles[0]].cdf)
    for i in range(n):
        lines.append(fmt(index[i]) + "," + ",".join(fmt(transforms[al].cdf[i]) for al in alleles))
    for l in lines:
        print("    " + l)
    print()
    sequences = load_sequences(BUNDLED_SEQUENCES)
    same = [x for x in sequences if sequences[x] == sequences["HLA-A*24:01"]]
    print("# bundled-table alleles with the pseudosequence of HLA-A*24:01:", ", ".join(sorted(same)[:6]), "...", len(same), "alleles")
    assert sequences["HLA-A*24:02"] == sequences["HLA-A*24:05"] == sequences["HLA-A*24:116"]
    assert sequences["HLA-A*01:01"] != sequences["HLA-A*24:02"]
    print()
    print("# probes: allele | case | x | index=searchsorted(edges, x) | cdf[index] | result=min(cdf[index], 100)")
    rows = []
    for allele in alleles:
        t = transforms[allele]
        for name, x in SYN_PROBES:
            idx = int(t.indices([x])[0])
            res = float(t.transform([x])[0])
            rows.append((allele, x, res))
            print("%-12s %-42s x=%-10s idx=%d cdf=%-22r result=%r" % (allele, name, x, idx, float(t.cdf[idx]), res))
    print()
    print("# donor probes (2.5.45 rule: own column, else first of sorted(same-sequence alleles) that has a column)")
    columns = set(alleles)
    for allele, x in SYN_DONOR_QUERIES:
        d = donor(allele, columns, sequences)
        print("%-12s x=%-8s donor=%-12s result=%r" % (allele, x, d, float(transforms[d].transform([x])[0])))
    for allele in SYN_NO_TRANSFORM:
        print("%-12s -> donor=%s (no transform: mhcflurry throw=True raises ValueError, throw=False returns NaN)"
              % (allele, donor(allele, columns, sequences)))
    print()
    print("# ensemble -> percentile with the embedded fixture networks (mhcflurry_single_net.bin, mhcflurry_skip_net.bin)")
    nn = load_nn_oracle()
    ftable = nn.load_allele_table(BUNDLED_SEQUENCES)
    test_data = os.path.join(REPO, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/Mhcflurry")
    single = nn.read_pack(os.path.join(test_data, "mhcflurry_single_net.bin"))[0]
    skip = nn.read_pack(os.path.join(test_data, "mhcflurry_skip_net.bin"))[0]
    for pep, allele in (("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-A*02:01"), ("NLVPMVATV", "HLA-A*02:01"),
                        ("SIINFEKL", "HLA-B*07:02")):
        i1, i2 = single.ic50(pep, ftable[allele]), skip.ic50(pep, ftable[allele])
        geo = math.sqrt(i1 * i2)
        t = transforms[allele]
        print("%-10s %-12s single=%-18.9f -> %-6r skip=%-18.9f -> %-6r geometric=%-18.9f -> %r" % (
            pep, allele, i1, float(t.transform([i1])[0]), i2, float(t.transform([i2])[0]), geo, float(t.transform([geo])[0])))
    if a.mhcflurry:
        import warnings
        warnings.filterwarnings("ignore")
        from mhcflurry import Class1AffinityPredictor
        from mhcflurry.percent_rank_transform import PercentRankTransform as RealTransform
        real = {}
        for allele, t in transforms.items():
            import pandas
            series = pandas.Series(t.cdf, index=t.to_series_index())
            real[allele] = RealTransform.from_series(series)
        predictor = Class1AffinityPredictor(
            allele_to_allele_specific_models={}, class1_pan_allele_models=[], allele_to_sequence=sequences,
            allele_to_percent_rank_transform=real)
        worst = 0.0
        compared = 0
        for allele in alleles:
            for _, x in SYN_PROBES:
                mine = float(transforms[allele].transform([x])[0])
                theirs = float(predictor.percentile_ranks([x], allele=allele)[0])
                if not (math.isnan(mine) and math.isnan(theirs)):
                    worst = max(worst, abs(mine - theirs))
                compared += 1
        for allele, x in SYN_DONOR_QUERIES:
            mine = float(transforms[donor(allele, columns, sequences)].transform([x])[0])
            theirs = float(predictor.percentile_ranks([x], allele=allele)[0])
            worst = max(worst, abs(mine - theirs))
            compared += 1
        print()
        print("mhcflurry %s: %d probes compared with Class1AffinityPredictor.percentile_ranks, worst |difference| = %.3g"
              % (__import__("mhcflurry").__version__, compared, worst))
        for allele in SYN_NO_TRANSFORM:
            try:
                predictor.percentile_ranks([5.0], allele=allele)
                print(allele, "-> no error")
            except Exception as e:                                           # noqa: BLE001 (oracle prints the type)
                print("%-14s throw=True  -> %s: %s" % (allele, type(e).__name__, str(e)[:90]))
            print("%-14s throw=False -> %s" % (allele, predictor.percentile_ranks([5.0], allele=allele, throw=False)))


# ---------------------------------------------------------------------------------------------------------
# real release
# ---------------------------------------------------------------------------------------------------------
REAL_CASES = [
    ("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-A*02:01"), ("NLVPMVATV", "HLA-A*02:01"),
    ("ELAGIGILTV", "HLA-A*02:01"), ("SIINFEKL", "HLA-B*07:02"), ("GILGF", "HLA-A*02:01"),
    ("GILGFVFTLTVPSER", "HLA-A*02:01"), ("FLRGRAYGL", "HLA-B*08:01"), ("YFYFYFYFY", "HLA-B*40:01"),
    ("SIINFEKL", "HLA-A*24:02"),          # no own column: borrows HLA-A*24:01's transform
]


def load_nn_oracle():
    spec = importlib.util.spec_from_file_location("mhc_nn_oracle", os.path.join(os.path.dirname(__file__), "mhc_nn_oracle.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cmd_real(a):
    index, columns = read_percent_ranks_csv(os.path.join(a.models, "percent_ranks.csv"))
    edges = index[1:-1]
    cdf = np.stack(list(columns.values()), axis=1)
    print("percent_ranks.csv: %d allele columns, %d rows, %d bin edges %r .. %r, strictly increasing=%s, NaN bin cells=%d (first and last row)"
          % (len(columns), len(index), len(edges), float(edges[0]), float(edges[-1]), bool(np.all(np.diff(edges) > 0)), int(np.isnan(index).sum())))
    assert np.isnan(index[0]) and np.isnan(index[-1]) and not np.isnan(edges).any()
    print("cdf: min %r max %r, rows 0/1 all 0.0: %s, last row all 100.0: %s, cdf[-2] in [%r, %r] (reachable above the last edge)"
          % (float(cdf.min()), float(cdf.max()), bool((cdf[0] == 0).all() and (cdf[1] == 0).all()), bool((cdf[-1] == 100).all()),
             float(cdf[-2].min()), float(cdf[-2].max())))
    d = np.diff(cdf, axis=0)
    print("cdf decreasing steps: %d columns with a negative step, worst step %r (the sentinel cdf[-1]=100 after cdf[-2]>100); steps below -1e-10: %d"
          % (int((d.min(axis=0) < 0).sum()), float(d.min()), int((d.min(axis=0) < -1e-10).sum())))
    print("searchsorted can return at most len(edges) = %d, i.e. cdf[-2]; cdf[-1] is a sentinel that is never read" % len(edges))
    sequences = load_sequences(os.path.join(a.models, "allele_sequences.csv"))
    bundled = load_sequences(BUNDLED_SEQUENCES)
    print("bundled table == release allele_sequences.csv:", bundled == sequences, "(%d rows)" % len(sequences))
    by_seq = {}
    for al, s in sequences.items():
        by_seq.setdefault(s, []).append(al)
    multi = [g for g in by_seq.values() if sum(1 for x in g if x in columns) > 1]
    print("pseudosequence groups with more than one percent-rank column: %d (so the donor choice is never ambiguous in this release)" % len(multi))
    no_col = [al for al in sequences if donor(al, columns, sequences) is None]
    own = sum(1 for al in sequences if al in columns)
    print("alleles in allele_sequences.csv: %d, with own column: %d, with a donor: %d, with no transform at all: %d (e.g. %s)"
          % (len(sequences), own, len(sequences) - own - len(no_col), len(no_col), no_col[:3]))
    print("columns missing from allele_sequences.csv:", sum(1 for al in columns if al not in sequences))

    nn = load_nn_oracle()
    nets = nn.load_models(a.models)
    ref = None
    if a.mhcflurry:
        import warnings
        warnings.filterwarnings("ignore")
        import mhcflurry
        from mhcflurry import Class1AffinityPredictor
        ref = Class1AffinityPredictor.load(a.models)
        print("mhcflurry", mhcflurry.__version__)
    print()
    print("# the cases of the [Explicit] C# test: numpy float64 ensemble IC50 -> numpy transform (own or donor column)")
    for pep, allele in REAL_CASES:
        ps = sequences[allele]
        per = [n.ic50(pep, ps) for n in nets]
        ic50 = math.exp(sum(math.log(v) for v in per) / len(per))
        d = donor(allele, columns, sequences)
        t = PercentRankTransform.from_columns(index, columns[d])
        pct = float(t.transform([ic50])[0])
        dist = float(np.min(np.abs(edges - ic50) / edges))
        line = "%-16s %-12s numpy ic50=%-20r donor=%-12s percentile=%-22r nearest-edge rel distance %.2e" % (pep, allele, ic50, d, pct, dist)
        if ref is not None:
            df = ref.predict_to_dataframe([pep], allele=allele, include_percentile_ranks=True, include_confidence_intervals=False)
            m_ic50, m_pct = float(df.prediction.iloc[0]), float(df.prediction_percentile.iloc[0])
            line += "\n%46smhcflurry ic50=%-20r percentile=%-22r |d percentile|=%.1e  rel d ic50=%.1e" % (
                "", m_ic50, m_pct, abs(pct - m_pct), abs(ic50 - m_ic50) / m_ic50)
        print(line)

    if ref is not None:
        print()
        rng = np.random.default_rng(20261223)
        loaded = ref.allele_to_percent_rank_transform                 # mhcflurry's own CSV reader + load-time renormalisation
        same = [al for al in columns if al in loaded]
        print("mhcflurry loaded %d transforms; %d of the %d raw columns keep their name (the rest are renamed by the mhcgnomes alias table at load)"
              % (len(loaded), len(same), len(columns)))
        hla_renamed = [al for al in columns if al.startswith("HLA-") and al not in loaded]
        print("HLA columns renamed at load (a query under the raw name is answered with another allele's column by mhcflurry):", hla_renamed)
        worst, compared = 0.0, 0
        for allele in same:
            x = np.concatenate([np.exp(rng.uniform(math.log(0.5), math.log(80000.0), size=300)),
                                edges[rng.integers(0, len(edges), size=50)], [np.nan, np.inf, -np.inf, 0.0, -1.0, 1.0, 50000.0]])
            mine = PercentRankTransform.from_columns(index, columns[allele]).transform(x)
            theirs = loaded[allele].transform(x)
            assert (np.isnan(mine) == np.isnan(theirs)).all()
            ok = ~np.isnan(mine)
            worst = max(worst, float(np.abs(mine[ok] - theirs[ok]).max()))
            compared += len(x)
        print("randomised: numpy transform vs the loaded HistogramPercentRankTransform, %d alleles, %d values (incl. every kind of edge case): worst |difference| = %.3g"
              % (len(same), compared, worst))
        hla = [al for al in same if al.startswith("HLA-")]
        worst2, compared2 = 0.0, 0
        for allele in rng.choice(hla, size=80, replace=False):
            x = np.exp(rng.uniform(math.log(0.5), math.log(80000.0), size=200))
            mine = PercentRankTransform.from_columns(index, columns[allele]).transform(x)
            theirs = ref.percentile_ranks(x, allele=allele)
            worst2 = max(worst2, float(np.abs(mine - theirs).max()))
            compared2 += len(x)
        print("randomised: numpy transform vs Class1AffinityPredictor.percentile_ranks, 80 HLA alleles, %d values: worst |difference| = %.3g"
              % (compared2, worst2))
        a2 = ref.percentile_ranks([5.0, 50.0, 5000.0], allele="HLA-A*24:02")
        print("HLA-A*24:02 (no own column) percentiles at 5/50/5000 nM:", a2.tolist(),
              " == HLA-A*24:01:", ref.percentile_ranks([5.0, 50.0, 5000.0], allele="HLA-A*24:01").tolist())
        for allele in ("HLA-A*02:01", "HLA-B*07:02"):
            xs = [0.5, 1.0, 49461.39154905531, 50000.0, 50000.0000001, 60000.0, np.inf, -np.inf, np.nan]
            print(allele, "probes", xs, "->", ref.percentile_ranks(xs, allele=allele).tolist())
    for x in a.rank_ic50 or []:
        print("x=%r:" % x, "HLA-A*02:01 ->", float(PercentRankTransform.from_columns(index, columns["HLA-A*02:01"]).transform([x])[0]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("synthetic")
    s.add_argument("--mhcflurry", action="store_true")
    s.set_defaults(fn=cmd_synthetic)
    r = sub.add_parser("real")
    r.add_argument("--models", required=True, help="models.combined directory of models_class1_pan.selected.20200610")
    r.add_argument("--mhcflurry", action="store_true")
    r.add_argument("--rank-ic50", type=float, nargs="*")
    r.set_defaults(fn=cmd_real)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
