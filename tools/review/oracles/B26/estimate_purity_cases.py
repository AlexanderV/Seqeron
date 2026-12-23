"""ONCO-IMMUNE-001 oracle: ESTIMATE absolute purity at the two ends of the cosine (the numbers of the TumorPurity tests).

For each universe size N the script builds one deterministic expression matrix with two samples over the same N genes:
  genes   : the 141 immune + 141 stromal ESTIMATE signature genes (CURRENT HGNC symbols, as estimate_inputs.py) followed by
            fillers F00000 .. F(N-283)
  sample "top"    : signature gene j (0..281) = 1000000 + j, filler i = i      (all signature genes above every filler)
  sample "bottom" : signature gene j = -1000000 - j, filler i = i              (all signature genes below every filler)
All values are distinct, so no tie rule is involved. The matrix is scored by estimate_oracle.R (base-R re-expression of the
ESTIMATE package: average-tie ranks, 10000*rank/N, rank^0.25 hit weights, integral of the running sum, purity
cos(0.6049872018 + 0.0001467884 * ESTIMATE) set to NA when negative, as ESTIMATE estimateScore() and tidyestimate estimate_score()).

N is chosen to reach the ends of the cosine, which no profile of a few hundred genes can (the score is bounded by about +-N):
  N = 4200  bottom : ESTIMATE score about -4120  -> purity about 1 (the cosine's maximum, no upper clamp is needed)
  N = 6200  top    : score about +6000           -> purity small and positive (just inside the domain)
  N = 8000  top    : score about +7800           -> cos < 0 -> NA (R)
  N = 16000 bottom : score about -15800          -> cos < 0 -> NA (R), the lower end
  N = 30000 top    : score about +29800          -> the cosine is periodic and positive again (R has no further guard; recorded, not tested)

usage: python3 estimate_purity_cases.py ImmuneAnalyzer.cs estimate_oracle.R
       (needs Rscript on the PATH; stdlib only; prints one line per (N, sample): stromal, immune, estimate, purity or NA at 17 digits)
"""
import os
import re
import subprocess
import sys
import tempfile

RENAMED = {"FYB": "FYB1", "WISP1": "CCN4", "GPR124": "ADGRA2", "LPPR4": "PLPPR4", "TXNDC3": "NME8", "ODZ4": "TENM4"}
CASES = [4200, 6200, 8000, 16000, 30000]


def default_list(src, name):
    i = src.index(name)
    j = src.index("};", i)
    return [RENAMED.get(g, g) for g in re.findall(r'"([^"]+)"', src[i:j])]


def main(cs_path, oracle_path):
    src = open(cs_path, encoding="utf-8").read()
    immune = default_list(src, "DefaultImmuneSignatureGenes = new[]")
    stromal = default_list(src, "DefaultStromalSignatureGenes = new[]")
    assert len(immune) == 141 and len(stromal) == 141
    signature = immune + stromal
    for n in CASES:
        genes = signature + ["F%05d" % i for i in range(n - len(signature))]
        top = [1000000 + j for j in range(len(signature))] + list(range(n - len(signature)))
        bottom = [-1000000 - j for j in range(len(signature))] + list(range(n - len(signature)))
        with tempfile.TemporaryDirectory() as tmp:
            expr = os.path.join(tmp, "expr.tsv")
            sets = os.path.join(tmp, "sets.tsv")
            out = os.path.join(tmp, "out.tsv")
            with open(expr, "w") as f:
                f.write("Gene\ttop\tbottom\n")
                for g, t, b in zip(genes, top, bottom):
                    f.write("%s\t%d\t%d\n" % (g, t, b))
            with open(sets, "w") as f:
                f.write("StromalSignature\tImmuneSignature\n")
                for a, b in zip(stromal, immune):
                    f.write(a + "\t" + b + "\n")
            env = dict(os.environ, LC_ALL="C")
            subprocess.run(["Rscript", oracle_path, expr, sets, out], check=True, env=env, stdout=subprocess.DEVNULL)
            for line in open(out).read().splitlines()[1:]:
                name, stromal_s, immune_s, est, pur, _, _ = line.split("\t")
                print("N=%d %-6s stromal=%s immune=%s estimate=%s purity=%s" % (
                    n, name, stromal_s.strip(), immune_s.strip(), est.strip(), pur.strip()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
