"""Reference values for the negative binomial model of TRANS-DIFF-001 from PyDESeq2 (MIT licence; pip install pydeseq2,
values locked in the tests: 0.7.0).

  python3 diff_count_model_oracle.py           print the data sets and values locked in the unit tests
  python3 diff_count_model_oracle.py DIR       also write 5 random designs to DIR/<name>.in.tsv (genes x samples) and
                                               DIR/<name>.out.tsv (baseMean, log2FC, SE, dispersion, p, padj)

The two locked data sets have no gene whose likelihood optimiser stops at the lower dispersion bound although the likelihood is
higher elsewhere. That happens in PyDESeq2 for a few genes of most random designs and shifts the common trend and prior a
little; `check_bound` prints an example (gene of counts 172 67 39 / 7 2 4). Of the 120 designs simulate(default_rng(seed), ...)
with seed 1..60 and the two shapes below, 114 agree with Seqeron to 5e-5 in every p-value. The
others (largest difference of a p-value 0.003 to 0.21): seeds 4, 31, 50, 52
(3v3) have a gene whose dispersion is 1e-8 in one and about 1e-6 in the other program, on either side of the limit for the prior;
26 (3v3) has a gene stopped at the bound; in 59 (3v3) PyDESeq2 ends at a constant trend of lower likelihood.
"""
import sys, warnings
import numpy as np, pandas as pd
from scipy.stats import nbinom
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings("ignore")


def simulate(rng, n1, n2, genes, outliers):
    mu = np.exp(rng.normal(4, 1.8, genes)); disp = (0.05 + 3 / mu) * np.exp(rng.normal(0, .5, genes))
    lfc = np.where(rng.random(genes) < .15, rng.normal(0, 1.5, genes), 0); sf = np.exp(rng.normal(0, .3, n1 + n2))
    mean = mu[:, None] * sf * np.exp(np.outer(lfc, np.r_[np.zeros(n1), np.ones(n2)])); r = 1 / disp[:, None]
    counts = rng.negative_binomial(r, r / (r + mean)).astype(int)
    for g in rng.choice(genes, outliers, False):
        counts[g, rng.integers(n1 + n2)] += int(mu[g] * 30 + 200)
    return counts


def deseq(counts, n1, alpha):
    m = counts.shape[1]
    meta = pd.DataFrame({"c": ["a"] * n1 + ["b"] * (m - n1)}, index=[f"s{i}" for i in range(m)])
    dds = DeseqDataSet(counts=pd.DataFrame(counts.T, index=meta.index, columns=[f"g{i}" for i in range(len(counts))]),
                       metadata=meta, design="~c", quiet=True, refit_cooks=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["c", "b", "a"], alpha=alpha, quiet=True); stats.summary()
    r = stats.results_df
    return dds, np.c_[r["baseMean"], r["log2FoldChange"], r["lfcSE"], dds.var["dispersions"], r["pvalue"], r["padj"]]


def check_bound():
    counts, mean = np.array([172, 67, 39, 7, 2, 4]), np.repeat([278 / 3, 13 / 3], 3)
    def loglik(a):
        w = mean / (1 + a * mean)
        return nbinom.logpmf(counts, 1 / a, 1 / (1 + a * mean)).sum() - .5 * np.log(w[:3].sum() * w[3:].sum())
    grid = np.exp(np.linspace(np.log(1e-8), np.log(10), 20001)); v = [loglik(a) for a in grid]
    print("size factors 1: argmax", grid[int(np.argmax(v))], "gain over 1e-6", max(v) - loglik(1e-6))


if __name__ == "__main__":
    check_bound()
    for name, seed, n1, n2, genes, outliers in [("3v3", 3, 3, 3, 60, 1), ("8v7", 12, 8, 7, 40, 2)]:
        counts = simulate(np.random.default_rng(seed), n1, n2, genes, outliers)
        dds, out = deseq(counts, n1, .1)
        print(name, "size factors", dds.obs["size_factors"].tolist(), dict(dds.uns.get("trend_coeffs", {})), dds.uns["prior_disp_var"])
        for c, o in zip(counts, out):
            print(" ".join(map(str, c)), "|", " ".join(f"{v:.10g}" for v in o))
    if len(sys.argv) == 2:
        rng = np.random.default_rng(1)
        for name, n1, n2, genes, outliers in [("3v3", 3, 3, 3000, 0), ("3v3out", 3, 3, 1500, 20), ("8v8out", 8, 8, 1500, 30),
                                              ("4v9out", 4, 9, 1000, 20), ("2v2", 2, 2, 800, 0)]:
            counts = simulate(rng, n1, n2, genes, outliers); _, out = deseq(counts, n1, .1)
            np.savetxt(f"{sys.argv[1]}/{name}.in.tsv", counts, "%d", "\t"); np.savetxt(f"{sys.argv[1]}/{name}.out.tsv", out, "%.17g", "\t")
