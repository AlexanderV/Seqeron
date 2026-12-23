"""Reference values for designs with covariates or more than two groups, contrasts, the likelihood-ratio test and fold-change shrinkage
of TRANS-DIFF-001 (TranscriptomeAnalyzer.FitCountModel). PyDESeq2 0.7.0 (MIT licence) and statsmodels 0.15.0.

  python3 diff_design_oracle.py write DIR      write the simulated designs: DIR/<kind><seed>.counts.tsv (genes x samples) and
                                               DIR/<kind><seed>.meta.tsv (batch, condition, age of every sample)
  Rscript diff_design_oracle.R DIR             DESeq2 values of every design, see that script
  python3 diff_design_oracle.py pydeseq2 DIR   the same columns without the normal prior, with the Cauchy prior: DIR/*.py.tsv
  python3 diff_design_oracle.py lrt DIR        DIR/*.lrt.tsv: likelihood-ratio statistic of the intercept-only reduced model, fitted by
                                               statsmodels with the dispersions of DIR/*.r.tsv and the counts of DIR/*.used.tsv

Kinds: groups (~condition, 3 x 4), few (~condition, 3 x 2), many (~condition, 3 x 8, with count outliers), batch (~batch + condition,
unbalanced), age (~age + condition), cross (~batch * condition with two conditions, 4 x 3).
"""
import sys, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

KINDS = ["groups", "few", "many", "batch", "age", "cross"]
FORMULA = {"groups": "~condition", "few": "~condition", "many": "~condition", "batch": "~batch + condition",
           "age": "~age + condition", "cross": "~batch + condition + batch:condition"}
REDUCED = {"groups": "~1", "few": "~1", "many": "~1", "batch": "~batch", "age": "~age", "cross": "~batch + condition"}


def simulate(kind, seed, genes=60):
    rng = np.random.default_rng([KINDS.index(kind), seed])
    if kind == "batch":
        batch, condition = np.array(list("xxxxxxyyyyyyyy")), np.array(list("aabbbcaaabbccc"))
    elif kind == "cross":
        batch, condition = np.repeat(list("xxyy"), 3), np.repeat(list("abab"), 3)
    else:
        size = {"groups": 4, "few": 2, "many": 8, "age": 4}[kind]
        condition = np.repeat(list("abc"), size); batch = np.array(["x"] * len(condition))
    samples = len(condition)
    age = np.round(rng.normal(0, 1, samples), 2)
    mean = np.exp(rng.normal(4, 1.8, genes)); dispersion = (.05 + 3 / mean) * np.exp(rng.normal(0, .5, genes))
    log = np.zeros((genes, samples))
    for values, levels in ((condition, "bc"), (batch, "y")):
        for level in levels:
            log += np.outer(np.where(rng.random(genes) < .2, rng.normal(0, 1.2, genes), 0), values == level)
    log += np.outer(rng.normal(0, .3, genes), age) * (kind == "age")
    mu = mean[:, None] * np.exp(log + rng.normal(0, .3, samples)); r = 1 / dispersion[:, None]
    counts = rng.negative_binomial(r, r / (r + mu)).astype(int)
    if kind in ("groups", "many"):
        for g in rng.choice(genes, 2, False):
            counts[g, rng.integers(samples)] += int(mean[g] * 30 + 200)
    counts[0, condition != "a"] = 0  # both compared levels without reads
    return counts, pd.DataFrame({"batch": batch, "condition": condition, "age": age}, index=[f"s{j}" for j in range(samples)])


def pydeseq2(counts, meta, kind):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    dds = DeseqDataSet(counts=pd.DataFrame(counts.T, index=meta.index, columns=[f"g{i}" for i in range(len(counts))]),
                       metadata=meta, design=FORMULA[kind], quiet=True)
    dds.deseq2()
    last = "b" if kind == "cross" else "c"
    columns = []
    names = list(dds.obsm["design_matrix"].columns)
    main = next(n for n in names if n.startswith("condition") and f"T.{last}" in n and ":" not in n)
    unit = np.eye(len(names))[names.index(main)]
    second = unit if kind == "cross" else unit - np.eye(len(names))[names.index(main.replace(f"T.{last}", "T.b"))]
    for contrast in (unit, second):
        s = DeseqStats(dds, contrast=contrast, alpha=.1, quiet=True); s.summary(); r = s.results_df
        columns += [r["log2FoldChange"], r["lfcSE"], r["pvalue"], r["padj"]]
    s = DeseqStats(dds, contrast=unit, alpha=.1, quiet=True, reduced=REDUCED[kind]); s.summary(); r = s.results_df
    columns += [r["stat"], r["pvalue"], r["padj"]]
    s = DeseqStats(dds, contrast=unit, alpha=.1, quiet=True); s.summary()
    if dds.var["replaced"].any():  # lfc_shrink reads the original counts, whose outlier the fitted model does not have
        refitted = dds.counts_to_refit
        used = np.array(dds.X); used[:, dds.var_names.get_indexer(refitted.var_names)] = refitted.X
        dds.X = used
    variance = s._fit_prior_var(coeff_idx=names.index(main)); s.lfc_shrink(coeff=main); r = s.results_df
    scale = min(np.sqrt(variance), 1) / np.log(2)
    columns += [r["log2FoldChange"], r["lfcSE"], np.full(len(r), scale), dds.var["replaced"].astype(float)]
    return np.c_[r["baseMean"], dds.var["dispersions"], np.array(columns, float).T]


def intercept_only_lrt(counts, meta, kind, dispersion, size_factors):
    import statsmodels.api as sm
    from formulaic import model_matrix
    out = []
    for k, a in zip(counts, dispersion):
        if not k.any() or np.isnan(a):
            out.append(np.nan); continue
        fits = [sm.GLM(k, np.asarray(x, float), family=sm.families.NegativeBinomial(alpha=a), offset=np.log(size_factors)).fit(
            tol=1e-13, maxiter=500) for x in (model_matrix(FORMULA[kind], meta), np.ones((len(k), 1)))]
        out.append(2 * (fits[0].llf - fits[1].llf))
    return np.array(out)


if __name__ == "__main__":
    mode, directory = sys.argv[1:3]
    if mode == "write":
        for kind in KINDS:
            for seed in range(20):
                counts, meta = simulate(kind, seed, 800 if seed == 19 else 60)
                np.savetxt(f"{directory}/{kind}{seed:02d}.counts.tsv", counts, "%d", "\t")
                meta.to_csv(f"{directory}/{kind}{seed:02d}.meta.tsv", sep="\t", index=False)
    for file in sorted(glob.glob(f"{directory}/*.counts.tsv")) if mode != "write" else []:
        base = file[:-len(".counts.tsv")]; kind = base.split("/")[-1][:-2]
        counts, meta = np.loadtxt(file, dtype=int), pd.read_csv(base + ".meta.tsv", sep="\t")
        meta.index = [f"s{j}" for j in meta.index]
        if mode == "pydeseq2":
            np.savetxt(base + ".py.tsv", pydeseq2(counts, meta, kind), "%.12g", "\t")
        elif REDUCED[kind] == "~1":
            r = np.genfromtxt(base + ".r.tsv"); counts = np.loadtxt(base + ".used.tsv")
            np.savetxt(base + ".lrt.tsv", intercept_only_lrt(counts, meta, kind, r[:, 1], np.loadtxt(base + ".sf.tsv")), "%.12g")
