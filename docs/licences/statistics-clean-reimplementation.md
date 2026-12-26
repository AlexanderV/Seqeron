# Clean re-implementation of p-value adjustment, q-values, variance squeezing and Brent minimisation

These members of `StatisticsHelper` were written without reading the source code of R, limma, edgeR, qvalue or any
other GPL/LGPL program, without the repository history, and without `docs/Validation/**` or `docs/Evidence/**`.
R, limma and qvalue were run only as black boxes, to obtain numbers; their help pages were read as documentation.

## Sources per member

| Member (file) | Sources |
|---|---|
| `AdjustPValues` (`StatisticsHelper.PValueAdjustment.cs`) | Holm 1979; Hochberg 1988; Hommel 1988; Benjamini & Hochberg 1995; Benjamini & Yekutieli 2001; closed testing (Marcus, Peritz & Gabriel 1976) with Simes' 1986 test. The treatment of missing values (NaN) and the parity were checked on output of R `p.adjust`. |
| `StoreyPi0`, `StoreyQValues` (`StatisticsHelper.QValue.cs`) | Storey & Tibshirani 2003; `?pi0est`, `?qvalue`, `?smooth.spline`; de Boor's B-spline recursion and derivative formula; the penalised criterion (Green & Silverman 1994). Numbers from qvalue 2.34.0 and R 4.3.3 `smooth.spline`. |
| `VariancePrior`, `EstimateVariancePrior` (`StatisticsHelper.VarianceSqueezing.cs`) | Smyth 2004; Phipson et al. 2016; `?squeezeVar`, `?fitFDist`, `?fitFDistUnequalDF1` (limma 3.58.1 and 4.0.1); Abramowitz & Stegun 26.6.1. Numbers from limma 3.58.1 and 4.0.1. The edgeR v4 paper (Chen, Chen, Lun, Baldoni & Smyth 2025) was consulted; it does not describe the algorithm. |
| `ROptimize` (`StatisticsHelper.BrentMinimizer.cs`) | Brent 1973; Netlib `fmm/fmin.f` (public domain); evaluation points of R `optimize` traced through the function passed to it. |

## Facts that no document states, measured on program output

* `smooth.spline` (19 points): the reported `ratio` is reproduced by traces over coefficients 3 … n_k − 3 with a weight of
  0.333, not 1/3, on the product of the two increments in the penalty integral (solved for from `ratio`: 0.3330000000 at
  n = 8, 19, 33, 45). The fit is that of the last `spar` evaluated.
  **Disclosure:** the author (a language model) had a prior recollection that R's Fortran uses a trimmed trace and a
  constant .3330; this guided the hypotheses, which were then established from output. No source was opened.
* `fitFDistUnequalDF1`: weights 1/ψ′(d/2); d₀ = 2u/(1 − u) with u searched on [0.5, 0.9998]; df below 0.01 ignored; zero
  variances floored at 10⁻¹² of the median positive variance.
* `fitFDist` path: df up to 10⁻¹⁵ ignored; variances floored at 10⁻⁵ of their median.

## Versions

limma 3.58.1 has no `fitFDistUnequalDF1` and uses the moment estimator for every input. From limma 3.61.8
`squeezeVar(legacy = NULL)` uses `fitFDistUnequalDF1` when the degrees of freedom differ. `EstimateVariancePrior` follows
that newer default for differing df (checked on 4.0.1) and the moment estimator for equal df (identical in both).
