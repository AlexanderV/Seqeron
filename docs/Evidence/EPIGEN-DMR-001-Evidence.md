# Evidence Artifact: EPIGEN-DMR-001

**Test Unit ID:** EPIGEN-DMR-001
**Algorithm:** Differentially Methylated Region (DMR) detection (tiling-window + Fisher's exact test, methylKit model)
**Date Collected:** 2026-06-13

---

## Online Sources

### methylKit paper (Akalin et al. 2012, Genome Biology) — PMC full text

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3491415/
**Retrieved by:** WebFetch of the PMC article (PMC3491415, the open-access copy of Genome Biology 2012, 13:R87), after a WebSearch for "methylKit differentially methylated region DMR definition Fisher exact test logistic regression methylation difference cutoff Akalin 2012".
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation, peer-reviewed) / 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **DMC/DMR definition (verbatim):** "a base/region would subsequently be classified as a differentially methylated cytosine (DMC) or region (DMR)" when the null hypothesis is rejected. A DMR is a genomic region of adjacent CpG sites that are differentially methylated.
2. **Per-site methylation level (verbatim):** methylation is computed as "the ratio of C/(C+T) at each base" — i.e. methylated cytosine reads over total covered reads.
3. **Default difference + q-value cutoff (verbatim):** "By default, it will extract bases/regions with a q-value <0.01 and %methylation difference >25%."
4. **Hyper vs hypo (verbatim):** "Users can specify if they want hyper-methylated bases/regions (bases/regions with higher methylation compared to control samples) or hypo-methylated bases/regions (bases/regions with lower methylation compared to control samples)." Hyper = higher methylation than control; hypo = lower.

### methylKit `tileMethylCounts` man page (al2na/methylKit, GitHub master)

**URL:** https://github.com/al2na/methylKit/blob/master/man/tileMethylCounts-methods.Rd
**Retrieved by:** WebFetch of the raw Rd man page on the al2na/methylKit GitHub master branch, after a WebSearch for "methylKit tileMethylCounts win.size 1000 step.size 1000 default".
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **Default tiling parameters (verbatim):** `win.size=1000`, `step.size=1000`, `cov.bases=0`, `mc.cores=1`.
2. **Function purpose (verbatim):** "The function summarizes methylated/unmethylated base counts over tilling windows accross genome."

### methylKit `getMethylDiff` / `get.methylDiff` source (diffMeth.R)

**URL:** https://rdrr.io/github/vd4mmind/methylkit/src/R/diffMeth.R
**Retrieved by:** WebFetch of the diffMeth.R source mirror, after the same tileMethylCounts WebSearch surfaced the diffMeth.R link.
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation source)

**Key Extracted Points:**

1. **Signature (verbatim):** `get.methylDiff(.Object, difference=25, qvalue=0.01, type="all")`.
2. **Hyper selection (verbatim R):** `.Object$qvalue<qvalue & (.Object$meth.diff) > difference`.
3. **Hypo selection (verbatim R):** `.Object$qvalue<qvalue & (.Object$meth.diff) < -1*difference`.
4. **Threshold is strict greater-than:** a region is hyper only if `meth.diff > 25`, hypo only if `meth.diff < -25` (default), AND `qvalue < 0.01`. `difference` is in percentage units (25 = 25 percentage points).

### methylKit `calculateDiffMeth` man page (al2na/methylKit, GitHub master)

**URL:** https://github.com/al2na/methylKit/blob/master/man/calculateDiffMeth-methods.Rd
**Retrieved by:** WebFetch of the raw Rd man page, after a WebSearch for 'methylKit calculateDiffMeth "Fisher's exact test" ... one sample per group ... no replicates'.
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **Test selection (verbatim):** "If there is one sample in each group, e.g. after applying the pooling samples, the Fisher's exact test will be applied for differential methylation." Corroborated by the user guide / search: no replicates (one sample per group) → Fisher's exact test; multiple samples per group → logistic regression.

### Fisher's exact test — Wikipedia (citing Fisher 1922/1935 primaries)

**URL:** https://en.wikipedia.org/wiki/Fisher's_exact_test
**Retrieved by:** WebFetch of the Wikipedia article, after a WebSearch for "Fisher's exact test two-sided p-value 2x2 contingency table hypergeometric distribution formula".
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary literature) — the hypergeometric formula is the primary mathematical definition.

**Key Extracted Points:**

1. **Hypergeometric probability of a single 2×2 table (verbatim):** `p = (a+b choose a)(c+d choose c)/(n choose a+c) = (a+b)! (c+d)! (a+c)! (b+d)! / (a! b! c! d! n!)`, for cells a,b,c,d with row sums (a+b),(c+d), column sums (a+c),(b+d), total n.
2. **Two-sided p-value rule (verbatim paraphrase):** "p-value by summing the probabilities for all tables with probabilities less than or equal to that of the observed table." Sum over all tables (same fixed margins) whose hypergeometric probability ≤ the observed table's probability.
3. **Worked example (verbatim cells + value):** table Studying = {Men 1, Women 9} (row total 10), Not-studying = {Men 11, Women 3} (row total 14), column totals 12/12, n=24. Single-table probability **p ≈ 0.001346076**. The most-extreme same-direction table has p ≈ 0.000033652; the one-tailed sum ≈ 0.001379728.

### B15 review (2026-12-23) — methylKit 1.40.0 source, SLIM and R oracle

**Opened / run:** Bioconductor release source tarball `methylKit_1.40.0.tar.gz` (https://bioconductor.org/packages/release/bioc/src/contrib/methylKit_1.40.0.tar.gz): `R/regionalize.R` (`tileMethylCounts`, `regionCounts`), `R/diffMeth.R` (`calculateDiffMeth`, `fast.fisher`, `p.adjusted`, `SLIMfunc`, `QValuesfun`, `getMethylDiff`); raw GitHub `DESCRIPTION`/`diffMeth.R` (al2na/methylKit master). R 4.3.3 (Ubuntu) was installed and the methylKit functions above were executed verbatim.

**Key Extracted Points (code, verbatim logic):**

1. **Fixed tiling grid:** `numTiles = floor((max.length - (win.size - step.size))/step.size) + 1`, windows `IRanges(start = 1 + 0:(numTiles-1)*step.size, width = win.size)` — anchored at coordinate 1, not at the first covered base.
2. **Per-sample pooling:** `regionCounts` sums `coverage`, `numCs`, `numTs` and counts covered bases per window per sample; `sum.dt[covered >= cov.bases]`.
3. **Unite before testing:** only windows present in both samples enter `calculateDiffMeth`; there is no zero-fill for a missing sample.
4. **meth.diff of pooled counts:** `100*(subst[,set1.Cs]/subst[,set1.Cs-1]) - 100*(subst[,set2.Cs]/subst[,set2.Cs-1])` = 100·C₂/cov₂ − 100·C₁/cov₁ (treatment − control, coverage-weighted) — not the mean of per-site differences.
5. **Test and adjustment:** `fast.fisher` (cut-down `fisher.test`, two-sided `relErr <- 1 + 10^(-7)`, `sum(d[d <= d[x - lo + 1] * relErr])`); q-values = `p.adjusted(fpval, method = adjust)` with default `adjust = "SLIM"` over all tested windows.
6. **Selection:** `getMethylDiff(difference = 25, qvalue = 0.01)`: `qvalue < qvalue & meth.diff > difference` (hyper), `< -difference` (hypo).
7. **SLIM:** Wang, Tuominen & Tsai (2011) Bioinformatics 27:225–231 (`SLIMfunc(rawp, STA = .1, Divi = 10, Pz = 0.05, B = 100)`, `QValuesfun`): with few p-values π₀ collapses to 0 (R: `p.adjusted(0.3, "SLIM") = 0`).

**Reference numbers (R):** `fast.fisher(matrix(c(1,11,9,3),2))$p.value = 0.0027594561852200836` (two-sided; the 0.001346076 of the Wikipedia example is the single-table probability); `[[0,60],[60,0]]` → 2.070073888186974e-35; `[[12,108],[108,12]]` → 2.4754282622101551e-39; unequal-coverage window `[[3,101],[61,43]]` → p 3.6466375229738988e-20, meth.diff 0.55769230769230771. Full 160-window dataset: 74 tested windows, SLIM π₀ = 0.32432432432432584, 15 windows called (tiles 8, 20, 24, 32, 40, 44, 76, 80, 84, 88, 92, 100, 112, 124, 144); BH calls the same 15.


---

### B15 review (A7/A8) — replicate regime and one-sample options

**Opened:** methylKit 1.40.0 source (`R/diffMeth.R`: `logReg`, `estimatePhi`, `estimateShrinkageMN`, `.calculateDiffMeth`, `.checksCalculateDiffMeth`, `p.adjusted`, `midPval`, `getMethylDiff`; `R/backbone.R`: `unite`, `.CpG.dinuc.unify`; `R/regionalize.R`: `tileMethylCounts`, `regionCounts`); limma 4.0.1 source (bioconductor.org: `squeezeVar.R`, `fitFDist.R`, `fitFDistUnequalDF1.R`); qvalue 2.46.0 source (`pi0est.R`, `qvalue.R`); R 4.3.3 source (cran.r-project.org: `smspline.R`, `sbart.c`, `sgram.f`, `stxwx.f`, `sslvrg.f`, `optimize.c`).

**Oracle:** those functions executed unmodified in R 4.3.3 (tile/unite transcribed; destrand via `.CpG.dinuc.unifyOld`, the base-R form of `.CpG.dinuc.unify`) on five synthetic datasets (3v3, 2v2, 1v1, 2v1, CpG dyads) with all-unmethylated, all-methylated, completely separated and partly missing windows. Committed: `tests/.../TestData/Epigenetics/methylkit_dmr_sites.tsv`, `methylkit_dmr_expected.tsv`, `methylkit_padjust_oracle.tsv`.

**Behaviours reproduced:** χ² uses 1 df; the F test only when φ > 1; `smooth.spline` returns the fit of the last evaluated (not the best) spar, which changes qvalue's π0 by ~1e-5. Where `logReg` itself errors (no residual degree of freedom, φ = NaN) p = 1.

### B15 review (R2-A9) — context stratification

**Opened:** methylKit 1.40.0 `R/backbone.R` (`methRead`: `pipeline = "bismarkCytosineReport"` requires `context` in CpG/CHG/CHH and `.procBismarkCytosineReport` keeps only the rows `df[,6] == context`, i.e. one context per methylRaw object) and `R/processBismarkAln.R` (`read.context` = CpG/CHG/CHH/none); the downstream pipeline sources are those of F38/F39. **Oracle:** `methylkit_dmr_context_simulate.R` runs methylKit's `fast.fisher`, `p.adjusted` (SLIM) with tiling/unite on each single-context subset of a mixed-context profile (3 contexts × 2 samples, overlapping positions across contexts); committed `methylkit_dmr_context_sites.tsv` / `methylkit_dmr_context_expected.tsv`. The 3v3 replicate regime is verified through the existing `r33_default` oracle with CHG/CHH decoy sites.

### B15 review (R3-A6) — filterByCoverage and normalizeCoverage

**Opened:** the Bioconductor release tarball `bioconductor.org/packages/release/bioc/src/contrib/methylKit_1.40.0.tar.gz` (plain R sources): `R/backbone.R` `filterByCoverage,methylRaw` (`if(is.numeric(lo.perc)){lo.count=quantile(data$coverage,lo.perc/100)}`, `hi.perc` likewise; `data[data$coverage>=lo.count,]`, `data[data$coverage<hi.count,]`) and `R/normalizeCoverage.R` (`sc.fac=max(x)/x`; `coverage=round(sc.fac[i]*coverage)`; `numCs=round(coverage*fCs)`; `numTs=round(coverage*fTs)`); raw.githubusercontent `R/normalizeCoverage.R` (same). The methylKit package itself is not installed (Bioconductor dependency tree), so the function bodies were transcribed line for line and run in R 4.3.3. **Oracle:** `methylkit_coverage_simulate.R` -> `methylkit_coverage_{sites,filter_expected,normalize_expected,dmr_median_expected,dmr_mean_expected}.tsv`.

## Documented Corner Cases and Failure Modes

### From methylKit (tileMethylCounts / calculateDiffMeth)

0. **Window covered in one sample only:** not tested (`unite` keeps windows present in both samples) — B15 review.
1. **Empty input:** With no covered positions there are no tiles and no DMRs — the function yields an empty result set.
2. **Sparse tile (low coverage):** `cov.bases` filters tiles with too few covered bases; default `cov.bases=0` keeps all tiles. A tile must contain at least one informative cytosine to be tested.
3. **One sample per group:** Fisher's exact test is applied. With replicates, logistic regression is used (`FindDMRsWithReplicates`).

### From Fisher's exact test (Wikipedia / primary)

1. **Zero-coverage group:** If one group has no reads in a window (row total 0), the 2×2 table is degenerate and the exact two-sided p-value is 1.0 (`FisherExactTwoSidedPValue`); in the DMR pipeline such a window is not covered in that sample and is not tested at all (methylKit `unite`).
2. **Identical proportions / zero marginal:** When a row or column total is 0, or both groups have identical methylated/unmethylated counts producing the only feasible table, p = 1.0.

---

## Test Datasets

### Dataset: Fisher's exact test worked example (Wikipedia, "studying by gender")

**Source:** Fisher's exact test, Wikipedia (citing Fisher 1922/1935). https://en.wikipedia.org/wiki/Fisher's_exact_test

| Parameter | Value |
|-----------|-------|
| a (Studying, Men) | 1 |
| b (Studying, Women) | 9 |
| c (Not-studying, Men) | 11 |
| d (Not-studying, Women) | 3 |
| n | 24 |
| Single-table hypergeometric probability p | ≈ 0.001346076 |

This dataset validates the hypergeometric single-table probability used inside the Fisher's exact p-value computation.

### Dataset: DMR window — hyper-methylated, derived from methylKit model

**Source:** methylKit semantics (C/(C+T) per base; meth.diff = group2% − group1%; Fisher exact 2×2 of pooled methylated/unmethylated counts).

| Parameter | Value |
|-----------|-------|
| Group1 (control) per site level / coverage | 0.0 / 20 (all sites) |
| Group2 (treatment) per site level / coverage | 1.0 / 20 (all sites) |
| Pooled 2×2 table (3 sites) | methylated: g1=0, g2=60; unmethylated: g1=60, g2=0 |
| meth.diff (group2% − group1%) | +100 (percentage points) |
| Classification | Hyper-methylated (meth.diff > 25, q < 0.01) |
| Two-sided Fisher exact p | ≈ 0 (the only equally/more extreme table is the observed; complete separation) |

---

## Assumptions

0. **(B15) Superseded text below:** the unweighted mean of per-site differences, the greedy data-anchored window and the zero-fill of missing samples described in earlier revisions of this unit were defects against the methylKit code above and were replaced by the pooled-count `meth.diff`, the fixed grid and `unite`.
1. **ASSUMPTION: Per-window pooling of single-sample sites into one 2×2 table.** methylKit's Fisher path operates on per-base coverage counts; this unit pools the covered cytosines inside a tiling window into one 2×2 table (sum of methylated reads vs sum of unmethylated reads, each group) and applies Fisher's exact test to the window. This mirrors `tileMethylCounts` (sum counts over the window) followed by Fisher's exact on the tiled counts; it is the documented methylKit tile→test pipeline, so it is treated as evidence-backed rather than a free assumption.
2. **ASSUMPTION: numC and numT are derived from `MethylationLevel × Coverage` and `(1 − MethylationLevel) × Coverage`, rounded to the nearest integer.** The repository `MethylationSite` stores a fractional level and an integer coverage rather than raw C/T counts; reconstructing integer counts is required to build the 2×2 table. methylKit stores numCs/numTs directly; the rounding is a representation detail, not a change to the C/(C+T) definition.

---

## Recommendations for Test Coverage

1. **MUST Test:** Hyper-methylated window (group2 fully methylated, group1 fully unmethylated) is reported with positive meth.diff and "Hypermethylated" annotation — Evidence: methylKit getMethylDiff hyper rule (`meth.diff > difference`) and hyper="higher methylation than control".
2. **MUST Test:** Hypo-methylated window (group2 unmethylated, group1 methylated) is reported with negative meth.diff and "Hypomethylated" annotation — Evidence: methylKit getMethylDiff hypo rule (`meth.diff < -difference`).
3. **MUST Test:** A window whose absolute meth.diff is at/under the cutoff is NOT reported (strict `>` threshold) — Evidence: methylKit `meth.diff > difference` (strict).
4. **MUST Test:** Tiling boundary — sites farther apart than win.size fall into separate windows — Evidence: tileMethylCounts win.size=1000, step.size=1000.
5. **MUST Test:** Fisher's exact single-table hypergeometric probability matches the Wikipedia worked example (a=1,b=9,c=11,d=3 → ≈0.001346076) — Evidence: Wikipedia hypergeometric formula + worked value.
6. **MUST Test:** Empty input → no DMRs — Evidence: methylKit empty-tile behavior.
7. **SHOULD Test:** Window with fewer covered sites than `minCpGCount` is not reported — Rationale: a DMR is a region of *adjacent* CpG sites; methylKit's `cov.bases` / region definition requires multiple sites.
8. **SHOULD Test:** Degenerate group (zero coverage in one group within a window) → p-value 1.0, not reported — Rationale: Fisher exact on a degenerate margin.
9. **COULD Test:** Determinism — same inputs yield identical DMR list and ordering by start position — Rationale: deterministic tiling.

---

## References

1. Akalin A, Kormaksson M, Li S, Garrett-Bakelman FE, Figueroa ME, Melnick A, Mason CE. (2012). methylKit: a comprehensive R package for the analysis of genome-wide DNA methylation profiles. Genome Biology 13:R87. https://doi.org/10.1186/gb-2012-13-10-r87 (full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC3491415/)
2. methylKit reference manual — `tileMethylCounts`, `calculateDiffMeth`, `getMethylDiff` methods. al2na/methylKit, GitHub. https://github.com/al2na/methylKit/blob/master/man/tileMethylCounts-methods.Rd ; https://github.com/al2na/methylKit/blob/master/man/calculateDiffMeth-methods.Rd ; diffMeth.R: https://rdrr.io/github/vd4mmind/methylkit/src/R/diffMeth.R
3. Fisher's exact test (hypergeometric probability of a 2×2 table, two-sided p-value, worked example). Wikipedia, citing Fisher RA (1922, 1935). https://en.wikipedia.org/wiki/Fisher's_exact_test

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-12-23**: B15 review — methylKit source/R oracle added (tiling grid, `unite`, pooled `meth.diff`, `fast.fisher`, SLIM q-values).
- **2026-12-25**: B15 audit R2-A9 — `DmrOptions.Context` (methRead `context`) with R oracle.
- **2026-12-26**: B15 audit R3-A7.4 — `MinCpGCount` default 0 (= methylKit `cov.bases`). **Opened:** `raw.githubusercontent.com/al2na/methylKit/master/R/regionalize.R` (`regionCounts(object, regions, cov.bases = 0, ...)`, `tileMethylCounts(object, win.size = 1000, step.size = 1000, cov.bases = 0, ...)`, `sum.dt <- sum.dt[sum.dt$covered >= cov.bases, ]`). Oracle: `methylkit_dmr_covbases0_simulate.R` (R 4: methylKit's tile/unite rule + `fisher.test` + `p.adjust(BH)`; methylKit itself is not installable offline), 35 united windows. The repository default 3 ("a region needs adjacent CpGs", Akalin 2012) was unsourced and is now the explicit option value.
- **2026-12-27**: B15 audit R3-A6 — `FilterByCoverage`, `NormalizeCoverage`, `DmrOptions` coverage options (methylKit 1.40.0 `filterByCoverage` / `normalizeCoverage`) with R oracle.
- **2026-12-30**: B15 audit R6-A6 — `PercentMethylation`, `GetCorrelation`, `DiffMethPerChromosome`, `ClusterSamples`, `PcaSamples`, `MethSeg` (+ `MethSegToBed`). **Opened:** methylKit 1.40.0 sources (`R/backbone.R`, `R/clusterSamples.R`, `R/pcaSamples.R`, `R/diffMeth.R`, `R/methSeg.R`; Bioconductor, GPL-2), fastseg 1.48.0 (`R/fastseg.R`, `src/segment.cpp`, `src/segmentCyberT.cpp`; LGPL >= 2), mclust 6.1.4 (`R/mclust.R`, `src/mclust.f`; GPL >= 2), rtracklayer `export.bed`; all executed in R 4.3.3 with methylKit 1.28.0 as oracle. Result: `fastseg()` supplies `eps = 0` (not the quantile of `segmentGeneral`); R `dist(method = "canberra")` uses the denominator `|x| + |y|`.

