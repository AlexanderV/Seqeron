# Differentially Methylated Regions (DMR)

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-DMR-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Complete (methylKit single-sample and replicate regimes) |
| Last Reviewed | 2026-12-23 (B15 review) |

## 1. Overview

A Differentially Methylated Region (DMR) is a genomic interval of adjacent CpG sites whose DNA-methylation level differs between two samples or conditions [1]. This algorithm compares two single-sample methylation profiles with the methylKit pipeline [1][2][4]: the genome is tiled into fixed, non-overlapping windows; per sample the methylated/unmethylated read counts of each window are pooled; windows covered in both samples are tested with a two-sided Fisher's exact test, the p-values are adjusted (SLIM, the methylKit default, or Benjamini–Hochberg) and a window is called when q < 0.01 and |methylation difference| > 25 %. It is specification-driven (the methylKit rules, defaults and statistics are reproduced and cross-checked against the original R code), not heuristic. Use it to locate hyper- and hypo-methylated regions between, for example, tumour and normal samples.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Bisulfite sequencing reports, at each cytosine, the number of methylated (C) and unmethylated (T) reads. The per-site methylation level is the ratio C/(C+T) [1]. Differential methylation analysis asks whether this proportion differs between two groups at a base (DMC) or over a region (DMR) [1]. methylKit groups bases into tiling windows of a fixed width and tests the summed counts per window [2].

### 2.2 Core Model

For a window containing covered cytosines, let the pooled counts be:

|          | methylated | unmethylated |
|----------|------------|--------------|
| sample1  | numC1 (a)  | numT1 (b)    |
| sample2  | numC2 (c)  | numT2 (d)    |

The probability of one such 2×2 table with fixed margins is the hypergeometric probability [3]:

`p = (a+b)! (c+d)! (a+c)! (b+d)! / (a! b! c! d! n!)`, with `n = a+b+c+d`.

The two-sided Fisher's exact p-value is the sum of `p` over every table with the same margins whose probability is ≤ that of the observed table [3].

The window methylation difference is methylKit's `meth.diff` of the pooled counts (treatment − control), in fraction units: `meanDiff = c/(c+d) − a/(a+b)` — the coverage-weighted difference, **not** the mean of per-site differences [4]. Windows are the fixed grid `[k·windowSize, (k+1)·windowSize)` (methylKit `1 + k·win.size`, 0-based here) [2]. A window is tested only if both samples have at least `minCpGCount` covered cytosines in it (`cov.bases`, applied per sample before `unite`) [2][4]. q-values are computed over **all** tested windows [4]; a window is reported when `q < maxQValue` (strict, default 0.01) and `|meanDiff| > minDifference` (strict, default 0.25 = 25%), and is labelled "Hypermethylated" when `meanDiff > 0` (treatment higher than control) or "Hypomethylated" when `meanDiff < 0` [1][3].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | With one sample per group Fisher's exact test (or mid-p) is used; with more samples logistic regression (§4.4) [4]. | Pooling replicates into one Fisher table ignores between-replicate variance; pass them to `FindDMRsWithReplicates` instead. |
| ASM-02 | Per-site methylated/unmethylated counts can be reconstructed from `MethylationLevel × Coverage` (rounded). | If the stored level/coverage do not encode integer read counts, the reconstructed 2×2 table — and hence the p-value — is approximate. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported DMR has `|MeanDifference| > minDifference` and `QValue < maxQValue` (both strict). | getMethylDiff selects `qvalue < qvalue.cutoff & meth.diff > difference` [3]. |
| INV-02 | Annotation is "Hypermethylated" iff MeanDifference > 0, "Hypomethylated" iff < 0. | hyper = higher than control; hypo = lower [1][2]. |
| INV-03 | `0 ≤ PValue ≤ 1`. | It is a sum of hypergeometric probabilities clamped to 1 [3]. |
| INV-04 | Positions ≥ windowSize apart fall in different windows; positions p and p' are in the same window iff ⌊p/windowSize⌋ = ⌊p'/windowSize⌋. | Fixed-grid tiling (win.size = step.size) [2]. |
| INV-05 | A reported DMR has ≥ minCpGCount covered sites in each sample. | `cov.bases` is applied per sample [2]. |
| INV-06 | Output is ordered by Start ascending and deterministic. | Positions are sorted before tiling; no randomness [2]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| sample1 | `IEnumerable<MethylationSite>` | required | Control profile | non-null |
| sample2 | `IEnumerable<MethylationSite>` | required | Treatment profile | non-null |
| windowSize | `int` | 1000 | Tiling window width in bp [2] | > 0 |
| minDifference | `double` | 0.25 | Min absolute window methylation difference, fraction [0,1]; strict `>` [3] | [0,1] |
| minCpGCount | `int` | 0 | Min covered sites per sample and window (`cov.bases`, methylKit default 0; tiles exist only where a base is covered, so 0 and 1 coincide) [2] | ≥ 0 |
| maxQValue | `double` | 0.01 | q-value cutoff, strict `<` (methylKit `qvalue`) [3] | (0,1] |
| qValueMethod | `DmrQValueMethod` | Slim | Adjustment of the Fisher p-values: SLIM (methylKit default) or Benjamini–Hochberg [4] | enum |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Start | int | 0-based position of the first covered site in the window. |
| End | int | Position of the last covered site in the window. |
| MeanDifference | double | meth.diff: C₂/(C₂+T₂) − C₁/(C₁+T₁) of the pooled window counts, fraction in [−1,1]. |
| PValue | double | Two-sided Fisher's exact p-value of the pooled 2×2 table [3]. |
| QValue | double | Adjusted p-value over all tested windows (`NaN` for a hand-constructed region). |
| CpGCount | int | Number of distinct covered sites (union of both samples) in the window. |
| Annotation | string | "Hypermethylated" / "Hypomethylated" (or a feature label after `AnnotateDMRs`). |

### 3.3 Preconditions and Validation

`sample1`/`sample2` must be non-null (`ArgumentNullException`); `windowSize ≥ 1`, `minCpGCount ≥ 0`, `minDifference ∈ [0,1]`, `maxQValue ∈ (0,1]`, a defined `qValueMethod`, every site level in [0,1] and coverage ≥ 0 (`ArgumentOutOfRangeException`, thrown eagerly). Empty input yields no DMRs. Positions are 0-based and in the same coordinate space across both samples and any annotations; one record per position and sample (the last wins). A position with `Coverage == 0` is not a covered base and contributes nothing. A window present in only one sample is **not tested** (methylKit `unite`; no zero-fill).

## 4. Algorithm

### 4.1 High-Level Steps

1. Per sample, assign each covered site (coverage > 0) to grid window ⌊position / windowSize⌋ and sum `C = round(level·coverage)`, `T = coverage − C` and the covered-site count per window (methylKit `regionCounts`); drop windows with fewer than `minCpGCount` covered sites.
2. `unite`: keep windows present in both samples (window order); none → no DMRs.
3. For every kept window compute the two-sided Fisher's exact p-value of `[[C₁,T₁],[C₂,T₂]]` (`StatisticsHelper.FisherExactTwoSidedPValue`) and `meanDiff = C₂/(C₂+T₂) − C₁/(C₁+T₁)`.
4. Adjust all p-values together (`StatisticsHelper.SlimQValues` or `BenjaminiHochbergAdjust`).
5. Emit windows with `q < maxQValue` and `|meanDiff| > minDifference` (strict), labelled by the sign of `meanDiff`; `Start`/`End` are the first/last covered site of the window.
6. `AnnotateDMRs` relabels each DMR with the first overlapping genomic feature, if any.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Tiling defaults: `win.size = step.size = 1000` bp, `cov.bases = 0` [2].
- Reporting cutoff: `|meth.diff| > 25%` (0.25 fraction) and `q-value < 0.01`, both strict (`getMethylDiff`) [1][3].
- Hyper/hypo by the sign of the difference [1][3].
- Fisher's exact p-value in log space, O(1) `ln k!` (Stirling error form); two-sided rule and `1 + 10⁻⁷` tie tolerance as in R `fisher.test` (which methylKit `fast.fisher` cuts down) [4].
- SLIM (Wang, Tuominen & Tsai 2011; methylKit `SLIMfunc`/`QValuesfun`): π₀ from the sliding linear model of the p-value CDF, q = π₀ · BH. With a handful of tests π₀ ≈ 0 and every q ≈ 0 — the reference behaviour; use `BenjaminiHochberg` for small inputs.

- Options (`DmrOptions`): `StepSize` (overlapping windows `[k·step, k·step + win)`; per sample `k ≤ ⌊(max position + 1 − (win − step))/step⌋`, at least one window, so trailing partial windows are not generated, as `tileMethylCounts`), `Destrand` (`MergeStrands` per sample before tiling; `unite(destrand=TRUE)`), `Direction` (`getMethylDiff(type)`), `PairTest` (`fast.fisher` / `midPval`), `QValueMethod` = SLIM, BH (= fdr), holm, hochberg, hommel, bonferroni, BY, none, qvalue (`StatisticsHelper.AdjustPValues`, `StoreyQValues`).

### 4.4 Replicate regime (`FindDMRsWithReplicates`)

1. Tile every sample as above; `unite(min.per.group)`: a window needs `MinSamplesPerGroup` (default all) samples of each group.
2. More than two samples in total: per window the binomial GLM `glm.fit(cbind(treatment, covariates), C/n, weights = n, binomial)` (`StatisticsHelper.FitBinomialLogitIrls`), statistic = deviance(without group) − deviance(full).
3. Dispersion φ: `none` = 1; `MN` = max(1, Pearson X²/(samples − coefficients)); `shrinkMN` = max(1, (df·φ + d₀s₀²)/(df + d₀)) with d₀, s₀² from limma `squeezeVar` over all windows (first 100000; `EstimateVariancePrior`).
4. p = `pf(stat/φ, 1, samples − coefficients, lower=FALSE)` when `test = "F"` and φ > 1, else `pchisq(stat/φ, 1, lower=FALSE)`; NaN → 1.
5. `meth.diff` = treatment − control of the group level (`wmean` ΣC/Σn, `mean` of fractions, `predicted` mean fitted), then adjustment and selection as §4.1.
6. Exactly one sample per group: the pairwise path of §4.1. Covariates: at most `samples − 3` columns (methylKit "Too many covariates/too few replicates").

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindDMRs | O(n + w·k) | O(n + w·k) | n = sites, w = tested windows, k = pooled reads of a window (Fisher support size); SLIM adds O(w log w + 99·w). |
| FisherExactProbability | O(1) | O(1) | O(1) `ln k!` via the Stirling-error form. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs)

- `EpigeneticsAnalyzer.FindDMRs(...)` ([EpigeneticsAnalyzer.Dmr.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.Dmr.cs)): one sample per group (5-argument form with methylKit defaults, form with `maxQValue`/`qValueMethod`, form with `DmrOptions`).
- `EpigeneticsAnalyzer.FindDMRsWithReplicates(controls, treatments, options)`: replicate regime (§4.4).
- `EpigeneticsAnalyzer.AnnotateDMRs(...)`: relabels DMRs with overlapping genomic features.
- `EpigeneticsAnalyzer.FisherExactProbability(a,b,c,d)`: single-table hypergeometric probability (delegates to `StatisticsHelper.FisherTableProbability`; the canonical two-sided test is `StatisticsHelper.FisherExactTwoSidedPValue`, the canonical SLIM is `StatisticsHelper.SlimQValues`).

### 5.2 Current Behavior

- The two-sided Fisher's exact p-value enumerates all tables sharing the observed margins and sums those with probability ≤ the observed (relative 1e-7 tie tolerance, as R). Degenerate margins (a zero row/column total) return p = 1.0.
- Verified against the original methylKit code: `fast.fisher`, `p.adjusted(·, "SLIM")` and the tiling/unite/meth.diff rules were run in R 4.3 on a 160-window, 74-tested-window dataset; p, q, meth.diff and the 15 called windows agree to ≤ 1e-9 relative (see the unit tests).
- Replicate regime and options verified against methylKit 1.40.0 `logReg`/`estimateShrinkageMN`/`p.adjusted`, limma 4.0.1 `squeezeVar` and qvalue 2.46.0 run in R 4.3.3: 30 option sets, every returned window (p, q, meth.diff) agrees to ≤ 1e-9 relative (q absolute ≤ 1e-11 where SLIM's π0 is a rounding residue).
- Read counts are reconstructed from `MethylationLevel × Coverage` rounded to the nearest integer (ASM-02), because `MethylationSite` stores a fraction plus coverage rather than raw C/T counts.
- This is not a search/matching unit; the repository suffix tree is not applicable (no substring or occurrence search is performed).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Per-site methylation level C/(C+T) and the meth.diff = treatment − control definition [1].
- Strict reporting cutoff `|meth.diff| > difference` and sign-based hyper/hypo labelling [1][3].
- Fixed-width tiling (default 1000 bp) [2].
- Two-sided Fisher's exact test (hypergeometric, sum of tables with probability ≤ observed) [3][4].

**Intentionally simplified:** none. (Earlier revisions reported raw p-values, used the mean of per-site differences and zero-filled missing samples; all three were corrected to the methylKit definitions — B15 review F15–F17.)

**Not implemented:**

- None. (CpG/CHG/CHH stratification, formerly listed here, is `DmrOptions.Context`, below.)

**Context stratification (audit R2-A9):** methylKit selects the cytosine context when the data are read (`methRead(context = "CpG"/"CHG"/"CHH")`, which keeps only the rows of that context; `processBismarkAln(read.context = "none")` keeps all); the whole pipeline then runs on that single-context object. `DmrOptions.Context` (`MethylationType?`, default `null` = `"none"`, every site) does the same: sites whose `Type` differs are dropped before de-duplication, strand pooling and tiling, so DMRs of the three contexts are obtained by three calls. Verified against the methylKit functions on a mixed-context dataset (`methylkit_dmr_context_*.tsv`, generator `methylkit_dmr_context_simulate.R`; p, q, meth.diff ≤ 1e-9 relative).

**Coverage pre-processing (audit R3-A6):** the methylKit steps that precede tiling are available as options (default off = previous behaviour) and as public methods. `filterByCoverage(lo.count, lo.perc, hi.count, hi.perc)` = `FilterByCoverage` / `DmrOptions.MinCoverage`, `LowCoveragePercentile`, `HighCoverage`, `HighCoveragePercentile`: per sample, a percentile (R `quantile(coverage, perc/100)`, type 7, over the covered bases) replaces the count cut-off of its side; a base is kept when `coverage >= lo` and `coverage < hi` (exclusive upper bound). `normalizeCoverage(method)` = `NormalizeCoverage` / `DmrOptions.CoverageNormalization` (`Median` | `Mean`): `sc.fac = max(x)/x` over the samples' median (mean) coverage, `coverage' = round(sc.fac * coverage)`, `numCs' = round(coverage' * numCs/coverage)`, `numTs' = round(coverage' * numTs/coverage)`, R round-half-to-even. Order inside the pipeline: context, de-duplication, filter (per sample), normalise (across all samples), destrand, tile. A normalised site carries `Coverage = numCs' + numTs'` because tiling sums the two counts (methylKit's own `coverage` column differs only at rounding ties and is never read downstream). Verified against the transcribed methylKit 1.40.0 function bodies in R 4.3.3 (`methylkit_coverage_*.tsv`, generator `methylkit_coverage_simulate.R`): filter 8 configurations x 3 samples, normalise median/mean for 3 samples plus a rounding-tie set, and the full filter -> normalise -> tile -> unite -> Fisher -> BH pipeline (40 windows, p/q/meth.diff to 1e-9/1e-11/1e-12).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Pooled-window Fisher vs per-base test | Assumption | p-value reflects the window's pooled counts, matching tileMethylCounts→Fisher | accepted | ASM-01; Evidence Assumption 1 |
| 2 | Count reconstruction from level×coverage | Assumption | exact when the level is C/(C+T) (rounding recovers C); otherwise the nearest integer | accepted | ASM-02; Evidence Assumption 2 |
| 3 | `minCpGCount` default 0 = methylKit `cov.bases` (R3-A7.4; the former repository default 3 had no source) | Resolved | lone-site windows are tested like methylKit does; the "a region needs adjacent CpGs" rule is the explicit option `minCpGCount: 3` | resolved | methylKit `regionalize.R`: `cov.bases=0`, `covered >= cov.bases`; oracle `methylkit_dmr_covbases0_*` |
| 4 | SLIM q clamped to [0,1] | Numerical guard | reference may return −1e−50 from a −1e−50 slope | accepted | |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty input | No DMRs | No tiles to test [2] |
| Window with < minCpGCount covered sites in either sample | Not tested | `cov.bases` per sample, then `unite` [2] |
| `|meanDiff|` == minDifference exactly | Not reported | Strict cutoff `>` [3] |
| `q` == maxQValue exactly | Not reported | Strict cutoff `<` [3] |
| Window covered in one sample only / zero coverage in one group | Not tested | `unite` keeps windows in both samples [4] |
| Null sample | `ArgumentNullException` | Input-validation contract |

### 6.2 Limitations

Covariates are numeric (code factors as indicator columns); only two groups (methylKit also accepts more); one sequence per call (no chromosome field); reconstructs read counts from fractional levels; does not stratify by sequence context; as in methylKit, tiling does not merge adjacent significant windows into larger DMRs (each window is reported independently); SLIM q-values are only meaningful for many tests (see 4.2).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var control = Enumerable.Range(0, 3)
    .Select(i => new EpigeneticsAnalyzer.MethylationSite(i, EpigeneticsAnalyzer.MethylationType.CpG, "CG", 0.0, 20));
var treatment = Enumerable.Range(0, 3)
    .Select(i => new EpigeneticsAnalyzer.MethylationSite(i, EpigeneticsAnalyzer.MethylationType.CpG, "CG", 1.0, 20));

var dmrs = EpigeneticsAnalyzer.FindDMRs(control, treatment).ToList();
// dmrs[0].MeanDifference == 1.0, dmrs[0].Annotation == "Hypermethylated"
```

**Numerical walk-through (Fisher single-table probability):** for the table a=1, b=9, c=11, d=3 (n=24), `p = 10! · 14! · 12! · 12! / (1! · 9! · 11! · 3! · 24!) ≈ 0.001346076` [3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_DMR_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_DMR_Tests.cs) — covers `INV-01`–`INV-06`; [StatisticsHelper_FisherSlim_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/StatisticsHelper_FisherSlim_Tests.cs) — Fisher / SLIM vs R
- Evidence: [EPIGEN-DMR-001-Evidence.md](../../../docs/Evidence/EPIGEN-DMR-001-Evidence.md)
- Related algorithms: [Methylation_Analysis](../Epigenetics/Methylation_Analysis.md)

## 8. References

1. Akalin A, Kormaksson M, Li S, Garrett-Bakelman FE, Figueroa ME, Melnick A, Mason CE. 2012. methylKit: a comprehensive R package for the analysis of genome-wide DNA methylation profiles. Genome Biology 13:R87. https://doi.org/10.1186/gb-2012-13-10-r87
2. methylKit `tileMethylCounts` reference manual (win.size=1000, step.size=1000, cov.bases=0). al2na/methylKit, GitHub. https://github.com/al2na/methylKit/blob/master/man/tileMethylCounts-methods.Rd
3. Fisher's exact test (hypergeometric probability of a 2×2 table; two-sided p-value; worked example). Wikipedia, citing Fisher RA (1922, 1935). https://en.wikipedia.org/wiki/Fisher's_exact_test
4. methylKit `calculateDiffMeth` reference manual (Fisher's exact test applied when one sample per group) and source `R/diffMeth.R` (`fast.fisher`, `p.adjusted`, `SLIMfunc`, `meth.diff`), `R/regionalize.R` (`tileMethylCounts`, `regionCounts`), methylKit 1.40.0 (Bioconductor source tarball). al2na/methylKit. https://github.com/al2na/methylKit/blob/master/man/calculateDiffMeth-methods.Rd
5. Wang H-Q, Tuominen LK, Tsai C-J. 2011. SLIM: a sliding linear model for estimating the proportion of true null hypotheses in datasets with dependence structures. Bioinformatics 27(2):225–231. https://doi.org/10.1093/bioinformatics/btq650

## methylKit sample QC and segmentation (B15 audit R6-A6)

Beyond `calculateDiffMeth`, the unit offers the methylKit functions on the united methylation object (all in `EpigeneticsAnalyzer.MethylationQc.cs` / `.MethylationSegmentation.cs`; oracle: real methylKit 1.28.0 in R 4.3.3, Evidence 2026-12-30):

- `PercentMethylation` (`percMethylation`: `100 * numCs / (numCs + numTs)`, NaN at coverage 0, row ids `chr.start.end`), `GetCorrelation` (`getCorrelation`: Pearson, Kendall tau-b via `StatisticsHelper.KendallTauB`, Spearman; pairwise complete observations).
- `DiffMethPerChromosome` (`diffMethPerChr`: hyper = `qvalue < cutoff and meth.diff >= cutoff`, hypo symmetric; percentage relative to all sites of the chromosome; whole object: all rows).
- `ClusterSamples` (`clusterSamples`: standard-deviation filter, distance `correlation` (1 - |r|) or R `dist` methods, `RHierarchicalClustering` = R `hclust` incl. `ward` = `ward.D`) and `PcaSamples` (`PCASamples`: `prcomp` through `PrincipalComponents` with `scale` / `center` / `transpose`; sdev, importance, rotation, scores).
- `MethSeg` / `MethSegRaw` / `MethSegDiff` (`methSeg`): `FastSegmentation` (fastseg `segmentGeneral` types 1 and 2, `eps = 0` as `fastseg()` passes it), then `UnivariateMclust` (mclust `Mclust`, G = 1..9, models E / V, BIC) of the segment means for `seg.group`, optional `join.neighbours`; `MethSegToBed` (`methSeg2bed`: rtracklayer BED with the gray - green - darkgreen colour ramp).
  Documented limits: more than 2000 segments need `MclustSubset` (R draws a random subset), R's second clustering after joining only feeds plots, chromosomes are processed in ordinal order.

MCP: `percent_methylation`, `methylation_correlation`, `diff_meth_per_chromosome`, `cluster_methylation_samples`, `pca_methylation_samples`, `methylation_segmentation`, `methylation_segments_bed`.

## MCP exposure

MCP: `annotate_dmrs`, `fisher_exact_test` (besides `find_dmrs`, whose `minCoverage`, `lowCoveragePercentile`, `maxCoverage`, `highCoveragePercentile`, `normalizeCoverage` parameters wire the pre-processing), `filter_methylation_by_coverage`, `normalize_methylation_coverage`.
