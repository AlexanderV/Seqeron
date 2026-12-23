# Significant Taxa Detection (Mann–Whitney U / Wilcoxon Rank-Sum)

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-TAXA-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Significant taxa detection identifies which microbial taxa differ in abundance between two sample groups (e.g., case vs control). For each taxon, the per-sample abundances of the two groups are compared with the Mann–Whitney U (Wilcoxon rank-sum) test, the standard non-parametric approach for microbiome differential abundance [3]. The test is non-parametric: it ranks the pooled observations and makes no normality assumption, which suits compositional abundance data. P-values come from the exact distribution of U (small samples without ties) or the tie-corrected normal approximation, chosen as `scipy.stats.mannwhitneyu(method="auto")` does [1][2]; Benjamini–Hochberg adjusted p-values are reported beside them [5][6]. The unit also covers the mean-based companion `DifferentialAbundance` (log2 fold change and Welch t-test, section 2.6).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In two-group microbiome/metagenomic comparisons, each sample yields an abundance for every observed taxon. To ask "is taxon X differentially abundant?", the abundances in group 1 are compared with those in group 2. Because abundances are non-normal and often heavily tied/zero-inflated, the non-parametric Wilcoxon rank-sum test is widely used to find statistically significant taxa [3].

### 2.2 Core Model

Pool the `n1` observations of group 1 and `n2` observations of group 2 (`n = n1 + n2`) and assign ranks; tied values receive the average (midrank) of the positions they occupy [1]. With `R1` the rank sum of group 1:

- `U1 = R1 − n1(n1+1)/2`, and `U2 = n1·n2 − U1`, so `U1 + U2 = n1·n2` [1][2].

Under H₀ the U statistic is asymptotically normal with [1]:

- mean `m_U = n1·n2 / 2`,
- standard deviation `σ_U = sqrt( n1·n2·(n1+n2+1)/12 − n1·n2·Σ(t_k³ − t_k) / (12·n·(n−1)) )`, where `t_k` is the number of tied observations at distinct value `k` (the right-hand subtraction is the tie correction; it is 0 when there are no ties) [1].

The z-score uses the larger U and an optional continuity correction of 0.5 [2]:

- `z = (|U − m_U| − cc) / σ_U`, `cc ∈ {0, 0.5}`,

and the two-tailed p-value of the normal approximation is `p = 2·(1 − Φ(z))` (computed as `erfc(z/√2)`), with z floored at 0 [1][2].

**Exact distribution.** Under H₀ every one of the C(n1+n2, n1) rank assignments is equally likely; `P(U ≤ u)` follows from the recurrence `P(i,j,u) = j/(i+j)·P(i,j−1,u) + i/(i+j)·P(i−1,j,u−j)` [1], and `p = min(1, 2·P(U ≤ n1·n2 − ⌊max(U1,U2)⌋))` [2]. The default (`Auto`) is exact when `min(n1,n2) ≤ 8` and there are no ties, otherwise asymptotic, as SciPy's `_mwu_choose_method` [2]. A forced exact test with ties applies no tie correction (as SciPy).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Observations within each group are independent draws from a continuous-ish distribution | Heavy ties (e.g., many zeros) make the asymptotic approximation conservative; exact methods preferred at very small n |
| ASM-02 | With ties (or min(n1,n2) > 8) the normal approximation is used | At very small n with ties the asymptotic p-value is approximate [2] |
| ASM-03 | A taxon absent in a sample has abundance 0 in that sample | Mislabeling absence as missing would change rank assignment |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `U1 + U2 = n1·n2` | Definition of U2 = n1·n2 − U1 [1][2] |
| INV-02 | `0 ≤ U ≤ n1·n2` | Follows from INV-01 with both U ≥ 0 [1] |
| INV-03 | p-value ∈ [0, 1] | Both branches are clamped |
| INV-04 | Significant ⇔ `PValue < pThreshold` (`AdjustedPValue < pThreshold` with `useAdjustedPValue`) | Method contract [3] |
| INV-05 | All-tied groups → p = 1, not significant | σ_U = 0 ⇒ no evidence against H₀ (SciPy gives 1 with the continuity correction, NaN without) |
| INV-06 | Swapping group1/group2 leaves p unchanged | z uses `max(U1,U2)` / `|U − m_U|`, symmetric in the groups [1] |

### 2.5 Comparison with Related Methods

| Aspect | Mann–Whitney U (`FindSignificantTaxa`) | Welch t-test (`DifferentialAbundance`) |
|--------|-----------------------|----------------|
| Distributional assumption | None (rank-based) | Approximate normality |
| Sensitivity to ties/zeros | Midranks, tie correction | Affected by variance estimate |
| Statistic | Rank-sum U | Mean difference / pooled SE |

### 2.6 Mean-based differential abundance

`AnalyzeDifferentialAbundance` (and its projection `DifferentialAbundance`) reports per taxon `log2(mean2/mean1)` (±∞ when the taxon is absent from one condition, 0 when absent from both), the Welch t-test p-value exactly as R `t.test` (Student t tail with Welch–Satterthwaite degrees of freedom) [7], and the BH adjusted p-value [5]. A taxon is significant when the p-value (raw by default, adjusted with `useAdjustedPValue`) is below the threshold and `|log2FC| > 1` (a two-fold change; library convention). Where R's `t.test` stops, the value is: fewer than two samples in a condition → 1; essentially constant data → 1 for equal means, 0 for different means (the latter is `scipy.stats.ttest_ind(equal_var=False)`). Abundances are tested as supplied (no normalization or transformation).

### 2.7 Normalisation and compositional methods

Abundance profiles are compositions: only ratios between taxa are informative [3]. Three options extend the mean-based analysis; the default stays "as supplied".

- **Total-sum scaling** (`DifferentialAbundanceOptions.Transform = TotalSumScaling`): every sample is divided by its total over all taxa of the study; the effect is log2(mean2/mean1) of relative abundances.
- **Centred log-ratio** (`CentredLogRatio`): `log2(x + pseudocount) − mean_taxa log2(x + pseudocount)` per sample (Aitchison 1986; `skbio.stats.composition.clr`/ln 2), pseudocount 0.5 by default; the effect is `mean(clr2) − mean(clr1)`; Welch test and BH as above.
- **ALDEx2** (`AnalyzeDifferentialAbundanceAldex2`, Fernandes et al. 2013/2014; port of Bioconductor ALDEx2 1.34.0): integer counts; `mc` Dirichlet(counts + 0.5) instances per sample; log2 ratio to the geometric mean of the denominator features (`all`, `iqlr`, `zero`, `lvha` with `zCompositions` CZM zero replacement, `median`, or a user set), or a scale model (`Gamma`, or own `ScaleSamples`), which replaces the denominator; per instance Welch's t and the Wilcoxon rank-sum test (paired: paired t and signed rank) with one-sided p doubled and BH-adjusted per direction; `we.ep`, `we.eBH`, `wi.ep`, `wi.eBH` are the smaller of the two directional means; `aldex.effect` gives rab, diff.btw, diff.win, effect, its 95 % interval and overlap. Differences are condition 2 − condition 1 (factor order of the conditions).

ALDEx2 is a Monte-Carlo method: the port uses its own generator (Marsaglia–Tsang gamma), so values reproduce per seed and agree with R within R's own run-to-run spread. `aldex.glm` / `aldex.kw` (more than two conditions or covariates) are not part of this two-condition API.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `group1` / `group2` | `IReadOnlyList<double>` | required | Observations per group (`MannWhitneyU`) | non-null, non-empty |
| `profiles` | `IReadOnlyList<IReadOnlyDictionary<string,double>>` | required | Per-sample taxon→abundance maps (`FindSignificantTaxa`) | non-null |
| `groups` | `IReadOnlyList<int>` | required | Group label (1 or 2) per profile, index-aligned | non-null; same length as profiles; each ∈ {1,2}; both groups non-empty |
| `pThreshold` | `double` | 0.05 | Significance cutoff | typically (0,1) |
| `useContinuityCorrection` | `bool` | true | Subtract 0.5 from `|U − m_U|` in the normal approximation (SciPy default) [2] | — |
| `method` | `StatisticsHelper.RankTestMethod` | `Auto` | `Auto`, `Exact`, `Asymptotic` | — |
| `useAdjustedPValue` | `bool` | false | Judge significance on the BH adjusted p-value | — |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `MannWhitneyResult.U1`, `.U2` | `double` | U statistics for group1, group2 |
| `MannWhitneyResult.Z` | `double` | Normal-approx z-score `(|U − m_U| − cc)/σ_U` |
| `MannWhitneyResult.PValue` | `double` | Two-tailed p-value (exact or asymptotic), [0,1] |
| `SignificantTaxon` | record | `(Taxon, U, Z, PValue, Significant)` + `AdjustedPValue`, ascending p-value |
| `DifferentialTaxon` | record | `(Taxon, Log2FoldChange, PValue, AdjustedPValue, Significant)` |

### 3.3 Preconditions and Validation

`MannWhitneyU` throws `ArgumentNullException` for a null group and `ArgumentException` for an empty group. `FindSignificantTaxa` throws `ArgumentNullException` for null `profiles`/`groups`, and `ArgumentException` for length mismatch, a label other than 1/2, or a missing group; empty `profiles` returns an empty list. Observations must not be NaN (`ArgumentException`). Profile abundances must be finite and non-negative (`ArgumentOutOfRangeException`); taxon names are compared ordinally; a taxon absent from a profile is abundance 0. A forced exact test beyond about 2·10⁹ operations throws `ArgumentException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Pool both samples; sort by value.
2. Assign midranks (average rank within each tie block) and accumulate `Σ(t³−t)` over tie blocks.
3. Compute `R1`, then `U1 = R1 − n1(n1+1)/2` and `U2 = n1·n2 − U1`.
4. Compute `m_U`, tie-corrected variance, and z-score from `max(U1,U2)` with optional continuity correction.
5. p-value: exact distribution or `erfc(z/√2)` (section 2.2); σ=0 → p=1.
6. (`FindSignificantTaxa`) Run steps 1–5 per taxon over the two label-defined groups; BH-adjust over all taxa; flag; sort ascending by p-value.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Continuity correction constant 0.5 [2]; variance divisor 12 from `σ_U² = n1·n2·(n1+n2+1)/12` [1].
- The normal tail is `StatisticsHelper.Erfc` (double precision); the test itself is `StatisticsHelper.MannWhitneyUTest`; BH is `StatisticsHelper.BenjaminiHochbergAdjust`; Welch is `StatisticsHelper.WelchTTestPValueOrLimit`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `MannWhitneyU` (asymptotic) | O(n log n) | O(n) | dominated by the pooled sort, n = n1+n2 |
| `MannWhitneyU` (exact) | O(n1·n2·u) | O(min(n1,n2)·u) | u = n1·n2 − ⌊max U⌋ |
| `FindSignificantTaxa` | O(t · s log s) | O(s) | t taxa, s = samples; per-taxon sort over the group vectors |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.MannWhitneyU(group1, group2, useContinuityCorrection, method)`: delegates to `StatisticsHelper.MannWhitneyUTest`.
- `MetagenomicsAnalyzer.FindSignificantTaxa(profiles, groups, pThreshold, useContinuityCorrection, method, useAdjustedPValue)`.
- `MetagenomicsAnalyzer.DifferentialAbundance` / `AnalyzeDifferentialAbundance`; MCP tool `differential_abundance`.
- `MetagenomicsAnalyzer.TransformAbundances`, `AnalyzeDifferentialAbundanceAldex2` (`MetagenomicsAnalyzer.Compositional.cs`); MCP tool `differential_abundance_aldex2`.

### 5.2 Current Behavior

Ties use midranks and the tie-corrected variance. The p-value is symmetric in the two groups. BH adjusted p-values are always reported; significance uses the raw p-value unless `useAdjustedPValue` is set. No substring/pattern search is involved, so the repository suffix tree is not applicable to this unit.

### 5.3 Conformance to Theory / Spec

Matches `scipy.stats.mannwhitneyu` (two-sided; auto, exact, asymptotic; with and without continuity correction), R `t.test` / `scipy.stats.ttest_ind(equal_var=False)` and `scipy.stats.false_discovery_control` (oracle `tools/review/oracles/B17/taxa_oracle.py`). One-sided alternatives (`TestAlternative.Less` / `Greater`, about group 1 / condition 1 relative to the second) are overloads of `MannWhitneyU`, `FindSignificantTaxa` and `AnalyzeDifferentialAbundance`, equal to `scipy.stats.mannwhitneyu(alternative=)` and R `t.test(alternative=)` (oracle `multiple_testing_oracle.py`).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty group | `ArgumentException` | Test undefined for n=0 |
| Null group/profiles/groups | `ArgumentNullException` | Input validation |
| NaN observation | `ArgumentException` | As SciPy |
| All observations identical | z=0, p=1, not significant | σ_U = 0 (INV-05) |
| Taxon absent in some profiles | treated as abundance 0 | ASM-03 |
| Group label ∉ {1,2} | `ArgumentException` | Only two-group comparison supported |
| Empty profiles list / empty condition | empty result | No taxa to test |

### 6.2 Limitations

Two-group comparison only; no covariates; by default no normalization; `FindSignificantTaxa` takes abundances as supplied (normalise them with `TransformAbundances`), and the plain Welch analysis does not account for the compositional structure of microbiome data [3] unless a transform or ALDEx2 (§2.7) is chosen.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var mw = MetagenomicsAnalyzer.MannWhitneyU(
    new double[] { 19, 22, 16, 29, 24 },
    new double[] { 20, 11, 17, 12 });
// mw.U1 == 17, mw.U2 == 3, mw.PValue == 14/126 = 0.1111… (exact; SciPy default)
// method: Asymptotic gives 0.11134688653314041 (0.0864107329737 without continuity correction)
```

**Numerical walk-through:** n1=5, n2=4, U1 = 17, U2 = 3, m_U = 10, σ_U = sqrt(200/12) = 4.0825. Exact: p = 2·P(U ≤ 3) = 2·7/126. Asymptotic with continuity: z = (17−10−0.5)/4.0825 = 1.5922 → p = 0.1113.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MetagenomicsAnalyzer_FindSignificantTaxa_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_FindSignificantTaxa_Tests.cs) — covers `INV-01`..`INV-06`
- Evidence: [META-TAXA-001-Evidence.md](../../../docs/Evidence/META-TAXA-001-Evidence.md)

## 8. References

1. Mann, H.B.; Whitney, D.R. 1947. On a Test of Whether one of Two Random Variables is Stochastically Larger than the Other. *Annals of Mathematical Statistics* 18(1):50–60. https://doi.org/10.1214/aoms/1177730491 (formulas accessed via https://en.wikipedia.org/wiki/Mann%E2%80%93Whitney_U_test , 2026-06-13)
2. SciPy developers. scipy.stats.mannwhitneyu — SciPy Manual. https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html (accessed 2026-06-13)
3. Xia, Y.; Sun, J. 2017. Hypothesis testing and statistical analysis of microbiome. *Genes & Diseases* 4(3):138–148. https://pmc.ncbi.nlm.nih.gov/articles/PMC6128532/ (accessed 2026-06-13)
4. SciPy 1.14.1 source `scipy/stats/_mannwhitneyu.py`. https://raw.githubusercontent.com/scipy/scipy/v1.14.1/scipy/stats/_mannwhitneyu.py (accessed 2026-12-23)
5. Benjamini, Y.; Hochberg, Y. 1995. *J. R. Stat. Soc. B* 57:289–300 (R `p.adjust(method="BH")`, `scipy.stats.false_discovery_control`).
6. QIIME `scripts/group_significance.py` (reports `P`, `FDR_P`, `Bonferroni_P`). https://raw.githubusercontent.com/biocore/qiime/master/scripts/group_significance.py (accessed 2026-12-23)
7. Welch, B.L. 1947. *Biometrika* 34:28–35; R `stats/R/t.test.R`.
