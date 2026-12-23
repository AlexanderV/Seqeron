# Validation Report: TRANS-DIFF-001 — Differential Expression (log2 fold change, Welch t-test, BH FDR)

> **Superseded (campaign B19):** the current verdict is in "Re-review 2026-12-23" at the end of this file.

- **Validated:** 2026-06-15   **Area:** Transcriptome
- **Canonical method(s):** `TranscriptomeAnalyzer.CalculateFoldChange(expression1, expression2)`, `TranscriptomeAnalyzer.FindDifferentiallyExpressed(genes, alpha, log2FoldChangeThreshold)`
- **Stage A verdict:** PASS
- **Stage B verdict:** PASS-WITH-NOTES (test-quality defect found and fixed in-session)

## Stage A — Description

### Sources opened & what they confirm
All sources were retrieved/recomputed this session:

- **log2 fold change** — DESeq2 (Love, Huber & Anders 2014, Genome Biology 15:550) and the Science Park RNA-seq lesson define LFC as `log2(mean_treatment / mean_control)`; positive = up in the numerator (treatment / condition 2). The doc/spec convention (condition 2 = numerator = treatment) matches.
- **Welch's t-test** (Wikipedia citing Welch 1947): `t = (X̄₂ − X̄₁)/√(s²₁/N₁ + s²₂/N₂)` with unbiased (N−1) variances; Welch–Satterthwaite `ν = (s²₁/N₁+s²₂/N₂)² / [s⁴₁/(N²₁(N₁−1)) + s⁴₂/(N²₂(N₂−1))]`. Matches the doc formula verbatim.
- **Two-sided p-value** (Student's t-distribution CDF): `P(|T|≥t) = I_{ν/(ν+t²)}(ν/2, ½)`. Matches the doc.
- **Benjamini–Hochberg** (R `p.adjust(method="BH")`): `pmin(1, cummin(n/i · p[o]))[ro]` — sort p descending, multiply by n/rank (rank m..1), running minimum, clamp to 1, restore order. Matches the doc.
- **Two-criterion DE gate** (Science Park / DESeq2): significant ⇔ `|log2FC| ≥ threshold` AND `adjusted p < alpha`. Matches the doc.

### Formula check
Every formula in `docs/algorithms/Transcriptome/Differential_Expression.md` §2.2 reproduces the cited source exactly: the Welch t-statistic, the Welch–Satterthwaite df, the regularized-incomplete-beta two-sided tail, and the BH step-up. Sign convention (positive = up in condition 2) is consistent across the doc, spec, and code.

### Edge-case semantics check
The three degenerate conventions are documented and self-consistent:
- `<2` replicates per group → variance undefined → p = 1 (Assumption 2).
- se = 0 with equal means → p = 1; with unequal means → p = 0 (Assumption 3; limit of the t-statistic).
- zero mean → pseudocount c = 1 keeps `log2((m2+c)/(m1+c))` finite (Assumption 1).
These are reasonable degenerate-input conventions; none alters any non-degenerate (N≥2, finite-variance) output.

### Independent cross-check (numbers — recomputed this session with SciPy 1.13.1)
| Quantity | Source value | This session |
|---|---|---|
| log2(41/11) (M1) | 1.8981203859807863 | 1.8981203859807863 ✓ |
| Welch t, {1,2,3}↔{7,8,9} (M4) | 7.3484692283495345 | scipy.stats.ttest_ind = 7.3484692283495345 ✓ |
| Welch df (M4) | 4.0 | 4.0 ✓ |
| two-sided p (M4) | 0.0018262606682599833 | scipy ttest_ind & special.betainc = 0.0018262606682599833 ✓ |
| BH(0.001,0.4,0.5,0.9) (M5b) | (0.004, 0.6666667, 0.6666667, 0.9) | R BH algorithm = (0.004, 0.66666667, 0.66666667, 0.9) ✓ |

### Findings / divergences
- **Minor doc/Evidence cosmetic note:** Evidence §"Benjamini-Hochberg adjusted p-values" includes a first table keyed on (0.01,0.02,0.03,0.04) whose prose mixes the two examples; the operative sourced example used by the spec is (0.001,0.4,0.5,0.9)→(0.004,0.66667,0.66667,0.9), which is correct. Not a correctness defect — the formula and the canonical example are right.

Stage A: the biology/maths is correct in the abstract. **PASS.**

## Stage B — Implementation

### Code path reviewed
`src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs`:
- `CalculateFoldChange` (L331–346): `log2((mean2+c)/(mean1+c))`, c=1; null/empty → 0.
- `FindDifferentiallyExpressed` (L368–411): per-gene LFC + Welch p + BH + two-criterion gate + regulation label.
- `WelchTTestTwoSidedPValue` (L420–450): N<2 → p=1; se=0 → equal means p=1 / unequal p=0; t, Welch–Satterthwaite df, `I_{df/(df+t²)}(df/2,½)`.
- `BenjaminiHochbergAdjust` (L459–480): R `p.adjust` BH step-up (cummin from largest p down, m/rank, clamp to 1).
- `RegularizedIncompleteBeta` / `BetaContinuedFraction` / `LogGamma` (L490–577): Numerical-Recipes betai (Lentz CF) + Lanczos lgamma.

### Formula realised correctly? (evidence)
Yes. Production output matches SciPy/R to ≥1e-9 for every checked quantity:
- M1 fold change = `Math.Log2(41/11)` exactly.
- M4 raw p = 0.0018262606682599833 = scipy.
- Helper genes A–D raw p match scipy ttest_ind(equal_var=False) to 1e-9 (now asserted), and their BH-adjusted p match the R BH algorithm to 1e-9 (now asserted).
- Note the older `CalculateTTestPValue`/`BenjaminiHochberg`/`AnalyzeDifferentialExpression` methods (a different, normal-approx-style overload) are not the registry-canonical methods for this unit and are out of scope here; the canonical `FindDifferentiallyExpressed`/`CalculateFoldChange` use the exact t-tail path.

### Cross-verification table recomputed vs code
All MUST/SHOULD/COULD values reproduce against the actual code (15→16 DE tests green; full suite 6501 passed).

### Variant/delegate consistency
Single canonical path; no `*Fast` variant. The DE result's `AdjustedPValue` with one gene equals raw p (m/rank=1) — confirmed (M4).

### Test quality audit (TEST-QUALITY GATE)
**Defect found (fixed in-session):** the original M5 test `FindDifferentiallyExpressed_BenjaminiHochberg_ReturnsExactAdjustedPValues` was a **code-echo test** — it read the production raw p-values back out (`results.Select(r => r.PValue)`) and compared the production adjusted p to an in-test reimplementation fed those same raw values. It would have passed against a wrong BH implementation as long as the in-test helper shared the bug, and its expected values traced to code output, not to a source. This violates the "sourced expectations, not code echoes" rule.

**Fix applied:**
1. Rewrote M5 to hard-code **externally-sourced** expectations: raw p from SciPy `ttest_ind(equal_var=False)` and BH-adjusted p from the R `p.adjust(method="BH")` algorithm, asserted to 1e-9. The test now fails if EITHER the t-test OR the BH step were wrong.
2. Added M5b `BenjaminiHochbergReference_CanonicalSourcedVector_MatchesRPAdjust` locking the canonical sourced vector (0.001,0.4,0.5,0.9) → (0.004, 0.6666667, 0.6666667, 0.9), the textbook R p.adjust example.
3. Added `FindDifferentiallyExpressed_ZeroVarianceSeparatedMeans_PValueIsZero` to cover the previously-untested se=0 / unequal-means branch (Assumption 3): p = 0, significant.

After the fix all Stage-A branches are exercised: fold change (UP/DOWN/FLAT/zero-mean/null), Welch p (exact value, N<2, se=0 equal, se=0 separated), BH (sourced exact values + canonical vector + monotone/≥raw invariants), two-criterion gate (strong/flat/below-threshold), regulation label (up/down/unchanged), empty/null input.

**Gate result: PASS** — exact sourced values, no green-washing, all branches covered, honest green (full unfiltered suite Failed: 0, build warning-free for changed file).

### Findings / defects
- One test-quality defect (code-echo BH test) — fixed. No implementation defect.

## Verdict & follow-ups
- **Stage A: PASS.** **Stage B: PASS-WITH-NOTES** (test-quality defect found and completely fixed in-session).
- **End-state: CLEAN.** Implementation is correct against SciPy/R; tests rewritten to lock externally-sourced values and to cover the previously-untested se=0 branch.
- Full suite: **6501 passed, 0 failed.** Build: 0 errors (pre-existing warnings unrelated).
- Follow-up (cosmetic, non-blocking): tidy the Evidence BH section's first illustrative table so it does not mix the (0.01,0.02,…) and (0.001,0.4,…) examples.

---

## Re-review 2026-12-23 (campaign batch B19)

**Scope widened** to all differential-expression, enrichment, co-expression, PCA and QC methods of `TranscriptomeAnalyzer`.

- **Stage A: PASS-WITH-NOTES** before the fixes: the formulas for the canonical t-test path were right; clustering ("k-means-like"),
  PCA ("approximate") and enrichment ("Fisher approximation") were described as simplifications.
- **Stage B: FAIL** before the fixes. `FindDifferentiallyExpressed` was exact, but its neighbours were not:

| Method | Before | Now | Reference |
|--------|--------|-----|-----------|
| `AnalyzeDifferentialExpression` {1,2,3} vs {7,8,9} | p = 2.0e-13 (normal tail) | 0.0018262607 | R `t.test` |
| same, {0,0,0} vs {50,60,55} | log2FC 0, "Unchanged" | 12.4, "Upregulated" | definition |
| `PerformOverRepresentationAnalysis` 5/100/20/10 | p = 0.00643 (normal tail) | 0.0254645 | R `phyper` |
| `CalculatePearsonCorrelation` of two constants 0.1 | 1 | 0 (undefined) | R `cor` = NA |
| `ClusterGenesByExpression` | first k genes as seeds, one pass, order dependent | average linkage | R `hclust` |
| `PerformPCA` | sums of two halves of the gene values | singular value decomposition | R `prcomp` |

- **Added:** moderated t-test (limma), negative binomial model (DESeq2), weighted enrichment score and pre-ranked GSEA.
- **Reference values:** `tools/review/oracles/B19/diff_stats_oracle.R`, `diff_count_model_oracle.py`, `diff_gsea_oracle.py`.
- **End-state: FIXED.**

### Follow-up: DESeq2 as second oracle, pseudocount (2026-12-23)

DESeq2 1.42.0 was run on the 120 random designs of `diff_count_model_oracle.py` and on 28 designs with 3 to 5 samples.

| Point | Before | Now |
|-------|--------|-----|
| Trend iteration | started from a fit to all genes, as PyDESeq2: p-values more than 0.05 from DESeq2 in 31 of 117 designs | starts from 0.1 + 1/μ and selects the genes anew in every round (Love et al., "Dispersion trend"): at most 0.046, median 7e-4 |
| Prior variance, ≤ 3 residual df | formula for larger designs (0.27 where DESeq2 has 1.51) | matches the distribution of the residuals as the paper describes: 1.52 |
| Fold change with a large dispersion | could diverge (2^316 for counts 36, 588 / 76695, 0) | starts from the maximum of each group: 7.39 as DESeq2 |
| Pseudocount | 0.01 or 1, by method | one parameter, 1 by default as Seurat; {0,0,0} vs {50,60,55} gives 5.81 instead of 12.4 |

The six designs that differed from PyDESeq2 (3 against 3, seeds 4, 26, 31, 50, 52, 59): against DESeq2 the largest p-value
difference is 0.002, 0.004, 0.009, 0.0002, not comparable (DESeq2 uses a local trend) and 0.0004. The independent filtering gives the
adjusted p-values of DESeq2 exactly when it gets its p-values.

### Follow-up: local trend, limma-trend, GSEA q-value (2026-12-23)

| Point | Before | Now | Reference |
|-------|--------|-----|-----------|
| Dispersion trend without a parametric fit | exact search for a maximum, else the mean dispersion: p-values up to 0.41 from DESeq2 | reweighted least squares, whose failure selects a local regression, as DESeq2: 0.0023 and 0.0053 on the two designs; 8v7s55 0.077, where the choice in DESeq2 is not stable | DESeq2 1.42.0, locfit 1.5-9.8 |
| Mean-variance trend of the moderated t-test | not implemented | `meanVarianceTrend`; MCP method `moderated-t-trend` | limma 3.58.1: ≤ 2e-11 relative |
| GSEA FDR q-value | not implemented | `GeneSetEnrichment.FdrQValue` | gseapy 1.3.2, enumeration |

### Follow-up: designs, likelihood-ratio test, fold-change shrinkage (2026-12-23)

| Point | Before | Now | Reference |
|-------|--------|-----|-----------|
| Covariates, more than two groups | not implemented | `FitCountModel` with `CountModelDesign`; the two-group method calls it | DESeq2 1.42.0: median difference of a Wald p-value ≤ 4e-4 on 120 designs; PyDESeq2 ≤ 4e-4 for `~batch + condition` |
| Contrasts, likelihood-ratio test | not implemented | `CountModel.WaldTest`, `LikelihoodRatioTest` | the same, statsmodels for the intercept-only model |
| Fold-change shrinkage | not implemented | `ShrinkFoldChanges`, `foldChangePrior`, MCP `foldChangeShrinkage`; off by default | normal: DESeq2 `lfcShrink`; Cauchy: PyDESeq2 `lfc_shrink` (2e-6 for equal dispersions) |

### Follow-up: genes for the trend, tests against a threshold, apeglm (2026-12-23)

| Point | Before | Now | Reference |
|-------|--------|-----|-----------|
| Parametric dispersion trend | fitted to all genes; with many near-Poisson genes the median dispersion was 0.476 of that of DESeq2, 74 genes with p < 0.05 instead of 55 | without the genes below 1e-6: 0.796 and 55; the rest is the line search of DESeq2 | DESeq2 1.42.0; with exact gene-wise maxima every p-value within 0.002 on 13 designs |
| Test against a fold-change threshold | not implemented; the threshold only filtered the estimates | `FoldChangeAlternative` in `WaldTest` and `FindDifferentiallyExpressedFromCounts`, `testAgainstThreshold` in `FindDifferentiallyExpressedModerated`; MCP `alternative` | DESeq2 `lfcThreshold`/`altHypothesis`, limma 3.58.1 `treat` |
| s-values | checked against their definition | compared with apeglm: median difference 2e-4 on 120 designs | apeglm 1.24.0 |
| `Counts_MatchDESeq2`, `Design_MatchesReferencePrograms` | standard errors and small p-values hardly tested | standard errors, ln p, likelihood at the dispersions of DESeq2 | DESeq2 1.42.0 |

### Follow-up: weights, normalisation, shrunken contrasts (2026-12-23)

| Point | Before | Now | Reference |
|-------|--------|-----|-----------|
| Observation weights | not implemented | `observationWeights` of `FitCountModel`; MCP `weights` | DESeq2 1.42.0: median difference of a p-value 1.4e-4 on 120 designs |
| Factors per gene, known size factors, sparse data | the model always estimated median-of-ratios factors and threw when no gene had reads in every sample | `CountNormalization` in `FitCountModel` and `FindDifferentiallyExpressedFromCounts`; MCP `normalizationFactors`, `sizeFactors`, `sizeFactorMethod` | DESeq2 1.42.0: median difference 4.6e-5 (factors per gene) and 1.4e-4 (`poscounts`) |
| Shrinkage of a contrast that is no coefficient | needed a second fit with another reference level | `ShrinkFoldChanges(contrast, prior)`; MCP `contrast` | DESeq2 `lfcShrink(type = "normal")`: median 3.1e-5; apeglm: 2.4e-4 (log2) on 100 designs |

The defaults and the results of existing calls did not change.
