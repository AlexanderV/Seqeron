# Neoantigen Expression Filtering and Weighting (pVACtools 7.1.1)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / neoantigen selection |
| Test Unit ID | NEO-EXPR-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`NeoantigenExpression` reproduces, on caller-supplied values, the rules with which pVACtools 7.1.1 decides whether a neoantigen candidate is expressed and clonal: the coverage / RNA-VAF / expression filter, allele expression (gene expression x RNA VAF), the allele-expression cutoff, the tumour-purity clonal VAF, the expression tiers (Pass, Subclonal, LowExpr, NoExpr, Poor), the rank-sum order over expression and binding metrics, and the median / lowest top-score scheme. The rules are specification-driven heuristics (the sources call the cutoffs suggestions), not a presentation model. Behaviour is verified against pVACtools 7.1.1 itself, run unmodified as an oracle (2146 rows) ([1]).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Tumour-specific peptides can only be presented if the mutant transcript is expressed and the mutation is present in the founding clone. pVACseq therefore filters on variant allele frequency (VAF) in tumour DNA, tumour RNA and normal DNA, on RNA depth and on gene / transcript expression [1][2]. Wells et al. (2020) report that candidates from transcripts above 33 TPM were enriched among presented epitopes [4].

### 2.2 Core Model

All comparisons are those of the 7.1.1 code [1]; the documentation says "above" where the code is inclusive, and the code decides.

- Coverage filter (`coverage_filter.py`, `filter.py`): keep iff every non-NA value satisfies Normal Depth >= 5, Normal VAF <= 0.02, Tumor DNA Depth >= 10, Tumor DNA VAF >= 0.25, Tumor RNA Depth >= 10, Tumor RNA VAF >= 0.25, Gene Expression >= 1.0, Transcript Expression >= 1.0. NA never filters; `inf` is replaced by `sys.maxsize`.
- Allele expression: `round(GeneExpression x RnaVaf, 3)`, NA if either is NA (`calculate_allele_expr`). Cutoff `trna_vaf x expn_val x 10` (2.5 by default) (`update_tiers.py`).
- Clonal VAF (`calculate_clonal_vaf`): `0.5 x purity` if purity is given; otherwise the largest unique tumour DNA VAF below 0.6 capped at 0.5, and 0.6 if none. A candidate with DNA VAF `< clonal / 2` is subclonal.
- Tiers (`PvacseqUpdateTiers.get_tier`, expression part): allele-expression pass = not (Allele Expr non-NA and <= cutoff); clonal pass = not (DNA VAF non-NA and < clonal / 2); LowExpr needs RNA VAF, RNA Expr, RNA depth and Allele Expr non-NA and (Allele Expr > 0 or (RNA Expr == 0 and RNA depth > cutoff and RNA VAF > cutoff)). Order: Pass; Subclonal; LowExpr (and clonal); NoExpr (RNA Expr == 0 or RNA VAF == 0, not LowExpr); Poor.
- Order (`sort.py`): rank sum = dense rank of Allele Expr (descending, NA last) + dense ranks of each binding metric (ascending, NA last); ties by the first metric's rank, Gene, AA Change.
- Top score: median (mean of the two middle values for an even count) or lowest of the per-algorithm scores (`--top-score-metric`).
- Hundal et al. (2020) describe the score `B + F + 2M + D/2` on ranks [3]; it is provided as arithmetic only, the 7.1.1 code runs the rank sum above.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Expression values share the cutoff's unit (TPM recommended; the paper's TCGA filter used FPKM) [3] | Cutoffs misapplied |
| ASM-02 | Gene expression is a proxy for the allele's expression (scaled by RNA VAF); meaningful only with adequate RNA depth [1] | Allele expression over- or under-states presentation |
| ASM-03 | Copy-number-neutral variants dominate the DNA VAF distribution when purity is not given [1] | Clonal VAF mis-estimated |
| ASM-04 | Lower Hundal score is better (the paper is silent on direction) [3] | Direction reversed |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | A row with every cell NA passes the coverage filter | NA never filters [1] |
| INV-02 | Loosening any cutoff never removes a row that passed | every criterion is a one-sided bound [1] |
| INV-03 | 0 <= AlleleExpression <= GeneExpression for VAF in [0, 1] | product with a factor in [0, 1], then rounding |
| INV-04 | Clonal VAF is in (0, 0.6]; with purity it equals 0.5 x purity | definition [1] |
| INV-05 | Tier is Pass iff allele expression passes and the candidate is clonal | order of the tier rules [1] |
| INV-06 | Dense ranks lie in 1..k; equal values share a rank | dense ranking [1] |
| INV-07 | The order is a permutation; permuting the input permutes the output when (Gene, Change) are unique | total sort key |
| INV-08 | lowest <= median <= max | definition |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| ReadSupport | record struct | required | depths, VAFs and expression of one candidate; `null` = NA | not NaN, not negative; +Infinity allowed; values above 1 for a VAF are accepted (pVACseq does not range-check) |
| CoverageFilterOptions | record | 5 / 0.02 / 10 / 0.25 / 10 / 0.25 / 1.0 | the filter cutoffs | not NaN, not negative |
| tumorPurity, tumorDnaVafs | double?, IEnumerable | required | clonal VAF inputs | in [0, 1] |
| ExpressionEvidence, ExpressionTierOptions | record structs | required | tier inputs | VAFs in [0, 1]; expression, depth, cutoffs non-negative |
| ExpressionRankCandidate | record struct | required | allele expression, metrics (lower = better), Gene, Change | equal metric counts (>= 1) |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| PassesCoverageFilter / GetFailedCriteria | bool / list | keep flag / violated columns in enum order |
| CalculateAlleleExpression | double? | rounded product, null when NA |
| EstimateClonalVaf, GetSubclonalVafThreshold, GetAlleleExpressionCutoff | double | thresholds |
| ClassifyExpressionTier | enum | Pass, Subclonal, LowExpr, NoExpr, Poor |
| DenseRank, OrderByExpressionAndBinding | int list | ranks (1 = best) / candidate indices in pVACseq order |
| SummarizePredictorScores | double | median or lowest |

### 3.3 Preconditions and Validation

Null arguments raise `ArgumentNullException`; NaN, negative or out-of-range values raise `ArgumentOutOfRangeException` naming the parameter; an empty score list, a NaN score or mismatched metric counts raise `ArgumentException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Filter candidates with `PassesCoverageFilter` (NA never filters).
2. Compute allele expression and the clonal VAF (from purity or the DNA VAFs).
3. Tier with `ClassifyExpressionTier`; the ranking and binding tiers of the neoantigen selection wrap this single source of the expression rules.
4. Order with `OrderByExpressionAndBinding`; summarise per-algorithm binding scores with `SummarizePredictorScores`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The defaults and comparison operators are those of Section 2.2 [1]. Wells et al. (2020): abundant iff TPM > 33 [4]. Python `round(x, 3)` rounds the exact binary value half to even; the implementation expands the double exactly to reproduce it.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Filter, tier, allele expression | O(1) | O(1) | per candidate |
| OrderByExpressionAndBinding | O(m n log n) | O(n) | n candidates, m metrics |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [NeoantigenSelection.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/NeoantigenSelection.cs)

- `NeoantigenExpression.PassesCoverageFilter`, `GetFailedCriteria`, `CalculateAlleleExpression`, `GetAlleleExpressionCutoff`, `EstimateClonalVaf`, `GetSubclonalVafThreshold`, `ClassifyExpressionTier`, `DenseRank`, `OrderByExpressionAndBinding`, `SummarizePredictorScores`, `IsAbundantTranscript`, `CalculateHundalRankScore`, `LookupGeneTpm`.

### 5.2 Current Behavior

Counts to TPM is `TranscriptomeAnalyzer.CalculateTPM` (Annotation); the Oncology project does not reference Annotation and the caller supplies a gene-to-TPM dictionary (`LookupGeneTpm`; absent gene = NA). The tier of `ClassifyExpressionTier` evaluates the expression part as if every non-expression criterion passed.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Coverage filter, allele expression, allele cutoff, clonal VAF, expression tiers, rank-sum order, median / lowest scheme of pVACtools 7.1.1 (oracle-verified on 2146 rows).
- Wells 2020 abundance threshold; Hundal 2020 rank-score arithmetic.

**Intentionally simplified:**

- Tiers other than the five expression tiers (PoorBinder, PoorImmunogenicity, PoorPresentation, RefMatch, PoorTranscript, Anchor, ProbPos): **consequence:** supplied by the neoantigen-selection layer, not here.
- Variant-to-gene mapping: **consequence:** the caller supplies gene and transcript expression (pVACtools reads VCF GX / TX tags).

**Not implemented:**

- Expression quantification from reads: **users should rely on:** the quantification units (MAP-QUANT-001) and `TranscriptomeAnalyzer.CalculateTPM`.
- A learned presentation likelihood (Wells 2020): **no current alternative**.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Coverage-filter VAFs above 1 accepted | Deviation from "VAF in [0, 1]" validation | the oracle contains such rows (100000) which pVACseq compares without a range check | accepted | other VAF inputs are range-checked |
| 2 | `inf` depth maps to `int.MaxValue` | Assumption | analogue of `sys.maxsize` | accepted | ASM-01 |
| 3 | Equal sort keys keep input order | Assumption | pandas sort is not specified stable | accepted | oracle cases have unique keys |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Value exactly on a coverage cutoff | kept | code is inclusive [1] |
| Allele expression == cutoff | fails the allele criterion | strict `>` required [1] |
| DNA VAF == clonal / 2 | clonal | strict `<` for subclonal [1] |
| RNA depth or VAF == cutoff | not LowExpr | strict `>` [1] |
| All NA | kept; Pass when clonal | NA never filters [1] |

### 6.2 Limitations

The cutoffs are heuristics; allele expression is gene TPM scaled by RNA VAF, not an allele-specific measurement; units are the caller's.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var support = new NeoantigenExpression.ReadSupport(50, 0.0, 100, 0.5, 100, 0.5, 20.0, 20.0);
bool kept = NeoantigenExpression.PassesCoverageFilter(support); // true
var tier = NeoantigenExpression.ClassifyExpressionTier(
    new NeoantigenExpression.ExpressionEvidence(10.004, 0.25, 20, 0.5),
    new NeoantigenExpression.ExpressionTierOptions(0.5)); // Pass: round(10.004 x 0.25, 3) = 2.501 > 2.5
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [NeoantigenExpression_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/NeoantigenExpression_Tests.cs) covers INV-01 to INV-08
- Evidence: [NEO-EXPR-001-Evidence.md](../../Evidence/NEO-EXPR-001-Evidence.md)
- Related algorithms: [TCR_Recognition_Immunogenicity_Score.md](TCR_Recognition_Immunogenicity_Score.md)

## 8. References

1. Griffith Lab. 2020-2026. pVACtools 7.1.1 (BSD-3-Clause-Clear). https://pypi.org/project/pvactools/7.1.1/ ; https://github.com/griffithlab/pVACtools/tree/v7.1.1
2. pVACtools documentation. pVACseq output files and filter commands. https://pvactools.readthedocs.io/en/latest/pvacseq/output_files.html
3. Hundal J, Kiwala S, McMichael J, et al. 2020. pVACtools: a computational toolkit to identify and visualize cancer neoantigens. Cancer Immunol Res 8(3):409-420. https://doi.org/10.1158/2326-6066.CIR-19-0401
4. Wells DK, van Buuren MM, Dang KK, et al. 2020. Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. Cell 183(3):818-834. https://doi.org/10.1016/j.cell.2020.09.015
5. Wagner GP, Kin K, Lynch VJ. 2012. Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. Theory Biosci 131(4):281-285. https://doi.org/10.1007/s12064-012-0162-3
