# Test Specification: NEO-EXPR-001

**Test Unit ID:** NEO-EXPR-001
**Area:** Oncology (neoantigen selection; gap-analysis item 54)
**Algorithm:** Expression filtering and weighting of neoantigen candidates as in pVACtools 7.1.1: coverage/expression/RNA-VAF filter, allele expression (gene expression x RNA VAF), allele-expression cutoff, tumour-purity clonal VAF, expression tiers (Pass / Subclonal / LowExpr / NoExpr / Poor), expression rank-sum ordering, median/lowest top-score scheme
**Status:** ☐ In Progress (U3 TestSpec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/NEO-EXPR-001-Evidence.md` (all numbered points refer to it). Oracle: pVACtools 7.1.1 run as a library (`tools/review/oracles/B31/neo_expr_oracle.py`), corpus `TestData/Pvactools/neo_expr_pvactools_7_1_1.jsonl.gz` (2146 rows; kinds `coverage_real`, `coverage`, `allele_expr`, `allele_expr_real`, `clonal_vaf`, `tier`, `sort`, `top_score`, `meta`). The csproj needs `<EmbeddedResource Include="TestData\Pvactools\*.jsonl.gz" />` (the lead edits the csproj; a test-project line, not in this phase).

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | pVACtools 7.1.1 source (`coverage_filter.py`, `filter.py`, `aggregate_all_epitopes.py`, `update_tiers.py`, `sort.py`, `run_argument_parser.py`, `output_parser.py`) + shipped test data, run as oracle | 3 | https://pypi.org/project/pvactools/7.1.1/ ; https://github.com/griffithlab/pVACtools/tree/v7.1.1 | 2026-12-23 |
| 2 | pVACseq documentation (output files, filter commands) | 2 | https://pvactools.readthedocs.io/en/latest/pvacseq/output_files.html | 2026-12-23 |
| 3 | Hundal et al. 2020, Cancer Immunol Res 8:409-420 | 1 | https://doi.org/10.1158/2326-6066.CIR-19-0401 | 2026-12-23 |
| 4 | Wells et al. 2020, Cell 183:818-834 | 1 | https://doi.org/10.1016/j.cell.2020.09.015 | 2026-12-23 |
| 5 | Wagner, Kin & Lynch 2012, Theory Biosci 131:281-285 (TPM; abstract level) | 1 | https://doi.org/10.1007/s12064-012-0162-3 | 2026-12-23 |

### 1.2 Key Evidence Points

1. Coverage filter keeps a row iff for every non-NA cell: Normal Depth >= 5, Normal VAF <= 0.02, Tumor DNA Depth >= 10, Tumor DNA VAF >= 0.25, Tumor RNA Depth >= 10, Tumor RNA VAF >= 0.25, Gene Expression >= 1.0, Transcript Expression >= 1.0 (inclusive; docs say "above") - Evidence source 1 items 1-2.
2. Allele Expr = round(Gene Expression x Tumor RNA VAF, 3); NA if either is NA - source 1 item 3.
3. Allele-expression cutoff = trna_vaf x expn_val x 10 (2.5); `Allele Expr <= cutoff` fails - source 1 items 4, 6.
4. Clonal VAF = 0.5 x purity, or (no purity) the largest unique DNA VAF < 0.6 capped at 0.5, else 0.6; subclonal iff DNA VAF < clonal/2 - source 1 item 5, source 2 item 3.
5. Expression tier order Pass / Subclonal / LowExpr / NoExpr / Poor with the LowExpr relaxation - source 1 item 6.
6. Expression rank: dense, descending, NA after the last value; rank sum with ascending dense binding-metric ranks; ties by the first metric rank, Gene, AA Change - source 1 item 7, source 2 item 4.
7. Top score metric `median` (mean of the middle two for even counts) or `lowest` of per-algorithm scores - source 1 item 8.
8. Wells 2020: abundance threshold "greater than 33 TPM" in the presentation rule; abundance is a (sum of normalised) TPM - source 4 items 1-2. Hundal 2020 score B+F+(M*2)+(D/2) - source 3 item 3.

### 1.3 Documented Corner Cases

NA never filters; value == cutoff kept by the coverage filter but Allele Expr == cutoff fails; `inf` replaced by `sys.maxsize`; LowExpr relaxation needs all of RNA VAF / RNA Expr / RNA Depth / Allele Expr non-NA; clonal VAF defaults 0.6; dense ties and NA ranking; Python `round` ties - Evidence "Documented Corner Cases".

### 1.4 Known Failure Modes / Pitfalls

1. Reading `Allele Expr` as an allele-specific TPM: it is gene TPM scaled by RNA VAF, meaningful only with adequate RNA depth - source 1 item 3, source 3.
2. Mixing units (FPKM cutoff of the paper, TPM of the validation, caller TPM here) - Evidence A1.
3. Treating the paper's rank formula as what the tool runs - Evidence source 3 item 3 vs source 1 item 7.
4. Treating the filters as a presentation model: they are heuristics; the cutoffs are "suggestions" - source 2.

---

## 2. Canonical Methods Under Test

New public static class `NeoantigenExpression` in namespace `Seqeron.Genomics.Oncology`, file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/NeoantigenSelection.cs` (the README B31 row file shared with NEO-RANK-001; `NeoantigenExpression` is its own type so the file may be split without API change). Every XML summary: "Research-grade, alpha, not for clinical or diagnostic use." XML sources: pVACtools 7.1.1 file names above (Hundal 2020; Wells 2020; Wagner 2012). No LimitationPolicy guard (pure arithmetic on caller values); LIMITATIONS.md proposal text is in the Evidence.

```csharp
public static class NeoantigenExpression
{
    // pVACtools 7.1.1 coverage_filter.py defaults
    public const int DefaultNormalDepth = 5, DefaultTumorDnaDepth = 10, DefaultTumorRnaDepth = 10;
    public const double DefaultNormalVaf = 0.02, DefaultTumorDnaVaf = 0.25, DefaultTumorRnaVaf = 0.25, DefaultExpressionCutoff = 1.0;
    /// update_tiers.py: allele_expr_threshold = trna_vaf * expn_val * 10
    public const double AlleleExpressionCutoffFactor = 10.0;
    /// Wells 2020: tumour abundance greater than 33 TPM
    public const double WellsAbundantTpm = 33.0;

    /// One candidate's read support; null = NA (pVACtools 'NA').
    public readonly record struct ReadSupport(int? NormalDepth, double? NormalVaf, int? TumorDnaDepth, double? TumorDnaVaf,
        int? TumorRnaDepth, double? TumorRnaVaf, double? GeneExpression, double? TranscriptExpression);

    public enum CoverageCriterion { NormalDepth, NormalVaf, TumorDnaDepth, TumorDnaVaf, TumorRnaDepth, TumorRnaVaf, GeneExpression, TranscriptExpression }

    public sealed record CoverageFilterOptions   // init-only, defaults = the constants above
    {
        public int NormalDepth { get; init; } = DefaultNormalDepth;        // >=
        public double NormalVaf { get; init; } = DefaultNormalVaf;         // <=
        public int TumorDnaDepth { get; init; } = DefaultTumorDnaDepth;    // >=
        public double TumorDnaVaf { get; init; } = DefaultTumorDnaVaf;     // >=
        public int TumorRnaDepth { get; init; } = DefaultTumorRnaDepth;    // >=
        public double TumorRnaVaf { get; init; } = DefaultTumorRnaVaf;     // >=
        public double ExpressionCutoff { get; init; } = DefaultExpressionCutoff; // >= for gene and transcript expression
    }

    /// pVACseq coverage_filter: false iff some non-NA value violates its cutoff (inclusive). +Infinity passes lower bounds, fails the NormalVaf upper bound.
    public static bool PassesCoverageFilter(ReadSupport support, CoverageFilterOptions? options = null);
    public static IReadOnlyList<CoverageCriterion> GetFailedCriteria(ReadSupport support, CoverageFilterOptions? options = null);

    /// round(geneExpression x rnaVaf, 3); null if either is null. (A2: Python round semantics.)
    public static double? CalculateAlleleExpression(double? geneExpression, double? rnaVaf);
    /// rnaVafCutoff x expressionCutoff x 10.
    public static double GetAlleleExpressionCutoff(double rnaVafCutoff = DefaultTumorRnaVaf, double expressionCutoff = DefaultExpressionCutoff);

    /// purity x 0.5, or (purity null) largest unique DNA VAF < 0.6 capped at 0.5, 0.6 if none.
    public static double EstimateClonalVaf(double? tumorPurity, IEnumerable<double> tumorDnaVafs);
    /// clonalVaf / 2: a candidate with DNA VAF strictly below it is subclonal.
    public static double GetSubclonalVafThreshold(double clonalVaf);

    public enum ExpressionTier { Pass, Subclonal, LowExpr, NoExpr, Poor }
    public readonly record struct ExpressionEvidence(double? RnaExpression, double? RnaVaf, int? RnaDepth, double? DnaVaf);
    public sealed record ExpressionTierOptions(double ClonalVaf)
    {
        public double RnaVafCutoff { get; init; } = DefaultTumorRnaVaf;
        public int RnaDepthCutoff { get; init; } = DefaultTumorRnaDepth;
        public double ExpressionCutoff { get; init; } = DefaultExpressionCutoff;
    }
    /// The expression part of PvacseqUpdateTiers.get_tier, evaluated as if every non-expression criterion passed (Evidence source 1 item 6).
    public static ExpressionTier ClassifyExpressionTier(ExpressionEvidence evidence, ExpressionTierOptions options);

    /// Dense rank, 1 = best; descending for expression (largest = 1), ascending for binding metrics; null (NA) ranks after the last value, all NA tie.
    public static IReadOnlyList<int> DenseRank(IReadOnlyList<double?> values, bool descending);

    public readonly record struct ExpressionRankCandidate(double? AlleleExpression, IReadOnlyList<double?> Metrics, string Gene, string Change);
    /// Indices of the candidates in pVACseq order: rank sum = DenseRank(AlleleExpression, desc) + sum DenseRank(Metrics[k], asc);
    /// ties by the rank of Metrics[0], then Gene, then Change (ordinal); remaining ties keep input order (A6). All candidates must have the same Metrics count (>= 1).
    public static IReadOnlyList<int> OrderByExpressionAndBinding(IReadOnlyList<ExpressionRankCandidate> candidates);

    public enum TopScoreMetric { Median, Lowest }
    /// pVACtools --top-score-metric: median (mean of the two middle values for an even count) or minimum of per-algorithm scores. Empty -> ArgumentException.
    public static double SummarizePredictorScores(IReadOnlyList<double> scores, TopScoreMetric metric);

    /// Wells 2020: tpm > 33.
    public static bool IsAbundantTranscript(double tpm);
    /// Hundal 2020 Methods: B + F + 2 M + D / 2 on supplied ranks (rank 1 = best; lower score is better, A3).
    public static double CalculateHundalRankScore(int bindingRank, int foldChangeRank, int expressionRank, int dnaVafRank);

    /// Caller-TPM path: gene -> TPM lookup, null when the gene is absent (NA). Case-sensitive ordinal.
    public static double? LookupGeneTpm(IReadOnlyDictionary<string, double> tpmByGene, string gene);
}
```

Reuse: counts -> TPM is `TranscriptomeAnalyzer.CalculateTPM` (Annotation project; Evidence A5: needs `Oncology -> Annotation` ProjectReference, a decision for the lead; the unit's core API does not depend on it). `OncologyAnalyzer.ExpressionOutliers.cs` (cBioPortal cohort z-scores) is a different question and is not reused. MAP-QUANT-001 (B27) later supplies the TPM table; the signature above is unchanged by it.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| PassesCoverageFilter, GetFailedCriteria | NeoantigenExpression | Canonical | oracle `coverage`, `coverage_real` |
| CalculateAlleleExpression, GetAlleleExpressionCutoff | NeoantigenExpression | Canonical | oracle `allele_expr`, `allele_expr_real` |
| EstimateClonalVaf, GetSubclonalVafThreshold | NeoantigenExpression | Canonical | oracle `clonal_vaf` |
| ClassifyExpressionTier | NeoantigenExpression | Canonical | oracle `tier` (1339 rows) |
| DenseRank, OrderByExpressionAndBinding | NeoantigenExpression | Canonical | oracle `sort` |
| SummarizePredictorScores | NeoantigenExpression | Canonical | oracle `top_score` |
| IsAbundantTranscript, CalculateHundalRankScore, LookupGeneTpm | NeoantigenExpression | Canonical (small) | published constants / formula |
| TranscriptomeAnalyzer.CalculateTPM | TranscriptomeAnalyzer | Delegate | 1 smoke test (sum 1e6) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | A row with all cells NA passes the coverage filter | Yes | source 1 item 2 (oracle) |
| INV-2 | Loosening any cutoff never removes a row that passed (monotone filter) | Yes | derived from source 1 item 1 (checked on oracle rows across the 4 parameter sets: zero set keeps a superset of default) |
| INV-3 | AlleleExpression is in [0, GeneExpression] for VAF in [0,1] | Yes | arithmetic |
| INV-4 | EstimateClonalVaf is in (0, 0.6]; with purity it equals 0.5 x purity | Yes | source 1 item 5 |
| INV-5 | ClassifyExpressionTier returns Pass iff allele expression passes and the candidate is clonal | Yes | source 1 item 6 |
| INV-6 | DenseRank values are in 1..k (k = distinct non-NA values + 1 if any NA); equal values share a rank | Yes | source 1 item 7 |
| INV-7 | OrderByExpressionAndBinding returns a permutation of 0..n-1; permuting the input permutes the output consistently when keys (Gene, Change) are unique | Yes | source 1 item 7 |
| INV-8 | lowest <= median <= max of the scores | Yes | definition |

---

## 4. Test Cases

Oracle rows are loaded through `Helpers/OracleData.Open("neo_expr_pvactools_7_1_1.jsonl")`; assertion messages cite the oracle kind and row index.

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Coverage filter vs pVACseq | all `coverage` (349) and `coverage_real` (23) rows x 4 parameter sets (default / strict / lenient / zero from the meta row) | `PassesCoverageFilter` == `keep` flag in every case | source 1 items 1-2; oracle |
| M2 | Inclusive boundaries | every value exactly on its cutoff passes; one step beyond fails, per column (the oracle boundary rows; also a hand-written case `5,0.02,10,0.25,10,0.25,1.0,1.0` -> kept) | as oracle | source 1 item 1 |
| M3 | NA never filters | each column NA in turn on a passing row stays kept; a failing column plus other NA stays dropped; all-NA kept (INV-1) | as oracle | source 1 item 2; source 2 item 5 |
| M4 | Infinity | `+Infinity` in an expression/depth/VAF cell passes the lower bound; `+Infinity` NormalVaf fails (`<=`) | as oracle `inf` rows | source 1 item 2 |
| M5 | Allele expression | `CalculateAlleleExpression` on `allele_expr` rows (68) and `allele_expr_real` (316 shipped HCC1395 rows: oracle value is the string written by pVACseq) | equal within 1e-9 for non-tie rows; the two tie rows (`1.0005 x 1`, `0.0005 x 1`) within 1e-3; NA -> null | source 1 item 3; A2 |
| M6 | Allele cutoff | `GetAlleleExpressionCutoff()` = 2.5; (0.1, 0.5) -> 0.5; (0.5, 3.0) -> 15 | exact | source 1 item 4; H1 |
| M7 | Clonal VAF | `EstimateClonalVaf` on all 13 `clonal_vaf` rows, e.g. purity 0.8 -> 0.4, [0.7,0.9] -> 0.6, [0.59,0.3] -> 0.5, [0.45,0.3,0.1] -> 0.45; `GetSubclonalVafThreshold(0.4)` = 0.2 | equal within 1e-12 | source 1 item 5; H2 |
| M8 | Expression tier vs get_tier | all 1339 `tier` rows: build `ExpressionEvidence(rna_expr, rna_vaf, rna_depth, dna_vaf)` (null where JSON null) and `ExpressionTierOptions(vaf_clonal){RnaVafCutoff=trna_vaf, RnaDepthCutoff=trna_cov, ExpressionCutoff=expn_val}` | tier name equal in every row; all 5 tiers occur | source 1 item 6 |
| M9 | Tier boundaries | hand cases (defaults, clonal VAF 0.5): AlleleExpr 2.5 -> not Pass; RNA Expr 10.004 x VAF 0.25 (2.501) -> Pass; DNA VAF 0.25 -> clonal, 0.249 -> Subclonal; RNA Expr 0 + depth 11 + VAF 0.26 -> LowExpr; depth 10 -> NoExpr/Poor per oracle; all-NA expression + clonal -> Pass | as written / oracle | source 1 items 6; H1, H3 |
| M10 | Dense rank | `DenseRank([5,5,3,null,1], descending:true)` = [1,1,2,4,3]; `descending:false` = [3,3,2,4,1] (null last) | exact | source 1 item 7; H5; both vectors produced by `pandas.Series.rank(method="dense", na_option="bottom")` in U2 |
| M11 | Expression + binding order | all 12 `sort` rows: candidates from `Allele Expr` (string NA -> null), metrics in the `metric2` order (`ic50` -> "IC50 MT", `combined_percentile` -> "%ile MT", `binding_percentile` -> "IC50 %ile MT"), Gene, AA Change | the returned index order maps to the oracle `order` of AA Change values | source 1 item 7; source 2 item 4 |
| M12 | Median / lowest | all 25 `top_score` rows; [10,20,30,400] -> median 25, lowest 10 | equal within 1e-9; empty -> ArgumentException | source 1 item 8; H4 |
| M13 | Validation | purity or any VAF outside [0,1], NaN, negative depth, negative cutoffs, `Metrics` count mismatch, null arguments -> ArgumentOutOfRangeException / ArgumentException / ArgumentNullException; message names the parameter | thrown | pVACtools `float_range(0.0, 1.0)` (source 1 item 5); contract |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | GetFailedCriteria | returns exactly the violated columns in enum order, empty when kept; consistent with M1 on all oracle rows (`PassesCoverageFilter` == `Count == 0`) | as stated | derived from source 1 item 1 |
| S2 | LowExpr depth boundary | RNA depth == cutoff (10) not LowExpr, 11 is; RNA VAF == cutoff not LowExpr; both strict (oracle `tier` rows cover it, plus hand case) | as oracle | source 1 item 6 |
| S3 | Caller-TPM path | `LookupGeneTpm` present -> value, absent -> null, case-sensitive; a null TPM feeds `ReadSupport.GeneExpression = null` and the candidate is kept by the filter (NA) | as stated | Evidence A4 |
| S4 | Counts -> TPM delegate | `TranscriptomeAnalyzer.CalculateTPM` on 3 genes: TPM sums to 1e6 and the table feeds `LookupGeneTpm` + `PassesCoverageFilter` end to end | sum 1e6 (1e-6 relative) | Wagner 2012 TPM; existing TPM Evidence (only if the reference A5 is approved, else the test lives in the Annotation tests) |
| S5 | Wells constant | `IsAbundantTranscript(33.0)` false, `33.0001` true, NaN -> ArgumentOutOfRangeException | as stated | source 4 item 2 |
| S6 | Monotone filter (INV-2) | on all oracle rows `zero` keep >= `default` keep >= `strict` keep, row by row | holds | derived |
| S7 | Determinism | repeated calls identical; no culture dependence (run under `tr-TR`/`de-DE` `CultureInfo`) | identical | contract |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Hundal 2020 score | `CalculateHundalRankScore(2,3,4,6)` = 16; (1,1,1,1) = 4.5 | exact | source 3 item 3; H6; A3 direction |
| C2 | Order is permutation-invariant | shuffle (seeded) the `sort` candidates; order of AA Change identical | holds | INV-7, metamorphic |
| C3 | Allele-expression tie rounding | `0.0005 x 1` -> 0.001, `1.0005 x 1` -> 1.0 exactly as Python (needs decimal-expansion rounding) | exact | A2; only if the implementation chooses exact-tie rounding |
| C4 | median/lowest ordering | INV-8 on random seeded vectors | holds | invariant |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No test for expression thresholds or RNA VAF exists. `grep -rn "Expression" tests/.../Unit/Oncology` finds only `OncologyAnalyzer_ExpressionOutliers*` (cBioPortal z-scores, ONCO-EXPR-001) and `TranscriptomeAnalyzer_CalculateTPM*` (TPM formula).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| TPM from counts | ✅ Covered | existing TranscriptomeAnalyzer tests |
| Coverage / RNA-VAF filter, allele expression, clonal VAF, tiers, rank order, top-score scheme | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/NeoantigenExpression_Tests.cs` (M1-M13, S1-S7, C1-C4); oracle loader helper may be private to the file (`Pvactools/neo_expr_pvactools_7_1_1.jsonl`).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `Unit/Oncology/NeoantigenExpression_Tests.cs` | canonical | 13 M + 7 S + 4 C (oracle-driven M tests are single tests over all rows) |

### 5.5 Phase 7 Work Queue

(filled at U4)

### 5.6 Post-Implementation Coverage

(filled at U5)

---

## 6. Assumption Register

**Total assumptions:** 6 (design decisions; no numeric rule is assumed)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Expression unit is the caller's (TPM recommended; paper used FPKM in TCGA) | M1, M8 |
| A2 | Allele-expression rounding follows Python `round(x,3)`; ties may differ in C# (tolerance 1e-3 on the two tie rows) | M5, C3 |
| A3 | Hundal 2020 score: lower is better (paper silent) | C1 |
| A4 | Variant-to-gene TPM mapping is supplied by the caller (pVACtools reads VCF GX/TX tags) | S3 |
| A5 | `Oncology -> Annotation` ProjectReference needed only for the optional counts-to-TPM test S4 | S4 |
| A6 | Candidates equal in every sort key keep input order (pandas `sort_values` quicksort is not specified to be stable; the oracle sort cases have unique `AA Change`, so the case does not arise) | M11 |

---

## 7. Open Questions / Decisions

1. Lead: add `<EmbeddedResource Include="TestData\Pvactools\*.jsonl.gz" />` to the test csproj and decide A5 (ProjectReference Oncology -> Annotation, or S4 in the Annotation test project).
2. NEO-RANK-001 (same batch) consumes `ExpressionTier`, `OrderByExpressionAndBinding` and `SummarizePredictorScores`; its tiers PoorBinder / PoorImmunogenicity / PoorPresentation / RefMatch / PoorTranscript / Anchor / ProbPos are out of scope here and must wrap `ClassifyExpressionTier` for the expression part (single source of the expression rules).
3. MCP tool (U7): one tool `neoantigen_expression_filter` (candidates with ReadSupport -> keep flags + tiers) over the records above; MAP-QUANT-001 TPM tables arrive as a workspace handle later.
4. The Hundal 2020 paper formula and the 7.1.1 sort differ (Evidence source 3 item 3); the canonical one is the 7.1.1 code.
