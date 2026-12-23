// NEO-EXPR-001 — expression filtering and weighting of neoantigen candidates (pVACtools 7.1.1)
// Evidence: docs/Evidence/NEO-EXPR-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-EXPR-001.md
// Source: pVACtools 7.1.1 (coverage_filter.py, filter.py, aggregate_all_epitopes.py, update_tiers.py, sort.py, output_parser.py),
//                 run unmodified as the oracle: https://pypi.org/project/pvactools/7.1.1/ (BSD-3-Clause-Clear)
//         Hundal J et al. (2020) Cancer Immunol Res 8(3):409-420, https://doi.org/10.1158/2326-6066.CIR-19-0401
//         Wells DK et al. (2020) Cell 183(3):818-834, https://doi.org/10.1016/j.cell.2020.09.015
//         Wagner GP, Kin K, Lynch VJ (2012) Theory Biosci 131(4):281-285, https://doi.org/10.1007/s12064-012-0162-3
//         Oracle corpus: TestData/Pvactools/neo_expr_pvactools_7_1_1.jsonl.gz (tools/review/oracles/B31/neo_expr_oracle.py)
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Oncology;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Oncology.NeoantigenExpression;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenExpression_Tests
{
    private const string Corpus = "neo_expr_pvactools_7_1_1.jsonl";
    private static readonly string[] ParameterSets = { "default", "strict", "lenient", "zero" };

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    private static IEnumerable<(int Index, JsonElement Row)> Of(params string[] kinds)
    {
        var all = Rows.Value;
        for (int i = 0; i < all.Count; i++)
            if (kinds.Contains(all[i].GetProperty("kind").GetString()))
                yield return (i, all[i]);
    }

    // ---- oracle cell parsing: pVACseq cells are strings, "NA" = missing, "inf" = sys.maxsize ----

    private static double? Num(JsonElement row, string column)
    {
        string s = row.GetProperty(column).GetString()!;
        if (s == "NA") return null;
        if (s == "inf") return double.PositiveInfinity;
        return double.Parse(s, CultureInfo.InvariantCulture);
    }

    private static int? Depth(JsonElement row, string column)
    {
        double? v = Num(row, column);
        return v is null ? null : double.IsPositiveInfinity(v.Value) ? int.MaxValue : (int)v.Value; // inf -> sys.maxsize analogue
    }

    private static ReadSupport SupportOf(JsonElement row) => new(
        Depth(row, "Normal Depth"), Num(row, "Normal VAF"), Depth(row, "Tumor DNA Depth"), Num(row, "Tumor DNA VAF"),
        Depth(row, "Tumor RNA Depth"), Num(row, "Tumor RNA VAF"), Num(row, "Gene Expression"), Num(row, "Transcript Expression"));

    private static CoverageFilterOptions OptionsOf(string set)
    {
        // The meta row lists the coverage_filter.py command-line arguments of each parameter set.
        JsonElement meta = Of("meta").Single().Row.GetProperty("params").GetProperty(set);
        var args = meta.EnumerateArray().Select(a => a.GetString()!).ToList();
        string Arg(string name, string fallback) { int i = args.IndexOf(name); return i < 0 ? fallback : args[i + 1]; }
        double D(string name, double fallback) => double.Parse(Arg(name, fallback.ToString(CultureInfo.InvariantCulture)), CultureInfo.InvariantCulture);
        int I(string name, int fallback) => int.Parse(Arg(name, fallback.ToString(CultureInfo.InvariantCulture)), CultureInfo.InvariantCulture);
        return new CoverageFilterOptions
        {
            NormalDepth = I("--normal-cov", 5), TumorDnaDepth = I("--tdna-cov", 10), TumorRnaDepth = I("--trna-cov", 10),
            NormalVaf = D("--normal-vaf", 0.02), TumorDnaVaf = D("--tdna-vaf", 0.25), TumorRnaVaf = D("--trna-vaf", 0.25),
            ExpressionCutoff = D("--expn-val", 1.0),
        };
    }

    private static double? NullableDouble(JsonElement row, string name)
        => row.GetProperty(name).ValueKind == JsonValueKind.Null ? null : row.GetProperty(name).GetDouble();

    private static int? NullableInt(JsonElement row, string name)
        => row.GetProperty(name).ValueKind == JsonValueKind.Null ? null : row.GetProperty(name).GetInt32();

    // ---------------------------------------------------------------- M1 .. M4: coverage filter

    [Test]
    public void M1_CoverageFilter_AgreesWithPvacseqOnEveryOracleRowAndParameterSet()
    {
        int checkedCases = 0;
        foreach (var (index, row) in Of("coverage", "coverage_real"))
        {
            foreach (string set in ParameterSets)
            {
                bool expected = row.GetProperty("keep").GetProperty(set).GetBoolean();
                bool actual = PassesCoverageFilter(SupportOf(row), OptionsOf(set));
                Assert.That(actual, Is.EqualTo(expected), $"oracle row {index} ({row.GetProperty("kind").GetString()}), parameter set '{set}': pVACseq coverage_filter 7.1.1 keep flag");
                checkedCases++;
            }
        }
        Assert.That(checkedCases, Is.EqualTo((349 + 23) * 4), "corpus size: 349 coverage + 23 coverage_real rows x 4 parameter sets (Evidence, TestSpec M1)");
    }

    [Test]
    public void M2_CoverageFilter_BoundariesAreInclusive()
    {
        // Evidence source 1 item 1: operators are >= and <= although the help text says "above" (code and shipped output decide).
        var onCutoffs = new ReadSupport(5, 0.02, 10, 0.25, 10, 0.25, 1.0, 1.0);
        Assert.That(PassesCoverageFilter(onCutoffs), Is.True, "every value exactly on its default cutoff is kept (hand case of TestSpec M2)");

        var oneStepBeyond = new (CoverageCriterion Column, ReadSupport Support)[]
        {
            (CoverageCriterion.NormalDepth, onCutoffs with { NormalDepth = 4 }),
            (CoverageCriterion.NormalVaf, onCutoffs with { NormalVaf = 0.0201 }),
            (CoverageCriterion.TumorDnaDepth, onCutoffs with { TumorDnaDepth = 9 }),
            (CoverageCriterion.TumorDnaVaf, onCutoffs with { TumorDnaVaf = 0.2499 }),
            (CoverageCriterion.TumorRnaDepth, onCutoffs with { TumorRnaDepth = 9 }),
            (CoverageCriterion.TumorRnaVaf, onCutoffs with { TumorRnaVaf = 0.2499 }),
            (CoverageCriterion.GeneExpression, onCutoffs with { GeneExpression = 0.9999 }),
            (CoverageCriterion.TranscriptExpression, onCutoffs with { TranscriptExpression = 0.9999 }),
        };
        foreach (var (column, support) in oneStepBeyond)
        {
            Assert.That(PassesCoverageFilter(support), Is.False, $"one step beyond the cutoff of {column} fails");
            Assert.That(GetFailedCriteria(support), Is.EqualTo(new[] { column }), $"only {column} is violated");
        }
    }

    [Test]
    public void M3_CoverageFilter_NaNeverFilters()
    {
        var passing = new ReadSupport(50, 0.0, 100, 0.5, 100, 0.5, 20.0, 20.0);
        Assert.That(PassesCoverageFilter(passing), Is.True, "reference row passes");
        // Each column NA in turn on a passing row stays kept (Evidence source 1 item 2: NA is not evaluated).
        var variants = new[]
        {
            passing with { NormalDepth = null }, passing with { NormalVaf = null }, passing with { TumorDnaDepth = null },
            passing with { TumorDnaVaf = null }, passing with { TumorRnaDepth = null }, passing with { TumorRnaVaf = null },
            passing with { GeneExpression = null }, passing with { TranscriptExpression = null },
        };
        foreach (var v in variants) Assert.That(PassesCoverageFilter(v), Is.True, $"NA column does not filter: {v}");

        // A failing column plus other NA stays dropped.
        var failing = new ReadSupport(null, null, 3, null, null, null, null, null);
        Assert.That(PassesCoverageFilter(failing), Is.False, "tumour DNA depth 3 < 10 fails regardless of the NA cells");

        // INV-1: all NA is kept.
        Assert.That(PassesCoverageFilter(default), Is.True, "INV-1: a row with every cell NA passes (oracle rows with NA cells agree through M1)");
    }

    [Test]
    public void M4_CoverageFilter_InfinityPassesLowerBoundsAndFailsUpperBound()
    {
        // pVACtools replaces the string 'inf' by sys.maxsize before comparing (Evidence source 1 item 2).
        var passing = new ReadSupport(50, 0.0, 100, 0.5, 100, 0.5, 20.0, 20.0);
        Assert.That(PassesCoverageFilter(passing with { GeneExpression = double.PositiveInfinity }), Is.True, "+Inf gene expression >= 1.0");
        Assert.That(PassesCoverageFilter(passing with { TranscriptExpression = double.PositiveInfinity }), Is.True, "+Inf transcript expression >= 1.0");
        Assert.That(PassesCoverageFilter(passing with { TumorDnaVaf = double.PositiveInfinity }), Is.True, "+Inf DNA VAF >= 0.25");
        Assert.That(PassesCoverageFilter(passing with { TumorRnaVaf = double.PositiveInfinity }), Is.True, "+Inf RNA VAF >= 0.25");
        Assert.That(PassesCoverageFilter(passing with { NormalDepth = int.MaxValue }), Is.True, "maximal normal depth >= 5");
        Assert.That(PassesCoverageFilter(passing with { NormalVaf = double.PositiveInfinity }), Is.False, "+Inf normal VAF fails <= 0.02");
        Assert.That(GetFailedCriteria(passing with { NormalVaf = double.PositiveInfinity }), Is.EqualTo(new[] { CoverageCriterion.NormalVaf }));
        // The oracle 'inf' rows (and the 100000 VAF rows, which pVACseq compares without a range check) are covered by M1.
        Assert.That(Of("coverage").Count(r => r.Row.EnumerateObject().Any(p => p.Value.ValueKind == JsonValueKind.String && p.Value.GetString() == "inf")),
            Is.GreaterThanOrEqualTo(8), "the corpus contains the inf rows exercised by M1");
    }

    // ---------------------------------------------------------------- M5, M6: allele expression

    [Test]
    public void M5_AlleleExpression_AgreesWithPvacseqRounding()
    {
        int n = 0;
        foreach (var (index, row) in Of("allele_expr", "allele_expr_real"))
        {
            double? gene = Num(row, "gene_expression");
            double? vaf = Num(row, "rna_vaf");
            double? expected = Num(row, "allele_expr");
            double? actual = CalculateAlleleExpression(gene, vaf);
            string msg = $"oracle row {index} ({row.GetProperty("kind").GetString()}): round({gene} x {vaf}, 3) in pVACtools aggregate_all_epitopes.calculate_allele_expr";
            if (expected is null) Assert.That(actual, Is.Null, msg);
            else Assert.That(actual, Is.EqualTo(expected.Value).Within(1e-9), msg); // spec allows 1e-3 only on the two tie rows; exact rounding makes them equal too
            n++;
        }
        Assert.That(n, Is.EqualTo(68 + 316), "corpus size: 68 allele_expr + 316 allele_expr_real rows");
    }

    [Test]
    public void M6_AlleleExpressionCutoff_IsVafTimesExpressionTimesTen()
    {
        Assert.That(GetAlleleExpressionCutoff(), Is.EqualTo(2.5).Within(1e-12), "0.25 x 1.0 x 10 (update_tiers.py allele_expr_threshold)");
        Assert.That(GetAlleleExpressionCutoff(0.1, 0.5), Is.EqualTo(0.5).Within(1e-12), "0.1 x 0.5 x 10");
        Assert.That(GetAlleleExpressionCutoff(0.5, 3.0), Is.EqualTo(15.0).Within(1e-12), "0.5 x 3.0 x 10");
    }

    // ---------------------------------------------------------------- M7: clonal VAF

    [Test]
    public void M7_ClonalVaf_AgreesWithPvacseqOnAllRows()
    {
        int n = 0;
        foreach (var (index, row) in Of("clonal_vaf"))
        {
            double? purity = NullableDouble(row, "purity");
            double[] vafs = row.GetProperty("dna_vafs").EnumerateArray().Select(e => e.GetDouble()).ToArray();
            double expected = row.GetProperty("vaf_clonal").GetDouble();
            Assert.That(EstimateClonalVaf(purity, vafs), Is.EqualTo(expected).Within(1e-12),
                $"oracle row {index}: purity {purity?.ToString(CultureInfo.InvariantCulture) ?? "none"}, DNA VAFs [{string.Join(", ", vafs)}]");
            n++;
        }
        Assert.That(n, Is.EqualTo(13), "13 clonal_vaf rows");
        Assert.That(EstimateClonalVaf(0.8, new[] { 0.3 }), Is.EqualTo(0.4).Within(1e-12), "purity 0.8 x 0.5");
        Assert.That(EstimateClonalVaf(null, new[] { 0.7, 0.9 }), Is.EqualTo(0.6).Within(1e-12), "no VAF below 0.6 -> 0.6");
        Assert.That(EstimateClonalVaf(null, new[] { 0.59, 0.3 }), Is.EqualTo(0.5).Within(1e-12), "largest below 0.6 (0.59) capped at 0.5");
        Assert.That(EstimateClonalVaf(null, new[] { 0.45, 0.3, 0.1 }), Is.EqualTo(0.45).Within(1e-12), "largest below 0.6, under the cap");
        Assert.That(GetSubclonalVafThreshold(0.4), Is.EqualTo(0.2).Within(1e-12), "clonal / 2");
    }

    // ---------------------------------------------------------------- M8, M9, S2: expression tiers

    private static ExpressionTier TierOf(JsonElement row) => ClassifyExpressionTier(
        new ExpressionEvidence(NullableDouble(row, "rna_expr"), NullableDouble(row, "rna_vaf"), NullableInt(row, "rna_depth"), NullableDouble(row, "dna_vaf")),
        new ExpressionTierOptions(row.GetProperty("vaf_clonal").GetDouble())
        {
            RnaVafCutoff = row.GetProperty("trna_vaf").GetDouble(),
            RnaDepthCutoff = row.GetProperty("trna_cov").GetInt32(),
            ExpressionCutoff = row.GetProperty("expn_val").GetDouble(),
        });

    [Test]
    public void M8_ExpressionTier_AgreesWithPvacseqGetTierOnAllRows()
    {
        var seen = new HashSet<ExpressionTier>();
        int n = 0;
        foreach (var (index, row) in Of("tier"))
        {
            string expected = row.GetProperty("tier").GetString()!;
            ExpressionTier actual = TierOf(row);
            Assert.That(actual.ToString(), Is.EqualTo(expected), $"oracle row {index}: {row.GetRawText()}");
            seen.Add(actual);
            n++;
        }
        Assert.That(n, Is.EqualTo(1339), "1339 tier rows");
        Assert.That(seen, Has.Count.EqualTo(5), "all five expression tiers occur in the corpus");
    }

    [Test]
    public void M9_ExpressionTier_HandCasesAtTheBoundaries()
    {
        // Defaults (RNA VAF 0.25, RNA depth 10, expression 1.0 -> allele cutoff 2.5), clonal VAF 0.5 -> subclonal threshold 0.25.
        var o = new ExpressionTierOptions(0.5);
        ExpressionTier T(double? expr, double? vaf, int? depth, double? dna) => ClassifyExpressionTier(new ExpressionEvidence(expr, vaf, depth, dna), o);

        // update_tiers.py: Allele Expr <= 2.5 fails the allele-expression criterion (strict >), hence 10 x 0.25 = 2.5 is not Pass.
        Assert.That(T(10.0, 0.25, 20, 0.5), Is.EqualTo(ExpressionTier.LowExpr), "Allele Expr 2.5 == cutoff fails; expressed (> 0) and clonal -> LowExpr");
        Assert.That(T(10.004, 0.25, 20, 0.5), Is.EqualTo(ExpressionTier.Pass), "Allele Expr round(10.004 x 0.25, 3) = 2.501 > 2.5 -> Pass");
        Assert.That(T(10.004, 0.25, 20, 0.25), Is.EqualTo(ExpressionTier.Pass), "DNA VAF == clonal / 2 (0.25) is clonal (strict <)");
        Assert.That(T(10.004, 0.25, 20, 0.249), Is.EqualTo(ExpressionTier.Subclonal), "DNA VAF 0.249 < 0.25 -> Subclonal");
        Assert.That(T(0.0, 0.26, 11, 0.5), Is.EqualTo(ExpressionTier.LowExpr), "RNA Expr 0, depth 11 > 10, VAF 0.26 > 0.25 -> LowExpr relaxation");
        Assert.That(T(0.0, 0.26, 10, 0.5), Is.EqualTo(ExpressionTier.NoExpr), "RNA depth == cutoff is not > cutoff; RNA Expr 0 -> NoExpr");
        Assert.That(T(null, null, null, 0.5), Is.EqualTo(ExpressionTier.Pass), "all-NA expression and clonal -> Pass");
        Assert.That(T(null, null, null, 0.1), Is.EqualTo(ExpressionTier.Subclonal), "all-NA expression, DNA VAF 0.1 < 0.25 -> Subclonal");
        Assert.That(T(1.0, 0.25, 20, 0.5), Is.EqualTo(ExpressionTier.LowExpr), "Allele Expr 0.25 > 0 -> low expression");
        Assert.That(T(1.0, 0.25, 20, 0.1), Is.EqualTo(ExpressionTier.Poor), "low expression but subclonal: no tier fits (LowExpr needs the clonal criterion) -> Poor");
        Assert.That(T(0.0, 0.0, 20, 0.5), Is.EqualTo(ExpressionTier.NoExpr), "RNA VAF 0 -> NoExpr");
    }

    [Test]
    public void S2_LowExprRequiresStrictlyMoreDepthAndVafThanTheCutoffs()
    {
        var o = new ExpressionTierOptions(0.5);
        Assert.That(ClassifyExpressionTier(new ExpressionEvidence(0.0, 0.25, 11, 0.5), o), Is.EqualTo(ExpressionTier.NoExpr), "RNA VAF == cutoff is not > cutoff");
        Assert.That(ClassifyExpressionTier(new ExpressionEvidence(0.0, 0.2501, 11, 0.5), o), Is.EqualTo(ExpressionTier.LowExpr), "VAF just above the cutoff, depth 11");
        Assert.That(ClassifyExpressionTier(new ExpressionEvidence(0.0, 0.2501, 10, 0.5), o), Is.EqualTo(ExpressionTier.NoExpr), "depth == cutoff");
        // The oracle 'tier' rows cover the same edges for the three parameter sets (M8).
        Assert.That(Of("tier").Any(r => r.Row.GetProperty("rna_depth").ValueKind == JsonValueKind.Number
            && r.Row.GetProperty("rna_depth").GetInt32() == r.Row.GetProperty("trna_cov").GetInt32()), Is.True, "corpus has rows with RNA depth == cutoff");
    }

    // ---------------------------------------------------------------- M10, M11: ranking

    [Test]
    public void M10_DenseRank_MatchesPandasDenseBottom()
    {
        double?[] values = { 5, 5, 3, null, 1 };
        Assert.That(DenseRank(values, descending: true), Is.EqualTo(new[] { 1, 1, 2, 4, 3 }), "pandas rank(ascending=False, method='dense', na_option='bottom')");
        Assert.That(DenseRank(values, descending: false), Is.EqualTo(new[] { 3, 3, 2, 4, 1 }), "pandas rank(ascending=True, method='dense', na_option='bottom')");
        Assert.That(DenseRank(new double?[] { null, null }, descending: true), Is.EqualTo(new[] { 1, 1 }), "all NA tie at rank 1");
        Assert.That(DenseRank(Array.Empty<double?>(), descending: true), Is.Empty, "empty input");
    }

    [Test]
    public void M11_ExpressionAndBindingOrder_AgreesWithPvacseqSort()
    {
        int n = 0;
        foreach (var (index, row) in Of("sort"))
        {
            var metricColumns = row.GetProperty("metric2").EnumerateArray().Select(m => m.GetString() switch
            {
                "ic50" => "IC50 MT",
                "combined_percentile" => "%ile MT",
                "binding_percentile" => "IC50 %ile MT",
                var other => throw new InvalidOperationException($"unexpected metric {other}"),
            }).ToArray();
            var rows = row.GetProperty("rows").EnumerateArray().ToList();
            var candidates = rows.Select(r => new ExpressionRankCandidate(
                Num(r, "Allele Expr"), metricColumns.Select(c => Num(r, c)).ToArray(), r.GetProperty("Gene").GetString()!, r.GetProperty("AA Change").GetString()!)).ToList();
            string[] expected = row.GetProperty("order").EnumerateArray().Select(e => e.GetString()!).ToArray();
            string[] actual = OrderByExpressionAndBinding(candidates).Select(i => candidates[i].Change).ToArray();
            Assert.That(actual, Is.EqualTo(expected), $"oracle row {index}: pVACseq sort.py order with metrics [{string.Join(", ", metricColumns)}]");
            n++;
        }
        Assert.That(n, Is.EqualTo(12), "12 sort rows");
    }

    [Test]
    public void M11b_Order_HandComputedRankSum()
    {
        // Allele expr {10, 5, NA} -> ranks {1, 2, 3}; IC50 {200, 50, 50} -> ranks {2, 1, 1}; sums {3, 3, 4}.
        // Tie on the sum between candidates 0 and 1 is broken by the rank of the first metric (1 < 2), so order = 1, 0, 2.
        var c = new[]
        {
            new ExpressionRankCandidate(10, new double?[] { 200 }, "A", "x"),
            new ExpressionRankCandidate(5, new double?[] { 50 }, "B", "y"),
            new ExpressionRankCandidate(null, new double?[] { 50 }, "C", "z"),
        };
        Assert.That(OrderByExpressionAndBinding(c), Is.EqualTo(new[] { 1, 0, 2 }), "hand computation in the comment above (Evidence source 1 item 7)");
        // Identical keys keep input order (A6); Gene then Change break the remaining ties ordinally.
        var tie = new[]
        {
            new ExpressionRankCandidate(1, new double?[] { 1 }, "B", "a"),
            new ExpressionRankCandidate(1, new double?[] { 1 }, "A", "b"),
            new ExpressionRankCandidate(1, new double?[] { 1 }, "A", "a"),
        };
        Assert.That(OrderByExpressionAndBinding(tie), Is.EqualTo(new[] { 2, 1, 0 }), "ties -> Gene, then Change");
    }

    // ---------------------------------------------------------------- M12: top score

    [Test]
    public void M12_MedianAndLowest_AgreeWithPvactools()
    {
        int n = 0;
        foreach (var (index, row) in Of("top_score"))
        {
            double[] scores = row.GetProperty("scores").EnumerateArray().Select(e => e.GetDouble()).ToArray();
            Assert.That(SummarizePredictorScores(scores, TopScoreMetric.Median), Is.EqualTo(row.GetProperty("median").GetDouble()).Within(1e-9), $"oracle row {index}: median of [{string.Join(", ", scores)}]");
            Assert.That(SummarizePredictorScores(scores, TopScoreMetric.Lowest), Is.EqualTo(row.GetProperty("lowest").GetDouble()).Within(1e-9), $"oracle row {index}: lowest");
            n++;
        }
        Assert.That(n, Is.EqualTo(25), "25 top_score rows");
        double[] hand = { 10, 20, 30, 400 };
        Assert.That(SummarizePredictorScores(hand, TopScoreMetric.Median), Is.EqualTo(25.0), "(20 + 30) / 2");
        Assert.That(SummarizePredictorScores(hand, TopScoreMetric.Lowest), Is.EqualTo(10.0), "minimum");
        Assert.That(() => SummarizePredictorScores(Array.Empty<double>(), TopScoreMetric.Median), Throws.ArgumentException, "empty -> ArgumentException");
    }

    // ---------------------------------------------------------------- M13: validation

    [Test]
    public void M13_Validation_ThrowsWithParameterNames()
    {
        Assert.That(() => EstimateClonalVaf(1.5, new[] { 0.3 }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("tumorPurity"));
        Assert.That(() => EstimateClonalVaf(-0.1, new[] { 0.3 }), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimateClonalVaf(null, new[] { 1.2 }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("tumorDnaVafs"));
        Assert.That(() => EstimateClonalVaf(null, new[] { double.NaN }), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimateClonalVaf(null, null!), Throws.TypeOf<ArgumentNullException>().With.Property("ParamName").EqualTo("tumorDnaVafs"));
        Assert.That(() => GetSubclonalVafThreshold(double.NaN), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => CalculateAlleleExpression(1.0, 1.5), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("rnaVaf"));
        Assert.That(() => CalculateAlleleExpression(-1.0, 0.5), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("geneExpression"));
        Assert.That(() => CalculateAlleleExpression(double.NaN, 0.5), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => GetAlleleExpressionCutoff(-0.1), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("rnaVafCutoff"));
        Assert.That(() => GetAlleleExpressionCutoff(0.25, double.NaN), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PassesCoverageFilter(default with { TumorDnaDepth = -1 }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("TumorDnaDepth"));
        Assert.That(() => PassesCoverageFilter(default with { GeneExpression = double.NaN }), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PassesCoverageFilter(default, new CoverageFilterOptions { ExpressionCutoff = -1 }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("ExpressionCutoff"));
        Assert.That(() => PassesCoverageFilter(default, new CoverageFilterOptions { TumorRnaDepth = -1 }), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => ClassifyExpressionTier(default, null!), Throws.TypeOf<ArgumentNullException>().With.Property("ParamName").EqualTo("options"));
        Assert.That(() => ClassifyExpressionTier(default, new ExpressionTierOptions(1.5)), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => ClassifyExpressionTier(new ExpressionEvidence(1, 0.5, -1, 0.5), new ExpressionTierOptions(0.5)), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => ClassifyExpressionTier(new ExpressionEvidence(1, 0.5, 5, 1.5), new ExpressionTierOptions(0.5)), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DenseRank(null!, true), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => DenseRank(new double?[] { double.NaN }, true), Throws.ArgumentException);
        Assert.That(() => OrderByExpressionAndBinding(null!), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => OrderByExpressionAndBinding(new[]
        {
            new ExpressionRankCandidate(1, new double?[] { 1 }, "A", "a"),
            new ExpressionRankCandidate(1, new double?[] { 1, 2 }, "A", "b"),
        }), Throws.ArgumentException, "metric counts differ");
        Assert.That(() => OrderByExpressionAndBinding(new[] { new ExpressionRankCandidate(1, Array.Empty<double?>(), "A", "a") }), Throws.ArgumentException, "no metric");
        Assert.That(() => SummarizePredictorScores(null!, TopScoreMetric.Median), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => SummarizePredictorScores(new[] { 1.0, double.NaN }, TopScoreMetric.Lowest), Throws.ArgumentException);
        Assert.That(() => LookupGeneTpm(null!, "G"), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => LookupGeneTpm(new Dictionary<string, double>(), null!), Throws.TypeOf<ArgumentNullException>());
    }

    // ---------------------------------------------------------------- S1 .. S7

    [Test]
    public void S1_FailedCriteria_ListsExactlyTheViolatedColumnsInEnumOrder()
    {
        var s = new ReadSupport(1, 0.5, 100, 0.1, 100, 0.5, 0.2, 5.0);
        Assert.That(GetFailedCriteria(s), Is.EqualTo(new[]
        {
            CoverageCriterion.NormalDepth, CoverageCriterion.NormalVaf, CoverageCriterion.TumorDnaVaf, CoverageCriterion.GeneExpression,
        }), "hand case: depth 1 < 5, normal VAF 0.5 > 0.02, DNA VAF 0.1 < 0.25, gene expression 0.2 < 1.0");
        Assert.That(GetFailedCriteria(new ReadSupport(5, 0.02, 10, 0.25, 10, 0.25, 1.0, 1.0)), Is.Empty, "kept row -> empty");
        foreach (var (index, row) in Of("coverage", "coverage_real"))
            foreach (string set in ParameterSets)
                Assert.That(GetFailedCriteria(SupportOf(row), OptionsOf(set)).Count == 0, Is.EqualTo(PassesCoverageFilter(SupportOf(row), OptionsOf(set))), $"oracle row {index}, set {set}: consistency with PassesCoverageFilter");
    }

    [Test]
    public void S3_CallerTpmPath_LookupAndNaBehaviour()
    {
        var tpm = new Dictionary<string, double> { ["TP53"] = 12.5, ["KRAS"] = 0.0 };
        Assert.That(LookupGeneTpm(tpm, "TP53"), Is.EqualTo(12.5), "present gene");
        Assert.That(LookupGeneTpm(tpm, "KRAS"), Is.EqualTo(0.0), "present gene with TPM 0 is 0, not NA");
        Assert.That(LookupGeneTpm(tpm, "EGFR"), Is.Null, "absent gene -> NA");
        Assert.That(LookupGeneTpm(tpm, "tp53"), Is.Null, "case-sensitive");
        var support = new ReadSupport(50, 0.0, 100, 0.5, 100, 0.5, LookupGeneTpm(tpm, "EGFR"), null);
        Assert.That(PassesCoverageFilter(support), Is.True, "an NA expression feeds ReadSupport and the candidate is kept (NA never filters)");
        Assert.That(PassesCoverageFilter(support with { GeneExpression = LookupGeneTpm(tpm, "KRAS") }), Is.False, "TPM 0 < 1.0 fails");
    }

    [Test]
    public void S4_CountsToTpm_FeedsTheLookupAndFilterEndToEnd()
    {
        // Hand computation (Wagner 2012): rates X/l = 100/1000 = 0.1, 200/4000 = 0.05, 300/2000 = 0.15, sum 0.3;
        // TPM = rate / sum x 1e6 = 333333.33, 166666.67, 500000.
        var table = TranscriptomeAnalyzer.CalculateTPM(new[] { ("A", 100.0, 1000), ("B", 200.0, 4000), ("C", 300.0, 2000) }).ToList();
        Assert.That(table.Sum(g => g.TPM), Is.EqualTo(1e6).Within(1e-6 * 1e6), "TPM sums to 1e6");
        var byGene = table.ToDictionary(g => g.GeneId, g => g.TPM);
        Assert.That(byGene["A"], Is.EqualTo(1e6 / 3).Within(1e-6));
        Assert.That(byGene["B"], Is.EqualTo(1e6 / 6).Within(1e-6));
        Assert.That(byGene["C"], Is.EqualTo(5e5).Within(1e-6));
        var support = new ReadSupport(50, 0.0, 100, 0.5, 100, 0.5, LookupGeneTpm(byGene, "A"), LookupGeneTpm(byGene, "B"));
        Assert.That(PassesCoverageFilter(support), Is.True, "TPM far above 1.0 passes");
        Assert.That(LookupGeneTpm(byGene, "D"), Is.Null, "gene without counts -> NA");
    }

    [Test]
    public void S5_WellsAbundance_IsStrictlyGreaterThan33Tpm()
    {
        Assert.That(IsAbundantTranscript(33.0), Is.False, "Wells 2020: 'greater than 33 TPM' - equality is not abundant");
        Assert.That(IsAbundantTranscript(33.0001), Is.True);
        Assert.That(IsAbundantTranscript(0.0), Is.False);
        Assert.That(() => IsAbundantTranscript(double.NaN), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => IsAbundantTranscript(-1.0), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    [Test]
    public void S6_CoverageFilter_IsMonotoneInTheCutoffs()
    {
        foreach (var (index, row) in Of("coverage", "coverage_real"))
        {
            bool Keep(string set) => row.GetProperty("keep").GetProperty(set).GetBoolean();
            Assert.That(!Keep("default") || Keep("zero"), Is.True, $"oracle row {index}: zero keeps a superset of default");
            Assert.That(!Keep("strict") || Keep("default"), Is.True, $"oracle row {index}: default keeps a superset of strict");
            var support = SupportOf(row);
            Assert.That(!PassesCoverageFilter(support, OptionsOf("default")) || PassesCoverageFilter(support, OptionsOf("zero")), Is.True, $"row {index}: INV-2 (implementation)");
            Assert.That(!PassesCoverageFilter(support, OptionsOf("strict")) || PassesCoverageFilter(support, OptionsOf("default")), Is.True, $"row {index}: INV-2 strict -> default (implementation)");
        }
    }

    [Test]
    public void S7_Determinism_AndCultureIndependence()
    {
        var saved = CultureInfo.CurrentCulture;
        try
        {
            var baseline = Of("allele_expr_real").Select(r => CalculateAlleleExpression(Num(r.Row, "gene_expression"), Num(r.Row, "rna_vaf"))).ToList();
            foreach (string culture in new[] { "tr-TR", "de-DE" })
            {
                CultureInfo.CurrentCulture = new CultureInfo(culture);
                var again = Of("allele_expr_real").Select(r => CalculateAlleleExpression(Num(r.Row, "gene_expression"), Num(r.Row, "rna_vaf"))).ToList();
                Assert.That(again, Is.EqualTo(baseline), $"allele expression identical under {culture} (repeated call)");
                Assert.That(EstimateClonalVaf(null, new[] { 0.45, 0.3 }), Is.EqualTo(0.45), $"clonal VAF under {culture}");
            }
        }
        finally { CultureInfo.CurrentCulture = saved; }
    }

    // ---------------------------------------------------------------- C1 .. C4

    [Test]
    public void C1_HundalRankScore()
    {
        Assert.That(CalculateHundalRankScore(2, 3, 4, 6), Is.EqualTo(16.0), "B + F + 2M + D/2 = 2 + 3 + 8 + 3 (Hundal 2020 Methods)");
        Assert.That(CalculateHundalRankScore(1, 1, 1, 1), Is.EqualTo(4.5), "1 + 1 + 2 + 0.5");
        Assert.That(() => CalculateHundalRankScore(0, 1, 1, 1), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    [Test]
    public void C2_Order_IsInvariantUnderInputPermutation()
    {
        var rng = new Random(20261223);
        foreach (var (index, row) in Of("sort").Where(r => r.Row.GetProperty("metric2").GetArrayLength() == 2))
        {
            var cols = row.GetProperty("metric2").EnumerateArray().Select(m => m.GetString() == "ic50" ? "IC50 MT" : "%ile MT").ToArray();
            var candidates = row.GetProperty("rows").EnumerateArray().Select(r => new ExpressionRankCandidate(
                Num(r, "Allele Expr"), cols.Select(c => Num(r, c)).ToArray(), r.GetProperty("Gene").GetString()!, r.GetProperty("AA Change").GetString()!)).ToList();
            string[] reference = OrderByExpressionAndBinding(candidates).Select(i => candidates[i].Change).ToArray();
            var shuffled = candidates.OrderBy(_ => rng.Next()).ToList();
            string[] permuted = OrderByExpressionAndBinding(shuffled).Select(i => shuffled[i].Change).ToArray();
            Assert.That(permuted, Is.EqualTo(reference), $"oracle row {index}: INV-7 (unique AA Change keys)");
        }
    }

    [Test]
    public void C3_AlleleExpression_TieRoundingFollowsPythonExactDecimalExpansion()
    {
        // Python: round(0.0005, 3) = 0.001 (binary 0.0005000000000000000104...), round(1.0005, 3) = 1.0 (binary 1.000499999999999989...).
        Assert.That(CalculateAlleleExpression(0.0005, 1.0), Is.EqualTo(0.001).Within(1e-12), "0.0005 is just above the tie in binary");
        Assert.That(CalculateAlleleExpression(1.0005, 1.0), Is.EqualTo(1.0).Within(1e-12), "1.0005 is just below the tie in binary");
        Assert.That(CalculateAlleleExpression(2.5, 0.001), Is.EqualTo(0.003).Within(1e-12), "2.5 x 0.001 = 0.0025 (binary 0.002500000000000000052...), above the tie: Python round(0.0025, 3) = 0.003");
    }

    [Test]
    public void C4_Median_IsBetweenLowestAndMax()
    {
        var rng = new Random(7);
        for (int t = 0; t < 200; t++)
        {
            double[] v = Enumerable.Range(0, rng.Next(1, 12)).Select(_ => rng.NextDouble() * 1000).ToArray();
            double lowest = SummarizePredictorScores(v, TopScoreMetric.Lowest);
            double median = SummarizePredictorScores(v, TopScoreMetric.Median);
            Assert.That(lowest, Is.LessThanOrEqualTo(median), $"INV-8 trial {t}");
            Assert.That(median, Is.LessThanOrEqualTo(v.Max()), $"INV-8 trial {t}");
        }
    }
}
