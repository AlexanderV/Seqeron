// TRANS-DIFF-001 — moderated t-test, over-representation, GSEA, co-expression, PCA and QC.
// Reference values: tools/review/oracles/B19/diff_stats_oracle.R (R stats, limma 3.58.1), diff_trend_oracle.R
// (limma-trend) and diff_gsea_oracle.py (exact enumeration of the null distribution, gseapy).

using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_ExpressionStatistics_Tests
{
    private static IReadOnlyList<double> V(params double[] values) => values;

    private static IReadOnlySet<string> Set(params string[] genes) => new HashSet<string>(genes);

    #region Welch t-test and fold change

    [Test]
    public void AnalyzeDifferentialExpression_UsesTheExactWelchPValue()
    {
        var results = AnalyzeDifferentialExpression(new[]
        {
            ("b", V(10, 12, 11), V(13, 15, 16)),
            ("a", V(1, 2, 3), V(7, 8, 9)),
        }).ToList();

        // R t.test: 0.0018262607 and 0.0321988216; the normal approximation gave 2.0e-13 and 5.0e-4.
        Assert.That(results.Select(r => r.GeneId), Is.EqualTo(new[] { "a", "b" }), "sorted by p-value");
        Assert.That(results[0].PValue, Is.EqualTo(0.001826260668259982).Within(1e-14));
        Assert.That(results[0].AdjustedPValue, Is.EqualTo(2 * 0.001826260668259982).Within(1e-14));
        Assert.That(results[1].PValue, Is.EqualTo(0.03219882155461838).Within(1e-13));
    }

    [Test]
    public void DifferentialExpression_ConstantGroups_HaveTheLimitingPValue()
    {
        var results = FindDifferentiallyExpressed(new[]
        {
            ("equal", V(0.1, 0.1, 0.1), V(0.1, 0.1, 0.1, 0.1)),
            ("different", V(1, 1), V(4, 4)),
        }).ToList();
        Assert.That(results.Select(r => r.PValue), Is.EqualTo(new[] { 1.0, 0.0 }));
    }

    [Test]
    public void DifferentialExpression_BothMethodsGiveTheSameResults()
    {
        var genes = new[]
        {
            ("low", V(0, 0.1, 0), V(0.4, 0.6, 0.5)), ("high", V(100, 120, 110), V(300, 280, 320)), ("same", V(5, 6, 7), V(7, 6, 5)),
        };
        foreach (double pseudocount in new[] { 1, 0.01 })
        {
            Assert.That(AnalyzeDifferentialExpression(genes, pseudocount: pseudocount),
                Is.EquivalentTo(FindDifferentiallyExpressed(genes, pseudocount: pseudocount)));
        }

        Assert.That(AnalyzeDifferentialExpression(genes), Is.EquivalentTo(FindDifferentiallyExpressed(genes)), "same default");
    }

    [Test]
    public void FoldChange_Pseudocount()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CalculateFoldChange(V(1, 3), V(8, 8), pseudocount: 0), Is.EqualTo(2).Within(1e-15), "log2(8/2)");
            Assert.That(CalculateFoldChange(V(0), V(3)), Is.EqualTo(2).Within(1e-15), "log2((3+1)/(0+1))");
            Assert.That(CalculateFoldChange(V(0), V(3), pseudocount: 0), Is.EqualTo(double.PositiveInfinity));
            Assert.That(CalculateFoldChange(V(0), V(0), pseudocount: 0), Is.Zero, "equal means");
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateFoldChange(V(1), V(2), pseudocount: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateFoldChange(V(1), V(2), pseudocount: double.NaN));
        });
    }

    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void LinearScaleMethods_RejectNegativeAndNonFiniteExpression(double value)
    {
        var genes = new[] { ("g", V(1, 2), V(value, 3)) };
        Assert.Throws<ArgumentException>(() => CalculateFoldChange(V(1, 2), V(value, 3)));
        Assert.Throws<ArgumentException>(() => FindDifferentiallyExpressed(genes).ToList());
        Assert.Throws<ArgumentException>(() => AnalyzeDifferentialExpression(genes).ToList());
    }

    #endregion

    #region Moderated t-test

    private static readonly (string, IReadOnlyList<double>, IReadOnlyList<double>)[] SixGenes =
    [
        ("g1", V(5.1, 5.3, 4.9), V(7.2, 7.0, 7.4)),
        ("g2", V(8.0, 8.1, 7.9), V(8.2, 8.0, 8.1)),
        ("g3", V(3.0, 4.5, 3.8), V(3.9, 5.0, 4.1)),
        ("g4", V(6.0, 6.01, 6.02), V(6.5, 6.51, 6.52)),
        ("g5", V(9.5, 8.0, 10.5), V(9.9, 7.7, 10.1)),
        ("g6", V(2.2, 2.6, 2.4), V(1.1, 1.5, 1.0)),
    ];

    [Test]
    public void Moderated_MatchesLimmaEBayes()
    {
        var results = FindDifferentiallyExpressedModerated(SixGenes);

        double[] p = { 6.251937668262878e-05, 0.2653470398188856, 0.3215365729181658, 8.24428207394555e-06, 0.9231728236051363, 0.001497075188250681 };
        double[] adjusted = { 0.0001875581300478863, 0.385843887501799, 0.385843887501799, 4.94656924436733e-05, 0.9231728236051363, 0.002994150376501361 };
        double[] logFc = { 2.1, 0.1, 0.5666666666666663, 0.5, -0.1, -1.2 };
        for (int i = 0; i < p.Length; i++)
        {
            Assert.That(results[i].PValue, Is.EqualTo(p[i]).Within(1e-9).Percent, results[i].GeneId);
            Assert.That(results[i].AdjustedPValue, Is.EqualTo(adjusted[i]).Within(1e-9).Percent, results[i].GeneId);
            Assert.That(results[i].Log2FoldChange, Is.EqualTo(logFc[i]).Within(1e-12), results[i].GeneId);
        }

        Assert.That(results.Where(r => r.IsSignificant).Select(r => r.GeneId), Is.EqualTo(new[] { "g1", "g6" }),
            "g4 has the smallest p-value but |log2FC| = 0.5 < 1");
    }

    // limma 3.58.1 treat, tools/review/oracles/B19/diff_threshold_oracle.R. The fold change of g4 is 0.5.
    [TestCase(0.1, new[] { 6.43084789144e-05, 0.528063175664, 0.329457791489, 1.32591935899e-05, 0.923651513548, 0.00161314070134 }, 3)]
    [TestCase(0.5, new[] { 0.0001184923739, 0.998040778527, 0.49857426497, 0.500000167849, 0.934025281026, 0.00671714651443 }, 2)]
    [TestCase(1, new[] { 0.000561112235194, 0.999956980169, 0.796429451777, 0.99999590351, 0.956362224153, 0.159433437412 }, 1)]
    public void Moderated_AgainstAThreshold_MatchesLimmaTreat(double threshold, double[] pValues, int significant)
    {
        var results = FindDifferentiallyExpressedModerated(SixGenes, log2FoldChangeThreshold: threshold, testAgainstThreshold: true);
        Assert.That(results.Select(r => r.PValue), Is.EqualTo(pValues).Within(1e-8).Percent);
        Assert.That(results.Select(r => r.AdjustedPValue), Is.EqualTo(StatisticsHelper.BenjaminiHochbergAdjust(pValues)).Within(1e-8).Percent);
        Assert.That(results.Count(r => r.IsSignificant), Is.EqualTo(significant));
    }

    [Test]
    public void Moderated_AgainstAThresholdWithTrend_MatchesLimmaTreat()
    {
        double[] expected = { 0.999955114333, 0.898907367975, 0.992476327091, 0.999899349479, 0.978743241752, 0.0200974332716 };
        var results = FindDifferentiallyExpressedModerated(
            FallingVariance(40, 3, 3), log2FoldChangeThreshold: 0.1, meanVarianceTrend: true, testAgainstThreshold: true);
        Assert.That(new[] { 1, 9, 17, 24, 32, 40 }.Select(i => results[i - 1].PValue), Is.EqualTo(expected).Within(1e-7).Percent);
    }

    [Test]
    public void Moderated_AgainstAThreshold_LimitCases()
    {
        Assert.That(FindDifferentiallyExpressedModerated(SixGenes, log2FoldChangeThreshold: 0, testAgainstThreshold: true),
            Is.EqualTo(FindDifferentiallyExpressedModerated(SixGenes, log2FoldChangeThreshold: 0)), "eBayes for a threshold of 0");
        // A single gene without variance has the standard error 0: the distance to the threshold is ±∞, or 0/0 at the threshold.
        double Constant(double second) => FindDifferentiallyExpressedModerated(
            [("g", V(1, 1), V(second, second))], log2FoldChangeThreshold: 1, testAgainstThreshold: true).Single().PValue;
        Assert.That(new[] { Constant(3), Constant(2), Constant(1.5) }, Is.EqualTo(new[] { 0.0, 1, 1 }));
        foreach (double threshold in new[] { -1, double.NaN })
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => FindDifferentiallyExpressedModerated(SixGenes, log2FoldChangeThreshold: threshold, testAgainstThreshold: true));
        }
    }

    [Test]
    public void Moderated_EqualVariances_PoolsAllGenes()
    {
        // limma: prior degrees of freedom Inf, prior variance 1.00667 = the mean of the gene variances.
        var results = FindDifferentiallyExpressedModerated(new[]
        {
            ("g1", V(1, 2, 3), V(4, 5, 6)),
            ("g2", V(5, 6.1, 7.2), V(6, 7.1, 8.2)),
            ("g3", V(2, 2.9, 3.8), V(2.5, 3.4, 4.3)),
        });
        Assert.That(results.Select(r => r.PValue),
            Is.EqualTo(new[] { 0.003253980077500919, 0.245649921853344, 0.5530194137935855 }).Within(1e-12));
    }

    [Test]
    public void Moderated_InfinitePriorWithUnequalReplicates_UsesThePlainMeanVariance()
    {
        // limma 3.58.1 squeezeVar: variances 2, 0.8, 1, 0.7025 on 2, 10, 4, 6 df give df.prior = Inf and var.prior = 1.125625,
        // their plain mean (the df-weighted pooled variance would be 0.91).
        var results = FindDifferentiallyExpressedModerated(new[]
        {
            ("a", V(1, 3), V(4, 6)),
            ("b", V(1, 3, 1, 3, 2, 2), V(4, 6, 4, 6, 5, 5)),
            ("c", V(2, 4, 3), V(5, 7, 6)),
            ("d", V(3, 5.1, 4, 4), V(3, 5, 4, 4.1)),
        });
        Assert.That(results.Select(r => r.PValue),
            Is.EqualTo(new[] { 0.00979974046204158, 6.7526906708655e-05, 0.00221106312670981, 1.0 }).Within(1e-12));
    }

    [Test]
    public void Moderated_SingleGene_IsThePooledTTest()
    {
        // Nothing to borrow from: R t.test(..., var.equal = TRUE), here with equal variances the Welch value.
        var result = FindDifferentiallyExpressedModerated(new[] { ("g", V(1, 2, 3), V(7, 8, 9)) }).Single();
        Assert.That(result.PValue, Is.EqualTo(0.001826260668259982).Within(1e-14));
    }

    // The values of diff_trend_oracle.R: the variance falls with the mean.
    private static List<(string, IReadOnlyList<double>, IReadOnlyList<double>)> FallingVariance(int genes, int first, int second)
    {
        double Value(int i, int j) => 1 + 12.0 * i / genes
            + (.1 + 2 * Math.Exp(-4.0 * i / genes)) * Math.Sin(1.3 * i * i + 2.1 * i * j) * (i % 4 == 0 ? 3 : 1)
            + (i % 5 == 0 && j > first ? 1 : 0);
        IReadOnlyList<double> Row(int i, int from, int count) => Enumerable.Range(from, count).Select(j => Value(i, j)).ToArray();
        return Enumerable.Range(1, genes).Select(i => ($"g{i}", Row(i, 1, first), Row(i, first + 1, second))).ToList();
    }

    [TestCase(5, 3, 3, new[] { 1, 2, 3, 4, 5 },
        new[] { 0.9999565104078532, 0.9998780170437696, 0.273460648495501, 0.9990204651744932, 0.0002535914432611829 })]
    [TestCase(12, 4, 2, new[] { 1, 3, 5, 8, 10, 12 },
        new[] { 0.7827361426300046, 0.3451304558030204, 0.01249976107432807, 0.7130769864386142, 0.0007926019809487999, 0.02166890427476763 })]
    [TestCase(40, 3, 3, new[] { 1, 9, 17, 24, 32, 40 },
        new[] { 0.999954938615901, 0.5787425775120267, 0.9919424802844723, 0.9891507377963324, 0.9775263067101612, 0.01863721053545838 })]
    [TestCase(35, 1, 2, new[] { 1, 8, 15, 21, 28, 35 },
        new[] { 0.7761126896064564, 0.5705944942254331, 0.009351405364795458, 0.8447638418240748, 0.569177716333946, 0.00940409226442647 })]
    public void Moderated_MeanVarianceTrend_MatchesLimmaTrend(int genes, int first, int second, int[] numbers, double[] pValues)
    {
        var results = FindDifferentiallyExpressedModerated(FallingVariance(genes, first, second), meanVarianceTrend: true);
        for (int k = 0; k < numbers.Length; k++)
            Assert.That(results[numbers[k] - 1].PValue, Is.EqualTo(pValues[k]).Within(1e-7).Percent, $"gene {numbers[k]}");
    }

    [Test]
    public void Moderated_TrendWithEqualVariances_HasTheGeometricMeanVariance()
    {
        // All 7 genes have variance 1 on 4 degrees of freedom: the regression has no residual, d0 is infinite and the prior variance
        // is exp(ln 1 − ψ(2) + ln 2). limma then uses at most the sum of all degrees of freedom, 28.
        var genes = Enumerable.Range(0, 7).Select(i => ($"g{i}", V(i, i + 1, i + 2), V(i + 1, i + 2, i + 3)));
        double t = 1 / Math.Sqrt(Math.Exp(Math.Log(2) - StatisticsHelper.Digamma(2)) * 2 / 3);
        double expected = 2 * StatisticsHelper.StudentTCdf(-t, 28);
        foreach (var r in FindDifferentiallyExpressedModerated(genes, meanVarianceTrend: true))
            Assert.That(r.PValue, Is.EqualTo(expected).Within(1e-12), r.GeneId);
    }

    [Test]
    public void Moderated_TooFewGenesOrOneMean_HasNoTrend()
    {
        var pair = new[] { ("a", V(1, 2, 3), V(4, 5, 7)), ("b", V(5, 6, 7), V(6, 7, 9)) };
        var sameMean = new[] { ("a", V(1, 2, 3), V(1, 2, 3)), ("b", V(0, 2, 4), V(0, 2, 4)), ("c", V(-3, 2, 7), V(1, 2, 3)) };
        foreach (var genes in new[] { pair, sameMean })
        {
            Assert.That(FindDifferentiallyExpressedModerated(genes, meanVarianceTrend: true).Select(r => r.PValue),
                Is.EqualTo(FindDifferentiallyExpressedModerated(genes).Select(r => r.PValue)).Within(1e-15));
        }
    }

    [Test]
    public void Moderated_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => FindDifferentiallyExpressedModerated(new[] { ("g", V(), V(1, 2)) }));
        Assert.Throws<ArgumentException>(() => FindDifferentiallyExpressedModerated(new[] { ("g", V(1), V(2)) }), "no replicate at all");
        Assert.Throws<ArgumentException>(() => FindDifferentiallyExpressedModerated(new[] { ("g", V(1, double.NaN), V(2, 3)) }));
        Assert.That(FindDifferentiallyExpressedModerated(Array.Empty<(string, IReadOnlyList<double>, IReadOnlyList<double>)>()), Is.Empty);
    }

    #endregion

    #region Over-representation

    [Test]
    public void Ora_AdjustsOverTheReportedSets()
    {
        var results = PerformOverRepresentationAnalysis(
            Set("A", "B", "C", "D", "E"),
            new[]
            {
                ("P1", "three of five", Set("A", "B", "C", "X", "Y")),
                ("P2", "one of five", Set("A", "V", "W", "X", "Y")),
                ("P3", "none", Set("X", "Y", "Z")),
            },
            1000).ToList();

        Assert.That(results.Select(r => r.PathwayId), Is.EqualTo(new[] { "P1", "P2" }));
        Assert.That(results[0].PValue, Is.EqualTo(5.99994091103146e-07).Within(1e-9).Percent, "phyper(2, 5, 995, 5, FALSE)");
        Assert.That(results[0].AdjustedPValue, Is.EqualTo(2 * results[0].PValue).Within(1e-18));
        Assert.That(results[1].AdjustedPValue, Is.EqualTo(results[1].PValue));
    }

    [Test]
    public void Ora_WholeBackground_IsCertain()
    {
        var result = PerformOverRepresentationAnalysis(Set("A"), new[] { ("P", "P", Set("A")) }, 1).Single();
        Assert.That((result.EnrichmentScore, result.PValue), Is.EqualTo((1.0, 1.0)));
    }

    [Test]
    public void Ora_BackgroundSmallerThanItsGenes_Throws() =>
        Assert.Throws<ArgumentException>(() => PerformOverRepresentationAnalysis(
            Set("A", "B", "C"), new[] { ("P", "P", Set("A", "X", "Y")) }, 4).ToList());

    #endregion

    #region GSEA

    private static readonly double[] Metric = { 3.1, 2.4, 2.0, 1.2, .9, .5, -.1, -.4, -.8, -1.5, -2.2, -2.9 };

    private static List<(string, double)> Ranked() => Metric.Select((m, i) => ($"G{i}", m)).ToList();

    private static IReadOnlySet<string> Hits(params int[] positions) => Set(positions.Select(i => $"G{i}").ToArray());

    [TestCase(new[] { 0, 1, 3, 6 }, 0.8602941176470589, 0.625)]
    [TestCase(new[] { 2, 9, 10, 11 }, -0.7674418604651163, -0.75)]
    [TestCase(new[] { 0, 5, 6, 11 }, 0.4696969696969697, -0.25)] // unweighted: +0.25 and −0.25 tie
    public void EnrichmentScore_WeightedAndUnweighted(int[] hits, double weighted, double unweighted)
    {
        Assert.That(CalculateEnrichmentScore(Ranked(), Hits(hits)), Is.EqualTo(weighted).Within(1e-12));
        Assert.That(CalculateEnrichmentScore(Ranked(), Hits(hits), weight: 0), Is.EqualTo(unweighted).Within(1e-12));
        Assert.That(CalculateEnrichmentScore(Ranked().Select(g => g.Item1).ToList(), Hits(hits)),
            Is.EqualTo(unweighted).Within(1e-12));
    }

    [Test]
    public void Gsea_ConvergesToTheExactPermutationDistribution()
    {
        // All C(12,4) = 495 gene sets: p = 2/45 and NES = 1.530125 for A; p = 0.106667 and NES = −1.405537 for B.
        const int Permutations = 100_000;
        var results = PerformGeneSetEnrichmentAnalysis(
            Ranked().AsEnumerable().Reverse(),
            new[] { ("A", "top", Hits(0, 1, 3, 6)), ("B", "bottom", Hits(2, 9, 10, 11)) },
            permutations: Permutations, minSize: 1);

        Assert.That(results[0].EnrichmentScore, Is.EqualTo(0.8602941176470589).Within(1e-12));
        Assert.That(results[0].PValue, Is.EqualTo(2.0 / 45).Within(0.005));
        Assert.That(results[0].NormalizedEnrichmentScore, Is.EqualTo(1.530124849217862).Within(0.02));
        Assert.That(results[0].LeadingEdge, Is.EqualTo(new[] { "G0", "G1", "G3" }));
        Assert.That(results[0].AdjustedPValue, Is.EqualTo(2 * results[0].PValue).Within(1e-12));
        Assert.That(results[1].PValue, Is.EqualTo(0.10666666666666667).Within(0.007));
        Assert.That(results[1].NormalizedEnrichmentScore, Is.EqualTo(-1.4055371499371572).Within(0.02));
        Assert.That(results[1].LeadingEdge, Is.EqualTo(new[] { "G9", "G10", "G11" }));
    }

    [Test]
    public void GseaFdr_PoolsTheNullScoresOfOneSign()
    {
        // gseapy.algorithm.gsea_fdr; the first by hand: 2 of the 12 null scores ≥ 0 and 1 of the 3 observed reach 1.8.
        double[] observed = [1.8, 1.1, .7, -1.4, -.6];
        double[][] nullScores =
            [[1.9, -.5, .8, -1.2], [1.0, 1.2, -.9, .6], [-1.6, .9, 1.1, -.7], [.5, -1.4, 1.5, 1.3], [-.4, .7, -1.0, 1.8]];
        Assert.That(GseaFalseDiscoveryRates(observed, nullScores),
            Is.EqualTo(new[] { .5, .75, .8333333333333334, .5, .75 }).Within(1e-12));
        Assert.That(GseaFalseDiscoveryRates([1.0, double.NaN], [[2.0, 1.0, .5], [3.0, -1, .1]]),
            Is.EqualTo(new[] { .6, double.NaN }).Within(1e-12), "a score without a null distribution does not count");
        Assert.That(GseaFalseDiscoveryRates([.5, .4], [[1.0, 1.0], [1.0, 1.0]]), Is.EqualTo(new[] { 1.0, 1.0 }), "at most 1");
    }

    [Test]
    public void Gsea_FdrConvergesToTheExactValue()
    {
        // Enumeration of all sets of 2 to 5 genes, diff_gsea_oracle.py.
        var results = PerformGeneSetEnrichmentAnalysis(
            Ranked(),
            new[]
            {
                ("A", "A", Hits(0, 1, 3, 6)), ("D", "D", Hits(1, 2, 4)), ("F", "F", Hits(4, 7, 8, 9, 11)), ("G", "G", Hits(8, 11)),
            },
            permutations: 50_000, minSize: 1);
        Assert.That(results.Select(r => r.FdrQValue),
            Is.EqualTo(new[] { 0.0588025, 0.1852160, 0.1895416, 0.2473451 }).Within(0.01));
    }

    [Test]
    public void Gsea_SizeLimitsAndInvalidInput()
    {
        var sets = new[] { ("A", "A", Hits(0, 1, 3, 6)), ("all", "all", Hits(Enumerable.Range(0, 12).ToArray())) };
        Assert.That(PerformGeneSetEnrichmentAnalysis(Ranked(), sets), Is.Empty, "default minimum size 15");
        Assert.That(PerformGeneSetEnrichmentAnalysis(Ranked(), sets, minSize: 1, permutations: 10).Select(r => r.GeneSetId),
            Is.EqualTo(new[] { "A" }), "a set of all genes has no misses");
        Assert.Throws<ArgumentException>(() => PerformGeneSetEnrichmentAnalysis(Ranked().Append(("G0", 1.0)), sets));
        Assert.Throws<ArgumentException>(() => CalculateEnrichmentScore(new[] { ("G0", double.NaN) }, Hits(0)));
    }

    #endregion

    #region Co-expression

    [Test]
    public void Pearson_ConstantProfile_IsZeroForAnyConstant()
    {
        // The mean of {0.1, 0.1, 0.1} is not 0.1 in binary; the residuals used to correlate perfectly.
        Assert.That(CalculatePearsonCorrelation(V(0.1, 0.1, 0.1), V(0.1, 0.1, 0.1)), Is.Zero);
        Assert.That(CalculatePearsonCorrelation(V(0.1, 0.1, 0.1), V(1, 2, 3)), Is.Zero);
        Assert.Throws<ArgumentException>(() => CalculatePearsonCorrelation(V(1, double.NaN), V(1, 2)));
    }

    [Test]
    public void Pearson_ExtremeMagnitudes_DoNotUnderflowOrOverflow()
    {
        Assert.That(CalculatePearsonCorrelation(V(1e-100, 2e-100, 3e-100), V(1, 2, 3)), Is.EqualTo(1).Within(1e-12));
        Assert.That(CalculatePearsonCorrelation(V(1e-100, 2e-100, 3e-100), V(3e-100, 2e-100, 1e-100)), Is.EqualTo(-1).Within(1e-12));
        Assert.That(CalculatePearsonCorrelation(V(1e100, 2e100, 3e100), V(1e100, 2e100, 3e100)), Is.EqualTo(1).Within(1e-12));
    }

    private static readonly (string, IReadOnlyList<double>)[] Profiles =
    {
        ("a", V(1, 2, 3, 4, 6)), ("b", V(2, 1, 4, 3, 7)), ("c", V(5, 4, 3, 1, 1)),
        ("d", V(9, 6, 7, 2, 1)), ("e", V(1, 5, 1, 5, 2)), ("f", V(2, 6, 1, 4, 3)),
    };

    private static string[] Clusters(IEnumerable<CoExpressionCluster> clusters) =>
        clusters.OrderBy(c => c.ClusterId).Select(c => string.Concat(c.Genes)).ToArray();

    [TestCase(1, new[] { "abcdef" })]
    [TestCase(2, new[] { "abef", "cd" })]
    [TestCase(3, new[] { "ab", "cd", "ef" })]
    [TestCase(4, new[] { "a", "b", "cd", "ef" })]
    [TestCase(5, new[] { "a", "b", "cd", "e", "f" })]
    [TestCase(9, new[] { "a", "b", "c", "d", "e", "f" })]
    public void Clusters_MatchRHclustAverageCutree(int count, string[] expected) =>
        Assert.That(Clusters(ClusterGenesByExpression(Profiles, count)), Is.EqualTo(expected));

    [Test]
    public void Clusters_DoNotDependOnGeneOrder()
    {
        var reversed = ClusterGenesByExpression(Profiles.Reverse(), 3).Select(c => string.Concat(c.Genes.Order()));
        Assert.That(reversed, Is.EquivalentTo(new[] { "ab", "cd", "ef" }));
    }

    [Test]
    public void Clusters_CorrelationThreshold_StopsJoining()
    {
        Assert.That(Clusters(ClusterGenesByExpression(Profiles, 1, correlationThreshold: 0.89)), Is.EqualTo(new[] { "a", "b", "cd", "ef" }));
        Assert.That(Clusters(ClusterGenesByExpression(Profiles, 1, correlationThreshold: 0.95)), Has.Length.EqualTo(6));
    }

    [Test]
    public void Clusters_ReportMeanCorrelationMedoidAndFunctions()
    {
        var pairs = ClusterGenesByExpression(Profiles, 3).ToList();
        Assert.That(pairs.Select(c => c.MeanCorrelation),
            Is.EqualTo(new[] { 0.8806955667454326, 0.9478594305064438, 0.9005396637415177 }).Within(1e-12));

        // y correlates with both others better than they do with each other.
        var genes = new[] { ("x", V(1, 2, 3, 4)), ("y", V(1, 2, 4, 3)), ("z", V(1, 3, 4, 2)) }
            .Concat(Enumerable.Range(0, 9).Select(i => ($"n{i}", V(4, 3 - (0.01 * i), 1, 2)))).ToArray();
        var clusters = ClusterGenesByExpression(genes, 2, functionalGeneSets: new[]
        {
            ("P1", "up", Set("x", "y", "z", "not measured")),
            ("P2", "mixed", Set("x", "n0", "n1", "n2")),
        }).ToList();
        Assert.That(clusters[0].Genes, Is.EqualTo(new[] { "x", "y", "z" }));
        Assert.That(clusters[0].RepresentativeGene, Is.EqualTo("y"));
        Assert.That(clusters[0].EnrichedFunctions, Is.EqualTo(new[] { "up" }), "p = 1/C(12,3) = 0.0045");
        Assert.That(clusters[1].EnrichedFunctions, Is.Empty);
    }

    [Test]
    public void Clusters_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ClusterGenesByExpression(Profiles, 0));
        Assert.Throws<ArgumentException>(() => ClusterGenesByExpression(new[] { ("a", V(1, 2, 3)), ("b", V(1, 2)) }, 1));
    }

    #endregion

    #region PCA

    private static readonly (string, IReadOnlyList<double>)[] Samples =
    {
        ("s1", V(2, 8, 5, 1, 3)), ("s2", V(3, 9, 4, 1.2, 7)), ("s3", V(8, 2, 5.5, 0.9, 4)), ("s4", V(9, 1, 4.5, 1.1, 8)),
    };

    [Test]
    public void Pca_MatchesRPrcomp()
    {
        // prcomp up to the arbitrary signs: here the largest loading of every component is positive.
        var pca = AnalyzePrincipalComponents(Samples, componentCount: 3);
        double[] pc1 = { 4.890873178874623, 4.381452140251644, -3.636304059063137, -5.636021260063128 };
        double[] pc2 = { -1.881220584654907, 2.411368865803819, -2.176514238284048, 1.646365957135136 };
        double[] loading1 = { -0.64568852979387, 0.745148081188506, -0.0383813135116641, 0.0076762627023328, -0.162199289017437 };
        Assert.That(pca.Scores.Select(s => s[0]), Is.EqualTo(pc1).Within(1e-12));
        Assert.That(pca.Scores.Select(s => s[1]), Is.EqualTo(pc2).Within(1e-12));
        Assert.That(pca.Loadings[0], Is.EqualTo(loading1).Within(1e-12));
        Assert.That(pca.ExplainedVariance, Is.EqualTo(new[] { 29.36840205433117, 5.600475263121345, 0.1311226825474908 }).Within(1e-12));
        Assert.That(pca.ExplainedVarianceRatio, Is.EqualTo(new[] { 0.8367066112345062, 0.1595576998040269, 0.003735688961466975 }).Within(1e-12));

        Assert.That(PerformPCA(Samples).Select(s => s.PC2), Is.EqualTo(pc2).Within(1e-12));
    }

    [Test]
    public void Pca_UsesTheMostVariableGenes()
    {
        // Genes 1 and 2 (variances 12.3 and 16.7) are kept.
        var top = PerformPCA(Samples, topGenes: 2).ToList();
        var direct = PerformPCA(Samples.Select(s => (s.Item1, (IReadOnlyList<double>)s.Item2.Take(2).ToArray()))).ToList();
        Assert.That(top, Is.EqualTo(direct));
    }

    [Test]
    public void Pca_DegenerateInput()
    {
        Assert.That(PerformPCA(new[] { ("a", V(1, 2)), ("b", V(1, 2)) }).All(s => s is (_, 0, 0)), Is.True, "no variance");
        Assert.That(PerformPCA(Array.Empty<(string, IReadOnlyList<double>)>()), Is.Empty);
        Assert.Throws<ArgumentException>(() => PerformPCA(new[] { ("a", V(1, 2)), ("b", V(1)) }));
        Assert.Throws<ArgumentException>(() => PerformPCA(new[] { ("a", V(1, 2)), ("b", V(1, double.NaN)) }));
    }

    #endregion

    #region Quality metrics

    [Test]
    public void QualityMetrics_DetectionThreshold()
    {
        double[] counts = { 0, 1, 4, 5, 6 };
        Assert.That(CalculateQualityMetrics(10, 8, 6, 2, counts), Is.EqualTo((0.8, 0.75, 0.25, 4)));
        Assert.That(CalculateQualityMetrics(10, 8, 6, 2, counts, minimumGeneReads: 5).DetectedGenes, Is.EqualTo(2), "RNA-SeQC threshold");
    }

    [Test]
    public void QualityMetrics_InvalidReadNumbers_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateQualityMetrics(-1, 0, 0, 0, V()));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateQualityMetrics(10, double.NaN, 0, 0, V()));
    }

    #endregion
}
