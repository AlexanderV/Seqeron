using Seqeron.Genomics.Tests.Properties;
using Seqeron.Genomics.Tests.TestData.Transcriptome;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests for normalisation factors, the count model and the moderated t-test.
/// Units: TRANS-EXPR-001, TRANS-DIFF-001.
///
/// Relations, from the definitions:
///   • ORDER: genes and the replicates of a condition are exchangeable.
///   • SWAP:  exchanging the conditions negates the fold change and keeps the p-value.
///   • SCALE: only ratios of size factors, weights and of standard deviations to fold changes matter.
///   • NEUTRAL: weights of 1, factors equal to the estimated ones and a threshold of 0 are the default.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class TranscriptomeCountModelMetamorphicTests
{
    private const double FitTolerance = 1e-5; // of the iterative fits

    private static readonly int[] Groups = [0, 0, 0, 0, 1, 1, 1, 1];

    private static readonly CountModelVariable Condition = CountModelVariable.Factor("condition", Groups.Select(g => "ab"[g].ToString()).ToArray());

    private static List<(string GeneId, IReadOnlyList<double> Counts)> Genes(int seed) => SyntheticCounts.Genes(new Random(seed), 60, Groups);

    private static IReadOnlyList<CountDifferentialExpression> Test(
        IEnumerable<(string, IReadOnlyList<double>)> genes, CountNormalization? normalization = null, IReadOnlyList<IReadOnlyList<double>>? weights = null)
    {
        var design = CountModelDesign.Create(Condition);
        return FitCountModel(genes, design, normalization: normalization, observationWeights: weights).WaldTest(design.Contrast("condition_b_vs_a"));
    }

    private static void AssertSame(IEnumerable<CountDifferentialExpression> actual, IEnumerable<CountDifferentialExpression> expected, double sign = 1)
    {
        Assert.That(actual.Select(r => r.GeneId), Is.EqualTo(expected.Select(r => r.GeneId)));
        foreach (var (a, e) in actual.Zip(expected))
        {
            Assert.That(sign * a.Log2FoldChange, Is.EqualTo(e.Log2FoldChange).Within(FitTolerance), e.GeneId);
            Assert.That(a.StandardError, Is.EqualTo(e.StandardError).Within(FitTolerance), e.GeneId);
            Assert.That(a.PValue, Is.EqualTo(e.PValue).Within(FitTolerance), e.GeneId);
            Assert.That(a.AdjustedPValue, Is.EqualTo(e.AdjustedPValue).Within(10 * FitTolerance), e.GeneId);
        }
    }

    #region Normalisation factors

    [Test]
    public void SizeFactors_OneSampleSequencedDeeper_ChangeByTheDepth([Range(1, 5)] int seed, [Values] SizeFactorMethod method)
    {
        var samples = Genes(seed).Samples();
        const double depth = 3;

        var factors = CalculateSizeFactors(samples, method);
        var deeper = CalculateSizeFactors([samples[0].Select(c => c * depth).ToArray(), .. samples.Skip(1)], method);

        // The factors are defined up to the geometric mean of the reference, so their ratios are compared.
        Assert.That(deeper.Skip(1).Select(f => deeper[0] / f), Is.EqualTo(factors.Skip(1).Select(f => depth * factors[0] / f)).Within(1e-9));
    }

    [Test]
    public void NormalisationFactors_GeneOrder_DoesNotMatter([Range(1, 5)] int seed)
    {
        var genes = Genes(seed);
        var random = new Random(seed);
        var samples = genes.Samples();
        var shuffled = genes.OrderBy(_ => random.Next()).ToList().Samples();

        Assert.That(CalculateTmmFactors(shuffled), Is.EqualTo(CalculateTmmFactors(samples)).Within(1e-12));
        Assert.That(CalculateSizeFactors(shuffled), Is.EqualTo(CalculateSizeFactors(samples)).Within(1e-12));
        Assert.That(CalculateSizeFactors(shuffled, SizeFactorMethod.PositiveCounts),
            Is.EqualTo(CalculateSizeFactors(samples, SizeFactorMethod.PositiveCounts)).Within(1e-12));
    }

    /// <summary>All counts times c: M and A are unchanged and all weights are c times as large (TMM is a weighted mean).</summary>
    [Test]
    public void TmmFactors_AllCountsScaled_AreTheSame([Range(1, 5)] int seed)
    {
        var samples = Genes(seed).Samples();

        var scaled = samples.Select(s => (IReadOnlyList<double>)s.Select(c => 4 * c).ToArray()).ToList();

        Assert.That(CalculateTmmFactors(scaled), Is.EqualTo(CalculateTmmFactors(samples)).Within(1e-12));
    }

    /// <summary>A gene without reads has no log ratio with any sample: it is no information for the factors.</summary>
    [Test]
    public void NormalisationFactors_GenesWithoutReads_ChangeNothing([Range(1, 5)] int seed)
    {
        var samples = Genes(seed).Samples();
        var padded = samples.Select(s => (IReadOnlyList<double>)s.Concat(new double[100]).ToArray()).ToList();

        Assert.That(CalculateSizeFactors(padded), Is.EqualTo(CalculateSizeFactors(samples)).Within(1e-12));
        Assert.That(CalculateSizeFactors(padded, SizeFactorMethod.PositiveCounts),
            Is.EqualTo(CalculateSizeFactors(samples, SizeFactorMethod.PositiveCounts)).Within(1e-12));
        Assert.That(CalculateTmmFactors(padded, referenceSample: 0), Is.EqualTo(CalculateTmmFactors(samples, referenceSample: 0)).Within(1e-12));
    }

    #endregion

    #region Count model

    [Test]
    public void CountModel_ConditionsSwapped_NegateTheFoldChange([Range(1, 4)] int seed)
    {
        var genes = Genes(seed);

        var swapped = Test(genes.Select(g => (g.GeneId, (IReadOnlyList<double>)g.Counts.Skip(4).Concat(g.Counts.Take(4)).ToArray())));

        AssertSame(swapped, Test(genes), sign: -1);
    }

    [Test]
    public void CountModel_GeneAndReplicateOrder_DoNotMatter([Range(1, 4)] int seed)
    {
        var genes = Genes(seed);
        var random = new Random(seed);
        int[] samples = [.. Enumerable.Range(0, 4).OrderBy(_ => random.Next()), .. Enumerable.Range(4, 4).OrderBy(_ => random.Next())];

        var shuffled = Test(genes.OrderBy(_ => random.Next()).Select(g => (g.GeneId, (IReadOnlyList<double>)samples.Select(s => g.Counts[s]).ToArray())));

        AssertSame(shuffled.OrderBy(r => r.GeneId), Test(genes).OrderBy(r => r.GeneId));
    }

    [Test]
    public void CountModel_NeutralWeightsAndFactors_GiveTheDefault([Range(1, 4)] int seed)
    {
        var genes = Genes(seed);
        var expected = Test(genes);
        double[] factors = [.. CalculateSizeFactors(genes.Samples())];

        AssertSame(Test(genes, CountNormalization.MedianOfRatios), expected);
        AssertSame(Test(genes, CountNormalization.FromSizeFactors(factors)), expected);
        AssertSame(Test(genes, CountNormalization.FromGeneFactors(genes.Select(_ => factors).ToList())), expected);
        AssertSame(Test(genes, weights: genes.Select((_, i) => (IReadOnlyList<double>)Enumerable.Repeat(0.1 + i, Groups.Length).ToArray()).ToList()), expected);
    }

    /// <summary>
    /// A covariate measured in another unit has a coefficient in that unit: the fold change per unit scales, the test does not.
    /// </summary>
    [Test]
    public void CountModel_CovariateInAnotherUnit_ScalesItsCoefficient([Range(1, 4)] int seed)
    {
        var genes = Genes(seed);
        double[] values = [-2, 0, 1, 3, -1, 0.5, 2, -3];

        var unit = Test(1);
        var tenth = Test(10);

        AssertSame(tenth.Select(r => r with { Log2FoldChange = 10 * r.Log2FoldChange, StandardError = 10 * r.StandardError }), unit);

        IReadOnlyList<CountDifferentialExpression> Test(double factor)
        {
            var design = CountModelDesign.Create(CountModelVariable.Covariate("dose", values.Select(v => factor * v).ToArray()), Condition);
            return FitCountModel(genes, design).WaldTest(design.Contrast("dose"));
        }
    }

    /// <summary>The columns of a design are only its coordinates: a column per group gives the contrast of the reference coding.</summary>
    [Test]
    public void CountModel_OneColumnPerGroup_GivesTheSameTest([Range(1, 4)] int seed)
    {
        var genes = Genes(seed);
        var columns = new double[Groups.Length, 2];
        for (int j = 0; j < Groups.Length; j++)
            columns[j, Groups[j]] = 1;
        var design = CountModelDesign.FromMatrix(["a", "b"], columns);

        AssertSame(FitCountModel(genes, design).WaldTest(design.Contrast([-1, 1])), Test(genes));
    }

    /// <summary>The composite nulls are mirror images: "greater" for one direction is "less" for the other.</summary>
    [Test]
    public void ThresholdTests_ConditionsSwapped_ExchangeTheDirections([Range(1, 4)] int seed)
    {
        var genes = Genes(seed).TwoGroups(4);
        var swapped = genes.Select(g => (g.Item1, g.Item3, g.Item2)).ToList();

        foreach (var (alternative, mirrored) in new[]
        {
            (FoldChangeAlternative.Greater, FoldChangeAlternative.Less), (FoldChangeAlternative.Less, FoldChangeAlternative.Greater),
            (FoldChangeAlternative.GreaterAbsolute, FoldChangeAlternative.GreaterAbsolute), (FoldChangeAlternative.LessAbsolute, FoldChangeAlternative.LessAbsolute)
        })
        {
            AssertSame(FindDifferentiallyExpressedFromCounts(swapped, log2FoldChangeThreshold: 0.5, alternative: mirrored),
                FindDifferentiallyExpressedFromCounts(genes, log2FoldChangeThreshold: 0.5, alternative: alternative), sign: -1);
        }
    }

    /// <summary>Priors centred at 0 have no direction, and the prior scale belongs to all genes, so their order is irrelevant.</summary>
    [Test]
    public void Shrinkage_ConditionsSwappedAndGenesShuffled_NegatesTheEstimates(
        [Range(1, 3)] int seed, [Values(FoldChangePrior.Normal, FoldChangePrior.Cauchy)] FoldChangePrior prior)
    {
        var genes = Genes(seed);
        var random = new Random(seed);
        var changed = genes.OrderBy(_ => random.Next()).Select(g => (g.GeneId, (IReadOnlyList<double>)g.Counts.Skip(4).Concat(g.Counts.Take(4)).ToArray()));

        var expected = Shrink(genes);
        var actual = Shrink(changed);

        // Two nested optimisations; the Cauchy fit also has a wide normal prior (standard deviation 15) on the intercept, which is the
        // level of the other condition after the swap.
        double tolerance = prior == FoldChangePrior.Cauchy ? 0.02 : 1e-3;
        Assert.That(actual.PriorScale, Is.EqualTo(expected.PriorScale).Within(tolerance * expected.PriorScale));
        foreach (var (a, e) in actual.Genes.OrderBy(g => g.GeneId).Zip(expected.Genes.OrderBy(g => g.GeneId)))
        {
            Assert.That(-a.Log2FoldChange, Is.EqualTo(e.Log2FoldChange).Within(tolerance), e.GeneId);
            Assert.That(a.SValue, Is.EqualTo(e.SValue).Within(tolerance), e.GeneId);
        }

        FoldChangeShrinkage Shrink(IEnumerable<(string, IReadOnlyList<double>)> input) =>
            FitCountModel(input, CountModelDesign.Create(Condition)).ShrinkFoldChanges("condition_b_vs_a", prior);
    }

    #endregion

    #region Moderated t-test

    /// <summary>
    /// A constant added to all log values (another unit of expression) and a factor on them (another base of the logarithm) leave
    /// the moderated t-statistic as it is; the factor scales the fold change.
    /// </summary>
    [Test]
    public void ModeratedTest_AnotherUnitOrBase_GivesTheSamePValues([Range(1, 5)] int seed, [Values] bool trend)
    {
        var genes = TranscriptomeCountModelProperties.LogValues(new Random(seed), 80);
        const double factor = 2.5, shift = 3;

        var expected = FindDifferentiallyExpressedModerated(genes, meanVarianceTrend: trend);
        var actual = FindDifferentiallyExpressedModerated(
            genes.Select(g => (g.GeneId, Transform(g.Condition1), Transform(g.Condition2))), meanVarianceTrend: trend);

        foreach (var (a, e) in actual.Zip(expected))
        {
            Assert.That(a.Log2FoldChange, Is.EqualTo(factor * e.Log2FoldChange).Within(1e-9));
            Assert.That(a.PValue, Is.EqualTo(e.PValue).Within(1e-7));
        }

        static IReadOnlyList<double> Transform(IReadOnlyList<double> values) => values.Select(v => factor * v + shift).ToArray();
    }

    [Test]
    public void ModeratedTest_ConditionsSwapped_NegateTheFoldChange([Range(1, 5)] int seed, [Values] bool againstThreshold)
    {
        var genes = TranscriptomeCountModelProperties.LogValues(new Random(seed), 80);

        var expected = FindDifferentiallyExpressedModerated(genes, testAgainstThreshold: againstThreshold);
        var actual = FindDifferentiallyExpressedModerated(genes.Select(g => (g.GeneId, g.Condition2, g.Condition1)), testAgainstThreshold: againstThreshold);

        Assert.That(actual.Select(r => -r.Log2FoldChange), Is.EqualTo(expected.Select(r => r.Log2FoldChange)).Within(1e-12));
        Assert.That(actual.Select(r => r.PValue), Is.EqualTo(expected.Select(r => r.PValue)).Within(1e-12));
        Assert.That(actual.Select(r => r.IsSignificant), Is.EqualTo(expected.Select(r => r.IsSignificant)));
    }

    #endregion

    #region Enrichment, clusters, components

    /// <summary>
    /// The list read from the other end with the opposite metric is the same comparison of the conditions: the score changes its
    /// sign. A factor on the metric cancels in P_hit.
    /// </summary>
    [Test]
    public void EnrichmentScore_ReversedOrScaledMetric([Range(1, 10)] int seed)
    {
        var random = new Random(seed);
        var ranked = Enumerable.Range(0, 100).Select(i => (GeneId: "g" + i, Metric: 6 * random.NextDouble() - 3)).OrderByDescending(g => g.Metric).ToList();
        var set = ranked.Where(_ => random.Next(6) == 0).Select(g => g.GeneId).ToHashSet();

        double score = CalculateEnrichmentScore(ranked, set);

        Assert.That(CalculateEnrichmentScore(ranked.AsEnumerable().Reverse().Select(g => (g.GeneId, -g.Metric)).ToList(), set), Is.EqualTo(-score).Within(1e-12));
        Assert.That(CalculateEnrichmentScore(ranked.Select(g => (g.GeneId, 5 * g.Metric)).ToList(), set), Is.EqualTo(score).Within(1e-12));
    }

    /// <summary>Pearson correlation ignores unit and origin of every profile, and clusters have no order.</summary>
    [Test]
    public void CoExpressionClusters_RescaledAndShuffledProfiles_AreTheSame([Range(1, 10)] int seed)
    {
        var random = new Random(seed);
        var profiles = Enumerable.Range(0, 30).Select(g =>
            (GeneId: "g" + g, Expression: (IReadOnlyList<double>)Enumerable.Range(0, 8).Select(_ => random.NextDouble()).ToArray())).ToList();
        var changed = profiles.OrderBy(_ => random.Next()).Select(p =>
        {
            double factor = 0.5 + random.NextDouble(), shift = random.NextDouble();
            return (p.GeneId, (IReadOnlyList<double>)p.Expression.Select(v => factor * v + shift).ToArray());
        });

        Assert.That(Partition(changed), Is.EquivalentTo(Partition(profiles)));

        static IEnumerable<string> Partition(IEnumerable<(string, IReadOnlyList<double>)> input) =>
            ClusterGenesByExpression(input, 6).Select(c => string.Join(' ', c.Genes.Order()));
    }

    /// <summary>Genes are centred, so a constant per gene does not move the samples.</summary>
    [Test]
    public void PrincipalComponents_GeneLevelsShifted_KeepTheScores([Range(1, 5)] int seed)
    {
        var random = new Random(seed);
        double[] shifts = Enumerable.Range(0, 40).Select(_ => 10 * random.NextDouble()).ToArray();
        var samples = Enumerable.Range(0, 6).Select(s =>
            ("s" + s, (IReadOnlyList<double>)shifts.Select((_, g) => (g + 1) * random.NextDouble()).ToArray())).ToList();

        var expected = AnalyzePrincipalComponents(samples);
        var actual = AnalyzePrincipalComponents(samples.Select(s => (s.Item1, (IReadOnlyList<double>)s.Item2.Zip(shifts, (v, d) => v + d).ToArray())));

        Assert.That(actual.ExplainedVariance, Is.EqualTo(expected.ExplainedVariance).Within(1e-9));
        for (int k = 0; k < 2; k++) // the sign of a component is arbitrary
            Assert.That(actual.Scores.Select(s => Math.Abs(s[k])), Is.EqualTo(expected.Scores.Select(s => Math.Abs(s[k]))).Within(1e-9));
    }

    #endregion
}
