using FsCheck;
using Seqeron.Genomics.Tests.TestData.Transcriptome;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for normalisation factors, the negative binomial count model with its tests and shrinkage, and the
/// moderated t-test. Each property is an identity of the published definitions.
///
/// Test Units: TRANS-EXPR-001, TRANS-DIFF-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Transcriptome")]
public class TranscriptomeCountModelProperties
{
    private static double UpperTail(double z) => StatisticsHelper.NormalUpperTail(z);

    #region TRANS-EXPR-001: normalisation factors

    /// <summary>
    /// Samples that differ only in depth have factors in the ratio of the depths, by either definition (Anders and Huber 2010),
    /// and TMM factors of 1, because TMM corrects for composition only (Robinson and Oshlack 2010).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property NormalisationFactors_ProportionalSamples_GiveTheDepths() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[] profile = Enumerable.Range(0, random.Next(1, 200)).Select(_ => (double)random.Next(1, 1000)).ToArray();
        int[] depths = Enumerable.Range(0, random.Next(1, 7)).Select(_ => random.Next(1, 50)).ToArray();
        var samples = depths.Select(d => (IReadOnlyList<double>)profile.Select(c => c * d).ToArray()).ToList();
        double geometricMean = Math.Exp(depths.Average(d => Math.Log(d)));

        foreach (var method in Enum.GetValues<SizeFactorMethod>())
            Assert.That(CalculateSizeFactors(samples, method), Is.EqualTo(depths.Select(d => d / geometricMean)).Within(1e-9));
        Assert.That(CalculateTmmFactors(samples), Is.All.EqualTo(1.0).Within(1e-9));
    });

    /// <summary>
    /// One over-expressed gene takes reads from all others. When these are equal in both samples, every log ratio that is not
    /// trimmed is log2(N_r/N_k), so the effective library sizes N·f are equal: the case TMM was made for.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property TmmFactors_OneDominantGene_EqualiseTheEffectiveLibrarySizes() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[] reference = Enumerable.Range(0, random.Next(20, 200)).Select(_ => (double)random.Next(1, 1000)).ToArray();
        double[] sample = [.. reference];
        sample[random.Next(sample.Length)] += random.Next(1000, 1_000_000);

        var factors = CalculateTmmFactors([reference, sample], referenceSample: 0);

        Assert.That(factors[0] * factors[1], Is.EqualTo(1).Within(1e-9));
        Assert.That(factors[1] * sample.Sum(), Is.EqualTo(factors[0] * reference.Sum()).Within(1e-9 * reference.Sum()));
    });

    #endregion

    #region TRANS-DIFF-001: tests of the count model

    /// <summary>
    /// The Wald p-values are the normal tails of the reported estimate and error for every alternative (Love et al. 2014,
    /// "Composite null hypotheses"), and the shorter call for two conditions is the same model.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property WaldTest_PValues_AreTheTailsOfTheirAlternative() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int first = random.Next(2, 6), second = random.Next(2, 6);
        var genes = SyntheticCounts.Genes(random, 60, [.. Enumerable.Repeat(0, first), .. Enumerable.Repeat(1, second)]);
        var design = CountModelDesign.Create(CountModelVariable.Factor("group",
            [.. Enumerable.Repeat("a", first), .. Enumerable.Repeat("b", second)]));
        double threshold = 0.1 + random.NextDouble();
        var model = FitCountModel(genes, design);

        foreach (var alternative in Enum.GetValues<FoldChangeAlternative>())
        {
            var results = model.WaldTest(design.Contrast("group", "b", "a"), log2FoldChangeThreshold: threshold, alternative: alternative);
            foreach (var result in results.Where(r => !double.IsNaN(r.PValue)))
            {
                double z = result.Log2FoldChange / result.StandardError, limit = threshold / result.StandardError;
                double expected = alternative switch
                {
                    FoldChangeAlternative.NotZero => 2 * UpperTail(Math.Abs(z)),
                    FoldChangeAlternative.GreaterAbsolute => Math.Min(1, 2 * UpperTail(Math.Abs(z) - limit)),
                    FoldChangeAlternative.LessAbsolute => Math.Max(UpperTail(limit - z), UpperTail(limit + z)),
                    FoldChangeAlternative.Greater => UpperTail(z - limit),
                    _ => UpperTail(-z - limit)
                };
                Assert.That(result.PValue, Is.EqualTo(expected).Within(1e-9 * expected + 1e-300), $"{alternative} {result}");
                Assert.That(result.AdjustedPValue, Is.NaN.Or.InRange(result.PValue * (1 - 1e-12), 1.0));
            }

            Assert.That(FindDifferentiallyExpressedFromCounts(genes.TwoGroups(first), log2FoldChangeThreshold: threshold, alternative: alternative),
                Is.EqualTo(results));
        }
    });

    /// <summary>
    /// A likelihood-ratio statistic compares nested models at the maximum of their likelihood: it is not negative, its p-value is
    /// that of χ² (for one coefficient the two normal tails of its root), and it does not depend on how the full model is coded.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property LikelihoodRatioTest_IsThatOfTheNestedModels() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int[] groups = [.. Enumerable.Repeat(0, random.Next(2, 5)), .. Enumerable.Repeat(1, random.Next(2, 5)), .. Enumerable.Repeat(2, random.Next(2, 5))];
        var genes = SyntheticCounts.Genes(random, 50, groups);
        string[] levels = groups.Select(g => "abc"[g].ToString()).ToArray();
        var reduced = CountModelDesign.InterceptOnly(groups.Length);

        IReadOnlyList<CountLikelihoodRatio> Test(string reference) =>
            FitCountModel(genes, CountModelDesign.Create(CountModelVariable.Factor("group", levels, reference))).LikelihoodRatioTest(reduced);

        foreach (var (a, c) in Test("a").Zip(Test("c")))
        {
            Assert.That(a.Statistic, Is.GreaterThanOrEqualTo(0));
            Assert.That(c.Statistic, Is.EqualTo(a.Statistic).Within(1e-3 + 1e-4 * a.Statistic));
            // χ² with two degrees of freedom: exp(−x/2).
            Assert.That(a.PValue, Is.NaN.Or.EqualTo(Math.Exp(-a.Statistic / 2)).Within(1e-9));
        }

        int[] two = groups.Select(g => g == 2 ? 1 : 0).ToArray();
        var single = FitCountModel(genes, CountModelDesign.Create(CountModelVariable.Covariate("x", two.Select(g => (double)g).ToArray())))
            .LikelihoodRatioTest(reduced);
        foreach (var result in single)
            Assert.That(result.PValue, Is.NaN.Or.EqualTo(2 * UpperTail(Math.Sqrt(result.Statistic))).Within(1e-9));
    });

    /// <summary>Comparisons of the levels of one factor add up: c/a = c/b + b/a, and a/c is the negative of c/a.</summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property Contrasts_OfOneFactor_AreAdditive() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int[] groups = [.. Enumerable.Repeat(0, 3), .. Enumerable.Repeat(1, 3), .. Enumerable.Repeat(2, 3)];
        var genes = SyntheticCounts.Genes(random, 50, groups);
        var design = CountModelDesign.Create(CountModelVariable.Factor("group", groups.Select(g => "abc"[g].ToString()).ToArray()));
        var model = FitCountModel(genes, design);

        double[] Change(string numerator, string denominator) =>
            model.WaldTest(design.Contrast("group", numerator, denominator)).Select(r => r.Log2FoldChange).ToArray();
        double[] ca = Change("c", "a"), cb = Change("c", "b"), ba = Change("b", "a"), ac = Change("a", "c");

        Assert.That(cb.Zip(ba, (x, y) => x + y), Is.EqualTo(ca).Within(1e-9));
        Assert.That(ac.Select(x => -x), Is.EqualTo(ca).Within(1e-9));
    });

    /// <summary>
    /// A prior with its only mode at 0 moves an estimate towards 0 and not past it. The s-value of a gene is the mean false sign
    /// rate of all genes that are at least as certain (Stephens 2016).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property Shrinkage_MovesEstimatesTowardsZero() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int first = random.Next(3, 6), second = random.Next(3, 6);
        var genes = SyntheticCounts.Genes(random, 60, [.. Enumerable.Repeat(0, first), .. Enumerable.Repeat(1, second)]);
        var design = CountModelDesign.Create(CountModelVariable.Factor("group",
            [.. Enumerable.Repeat("a", first), .. Enumerable.Repeat("b", second)]));
        var model = FitCountModel(genes, design);
        double[] estimates = model.WaldTest(design.Contrast("group", "b", "a")).Select(r => r.Log2FoldChange).ToArray();

        foreach (var prior in new[] { FoldChangePrior.Normal, FoldChangePrior.Cauchy })
        {
            var shrinkage = model.ShrinkFoldChanges("group_b_vs_a", prior);
            Assert.That(shrinkage.PriorScale, Is.Positive);
            foreach (var (shrunken, estimate) in shrinkage.Genes.Zip(estimates))
            {
                // The Cauchy fit also has a wide normal prior on the intercept (standard deviation 15), which shifts it, and with it the
                // difference, by |intercept|/15² over the information of the first group; 1e-4 is that of the iterative fits.
                double tolerance = prior == FoldChangePrior.Cauchy ? 0.1 : 1e-4;
                Assert.That(shrunken.Log2FoldChange * Math.Sign(estimate), Is.InRange(-tolerance, Math.Abs(estimate) + tolerance), $"{prior} {shrunken}");
                Assert.That(shrunken.FalseSignRate, Is.EqualTo(UpperTail(Math.Abs(shrunken.Log2FoldChange) / shrunken.PosteriorDeviation)).Within(1e-12));
                Assert.That(shrunken.SValue, Is.EqualTo(
                    shrinkage.Genes.Where(g => g.FalseSignRate <= shrunken.FalseSignRate).Average(g => g.FalseSignRate)).Within(1e-12));
            }
        }
    });

    #endregion

    #region TRANS-DIFF-001: moderated t-test

    /// <summary>
    /// The moderated t-statistic is the fold change over a posterior deviation shared by both alternatives (Smyth 2004; McCarthy
    /// and Smyth 2009). So a TREAT p-value rises with the threshold, starts at that of the ordinary test and is at least 0.5 when
    /// the estimate does not exceed the threshold.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property ModeratedTest_AgainstAThreshold_GetsStricterWithIt() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        bool trend = random.Next(2) == 0;
        var genes = LogValues(random, 60);

        var ordinary = FindDifferentiallyExpressedModerated(genes, log2FoldChangeThreshold: 0, meanVarianceTrend: trend);
        var previous = ordinary;
        foreach (double threshold in new[] { 0, 0.2, 0.5, 1, 3 })
        {
            var results = FindDifferentiallyExpressedModerated(genes, log2FoldChangeThreshold: threshold, meanVarianceTrend: trend, testAgainstThreshold: true);
            Assert.That(results.Select(r => r.Log2FoldChange), Is.EqualTo(ordinary.Select(r => r.Log2FoldChange)));
            foreach (var (result, before) in results.Zip(previous))
            {
                Assert.That(result.PValue, Is.GreaterThanOrEqualTo(before.PValue * (1 - 1e-9)));
                if (threshold == 0)
                    Assert.That(result.PValue, Is.EqualTo(before.PValue).Within(1e-9 * before.PValue));
                if (Math.Abs(result.Log2FoldChange) <= threshold && threshold > 0)
                    Assert.That(result.PValue, Is.GreaterThanOrEqualTo(0.5));
            }

            previous = results;
        }
    });

    /// <summary>Normal values around gene means, with gene variances from a scaled inverse χ² distribution (the model of Smyth 2004).</summary>
    internal static List<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> LogValues(Random random, int count)
    {
        int first = random.Next(2, 5), second = random.Next(2, 5);
        return Enumerable.Range(0, count).Select(g =>
        {
            double mean = 4 + 8 * random.NextDouble(), change = g % 4 == 0 ? 2 * SyntheticCounts.Normal(random) : 0;
            double deviation = 0.4 * Math.Sqrt(6 / Enumerable.Range(0, 6).Sum(_ => Math.Pow(SyntheticCounts.Normal(random), 2)));
            double[] Values(int n, double centre) => Enumerable.Range(0, n).Select(_ => centre + deviation * SyntheticCounts.Normal(random)).ToArray();
            return ("g" + g, (IReadOnlyList<double>)Values(first, mean), (IReadOnlyList<double>)Values(second, mean + change));
        }).ToList();
    }

    #endregion
}
