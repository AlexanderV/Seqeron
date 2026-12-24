using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for normalisation factors, the count model (designs, weights, factors per gene, thresholds, likelihood-ratio test,
/// shrinkage), the moderated t-test and the expression statistics. Units: TRANS-EXPR-001, TRANS-DIFF-001.
///
/// Strategies (docs/checklists/03_FUZZING.md): RB — random count tables with empty genes, outliers, constant rows and fractional
/// or huge values; BE — empty tables, one gene, no residual degree of freedom; MC — negative and non-finite values, ragged tables,
/// designs that are not of full rank. Every input has to give well-formed results, or the documented exception.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class TranscriptomeCountModelFuzzTests
{
    #region Input

    private static double[] RandomCounts(Random random, int samples)
    {
        double level = Math.Pow(10, 5 * random.NextDouble() - 1);
        return random.Next(8) switch
        {
            0 => new double[samples],
            1 => Enumerable.Repeat(Math.Round(level), samples).ToArray(),
            2 => [.. Enumerable.Repeat(0.0, samples - 1), Math.Round(1000 * level)], // one outlier
            3 => Enumerable.Range(0, samples).Select(_ => level * random.NextDouble()).ToArray(), // estimated counts
            4 => Enumerable.Range(0, samples).Select(j => j < samples / 2 ? 0.0 : random.Next(1000)).ToArray(),
            _ => Enumerable.Range(0, samples).Select(_ => Math.Round(level * Math.Exp(2 * random.NextDouble()))).ToArray()
        };
    }

    /// <summary>Random genes and one with reads everywhere, which the median-of-ratios method needs.</summary>
    private static List<(string, IReadOnlyList<double>)> RandomGenes(Random random, int samples) =>
        Enumerable.Range(0, random.Next(40)).Select(i => ("g" + i, (IReadOnlyList<double>)RandomCounts(random, samples)))
            .Append(("common", Enumerable.Range(0, samples).Select(_ => (double)random.Next(1, 500)).ToArray())).ToList();

    private static void AssertPValue(double p, double adjusted)
    {
        Assert.That(p, Is.NaN.Or.InRange(0.0, 1.0));
        Assert.That(adjusted, double.IsNaN(p) ? Is.NaN : Is.NaN.Or.InRange(p * (1 - 1e-12), 1.0));
    }

    #endregion

    #region Normalisation factors

    [Test]
    public void NormalisationFactors_RandomTables_ArePositive([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        int samples = random.Next(2, 8);
        var genes = RandomGenes(random, samples);
        var table = Enumerable.Range(0, samples).Select(j => (IReadOnlyList<double>)genes.Select(g => g.Item2[j]).ToArray()).ToList();

        foreach (var method in Enum.GetValues<SizeFactorMethod>())
        {
            var factors = CalculateSizeFactors(table, method);
            Assert.That(factors, Has.Count.EqualTo(samples).And.All.GreaterThan(0));
            Assert.That(factors, Is.All.Matches<double>(double.IsFinite));
        }

        var tmm = CalculateTmmFactors(table, random.Next(2) == 0 ? null : random.Next(samples), 0.49 * random.NextDouble(), 0.49 * random.NextDouble());
        Assert.That(tmm, Has.Count.EqualTo(samples).And.All.GreaterThan(0));
        Assert.That(tmm.Sum(Math.Log), Is.Zero.Within(1e-9), "the product is 1");
    }

    [Test]
    public void NormalisationFactors_InvalidTables_Throw()
    {
        Assert.That(CalculateSizeFactors([]), Is.Empty);
        Assert.That(CalculateTmmFactors([]), Is.Empty);
        foreach (double bad in new[] { -1, double.NaN, double.PositiveInfinity })
        {
            Assert.That(() => CalculateSizeFactors([[1, bad], [1, 2]]), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => CalculateTmmFactors([[1, bad], [1, 2]]), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => CountNormalization.FromSizeFactors([1, bad]), Throws.ArgumentException);
            Assert.That(() => CountNormalization.FromGeneFactors([[1, bad]]), Throws.ArgumentException);
        }

        Assert.That(() => CalculateSizeFactors([[1, 2], [1]]), Throws.ArgumentException);
        Assert.That(() => CalculateSizeFactors([[1, 0], [0, 1]]), Throws.ArgumentException, "no gene with reads in every sample");
        Assert.That(() => CalculateSizeFactors([[0, 0], [0, 1]], SizeFactorMethod.PositiveCounts), Throws.ArgumentException);
        Assert.That(() => CalculateSizeFactors([[1]], (SizeFactorMethod)7), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => CalculateTmmFactors([[0], [1]]), Throws.ArgumentException);
        Assert.That(() => CalculateTmmFactors([[1], [1]], referenceSample: 2), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => CalculateTmmFactors([[1], [1]], logRatioTrim: 0.5), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => CalculateTmmFactors([[1], [1]], sumTrim: -0.1), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion

    #region Count model

    [Test]
    public void CountModel_RandomTables_GiveWellFormedResults([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        int first = random.Next(1, 9), second = random.Next(first == 1 ? 2 : 1, 9), samples = first + second;
        var genes = RandomGenes(random, samples);
        double threshold = random.NextDouble() + 0.01;
        var alternative = (FoldChangeAlternative)random.Next(5);

        var design = CountModelDesign.Create(CountModelVariable.Factor("c", [.. Enumerable.Repeat("a", first), .. Enumerable.Repeat("b", second)]));
        var model = FitCountModel(genes, design, random.Next(2) == 0,
            random.Next(2) == 0 ? null : CountNormalization.FromSizeFactors(Enumerable.Range(0, samples).Select(_ => 0.2 + random.NextDouble()).ToArray()),
            random.Next(2) == 0 ? null : genes.Select(_ => (IReadOnlyList<double>)Enumerable.Range(0, samples).Select(_ => random.Next(6) == 0 ? 0 : 1 - random.NextDouble()).ToArray()).ToList());

        var wald = model.WaldTest(design.Contrast("c", "b", "a"), 0.1, threshold, random.Next(2) == 0, alternative);
        Assert.That(wald.Select(r => r.GeneId), Is.EqualTo(genes.Select(g => g.Item1)));
        foreach (var (r, counts) in wald.Zip(genes.Select(g => g.Item2)))
        {
            AssertPValue(r.PValue, r.AdjustedPValue);
            Assert.That(r.BaseMean, Is.GreaterThanOrEqualTo(0).And.Not.NaN);
            Assert.That(r.StandardError, Is.NaN.Or.GreaterThanOrEqualTo(0));
            Assert.That(double.IsInfinity(r.Log2FoldChange), Is.False);
            Assert.That(r.IsSignificant && !(r.AdjustedPValue < 0.1), Is.False);
            if (counts.All(c => c == 0))
                Assert.That((r.Log2FoldChange, r.PValue), Is.EqualTo((double.NaN, double.NaN)));
        }

        foreach (var r in model.LikelihoodRatioTest(CountModelDesign.InterceptOnly(samples)))
        {
            AssertPValue(r.PValue, r.AdjustedPValue);
            Assert.That(r.Statistic, Is.NaN.Or.GreaterThanOrEqualTo(0.0));
        }

        foreach (var prior in new[] { FoldChangePrior.Normal, FoldChangePrior.Cauchy })
        {
            var shrinkage = model.ShrinkFoldChanges("c_b_vs_a", prior);
            Assert.That(shrinkage.PriorScale, Is.Positive);
            foreach (var r in shrinkage.Genes)
            {
                Assert.That(double.IsInfinity(r.Log2FoldChange), Is.False);
                Assert.That(r.FalseSignRate, Is.NaN.Or.InRange(0.0, 0.5));
                Assert.That(r.SValue, Is.NaN.Or.InRange(0.0, r.FalseSignRate + 1e-12), "a mean of smaller rates");
            }
        }
    }

    [Test]
    public void CountModel_CovariatesAndSeveralGroups_GiveWellFormedResults([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        int samples = random.Next(8, 14);
        var genes = RandomGenes(random, samples);
        var group = CountModelVariable.Factor("group", Enumerable.Range(0, samples).Select(j => "abc"[j % 3].ToString()).ToArray(), "b");
        var dose = CountModelVariable.Covariate("dose", Enumerable.Range(0, samples).Select(_ => 4 * random.NextDouble() - 2).ToArray());
        var design = CountModelDesign.Create(group, dose);
        Assert.That(design.CoefficientNames, Is.EqualTo(new[] { "Intercept", "group_a_vs_b", "group_c_vs_b", "dose" }));

        var model = FitCountModel(genes, design);

        foreach (var contrast in new[] { design.Contrast("dose"), design.Contrast("group", "c", "a"), design.Contrast([0, 1, 1, random.NextDouble()]) })
        {
            foreach (var r in model.WaldTest(contrast))
                AssertPValue(r.PValue, r.AdjustedPValue);
        }

        foreach (var reduced in new[] { CountModelDesign.InterceptOnly(samples), CountModelDesign.Create(group), CountModelDesign.Create(dose) })
        {
            foreach (var r in model.LikelihoodRatioTest(reduced))
                AssertPValue(r.PValue, r.AdjustedPValue);
        }
    }

    [Test]
    public void CountModel_InvalidInput_Throws()
    {
        var design = CountModelDesign.Create(CountModelVariable.Factor("c", ["a", "a", "b", "b"]));
        (string, IReadOnlyList<double>)[] genes = [("g", new double[] { 1, 2, 3, 4 })];
        Assert.That(FitCountModel([], design).WaldTest(design.Contrast("c_b_vs_a")), Is.Empty);
        foreach (double bad in new[] { -1, double.NaN, double.PositiveInfinity })
        {
            Assert.That(() => FitCountModel([("g", new[] { 1, 2, 3, bad })], design), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => FitCountModel(genes, design, observationWeights: [new[] { 1, 1, 1, bad }]), Throws.InstanceOf<ArgumentException>());
        }

        Assert.That(() => FitCountModel([("g", new double[] { 1, 2, 3 })], design), Throws.ArgumentException);
        Assert.That(() => FitCountModel([("g", new[] { 1, 2, 3, 1e17 })], design), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => FitCountModel(genes, design, normalization: CountNormalization.FromSizeFactors([1, 1])), Throws.ArgumentException);
        Assert.That(() => FitCountModel([("g", new double[] { 1, 2 })], CountModelDesign.Create(CountModelVariable.Factor("c", ["a", "b"]))),
            Throws.ArgumentException, "no residual degree of freedom");
        Assert.That(() => CountModelVariable.Factor("c", ["a", "a"]), Throws.ArgumentException);
        Assert.That(() => CountModelVariable.Factor("c", ["a", "b"], "x"), Throws.ArgumentException);
        Assert.That(() => CountModelDesign.Create(), Throws.ArgumentException);
        Assert.That(() => CountModelDesign.Create(CountModelVariable.Factor("c", ["a", "b"]), CountModelVariable.Covariate("d", [1, 2, 3])), Throws.ArgumentException);
        Assert.That(() => CountModelDesign.FromMatrix(["a", "b"], new double[,] { { 1, 1 }, { 1, 1 }, { 1, 1 } }), Throws.ArgumentException, "rank 1");
        Assert.That(() => design.Contrast("c", "a", "a"), Throws.ArgumentException);
        Assert.That(() => design.Contrast("x"), Throws.ArgumentException);
        Assert.That(() => design.Contrast([0, 0]), Throws.ArgumentException);
        Assert.That(() => design.Contrast([0, double.NaN]), Throws.ArgumentException);

        var model = FitCountModel(genes, design);
        Assert.That(() => model.WaldTest(CountModelDesign.InterceptOnly(4).Contrast("Intercept")), Throws.ArgumentException, "of another design");
        Assert.That(() => model.WaldTest(design.Contrast("c_b_vs_a"), alternative: FoldChangeAlternative.LessAbsolute), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => model.WaldTest(design.Contrast("c_b_vs_a"), log2FoldChangeThreshold: double.NaN), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => model.WaldTest(design.Contrast("c_b_vs_a"), log2FoldChangeThreshold: -1, alternative: FoldChangeAlternative.Greater), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => model.LikelihoodRatioTest(design), Throws.ArgumentException);
        Assert.That(() => model.ShrinkFoldChanges("c_b_vs_a", FoldChangePrior.None), Throws.ArgumentException);
    }

    #endregion

    #region Moderated t-test

    [Test]
    public void ModeratedTest_RandomValues_GiveWellFormedResults([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        int first = random.Next(1, 5), second = random.Next(first == 1 ? 2 : 1, 5);
        var genes = Enumerable.Range(0, random.Next(1, 60)).Select(i =>
        {
            double centre = 20 * random.NextDouble() - 5, spread = random.Next(4) == 0 ? 0 : Math.Pow(10, random.Next(-6, 3));
            double[] Values(int n) => Enumerable.Range(0, n).Select(_ => centre + spread * random.NextDouble()).ToArray();
            return ("g" + i, (IReadOnlyList<double>)Values(first), (IReadOnlyList<double>)Values(second));
        }).ToList();
        double threshold = random.NextDouble();

        var results = FindDifferentiallyExpressedModerated(genes, 0.05, threshold, random.Next(2) == 0, random.Next(2) == 0);

        Assert.That(results.Select(r => r.GeneId), Is.EqualTo(genes.Select(g => g.Item1)));
        foreach (var (r, gene) in results.Zip(genes))
        {
            AssertPValue(r.PValue, r.AdjustedPValue);
            Assert.That(r.PValue, Is.Not.NaN);
            Assert.That(r.Log2FoldChange, Is.EqualTo(gene.Item3.Average() - gene.Item2.Average()).Within(1e-9));
            if (r.IsSignificant)
                Assert.That((r.AdjustedPValue < 0.05, Math.Abs(r.Log2FoldChange) >= threshold), Is.EqualTo((true, true)));
        }
    }

    #endregion

    #region Expression statistics

    [Test]
    public void QuantileNormalize_WithMissingValuesAndTies_KeepsThePattern([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        int genes = random.Next(2, 40);
        var samples = Enumerable.Range(0, random.Next(1, 6)).Select(_ => Enumerable.Range(0, genes)
            .Select(g => g > 1 && random.Next(5) == 0 ? double.NaN : random.Next(2) == 0 ? random.Next(4) : 100 * random.NextDouble()).ToArray()).ToList();
        double lowest = samples.SelectMany(s => s).Where(v => !double.IsNaN(v)).Min(), highest = samples.SelectMany(s => s).Where(v => !double.IsNaN(v)).Max();

        foreach (var method in Enum.GetValues<QuantileTieMethod>())
        {
            foreach (var (result, sample) in QuantileNormalize(samples, method).Zip(samples))
            {
                Assert.That(result.Select(double.IsNaN), Is.EqualTo(sample.Select(double.IsNaN)));
                Assert.That(result.Where(v => !double.IsNaN(v)), Is.All.InRange(lowest - 1e-9, highest + 1e-9), "means of the values");
                foreach (var (i, j) in Enumerable.Range(1, genes - 1).Select(i => (i - 1, i)))
                {
                    if (sample[i] < sample[j]) Assert.That(result[i], Is.LessThanOrEqualTo(result[j] + 1e-9));
                    if (sample[i] == sample[j]) Assert.That(result[i], Is.EqualTo(result[j]).Within(1e-9));
                }
            }
        }
    }

    [Test]
    public void GeneSetEnrichment_RandomSets_GivesWellFormedResults([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        var genes = Enumerable.Range(0, random.Next(1, 80)).Select(i => ("g" + i, random.Next(4) == 0 ? 0 : 10 * random.NextDouble() - 5)).ToList();
        var sets = Enumerable.Range(0, 8).Select(s => ("s" + s, "", (IReadOnlySet<string>)Enumerable.Range(0, 100).Where(_ => random.Next(1, 9) <= s).Select(i => "g" + i).ToHashSet())).ToList();

        foreach (var r in PerformGeneSetEnrichmentAnalysis(genes, sets, 0.5 * random.Next(4), random.Next(1, 60), 1, 60, seed))
        {
            Assert.That(r.Size, Is.InRange(1, 60));
            Assert.That(r.EnrichmentScore, Is.InRange(-1, 1));
            AssertPValue(r.PValue, r.AdjustedPValue);
            Assert.That(r.PValue, Is.Positive, "never 0 (Phipson and Smyth 2010)");
            Assert.That(r.FdrQValue, double.IsNaN(r.NormalizedEnrichmentScore) ? Is.NaN : Is.InRange(0, 1));
            Assert.That(r.LeadingEdge.Count, Is.LessThanOrEqualTo(r.Size));
        }
    }

    [Test]
    public void ClustersAndComponents_DegenerateProfiles_StayFinite([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        int samples = random.Next(1, 7);
        var profiles = Enumerable.Range(0, random.Next(1, 20)).Select(i =>
            ("g" + i, (IReadOnlyList<double>)Enumerable.Range(0, samples).Select(_ => i % 3 == 0 ? 1.0 : random.Next(3)).ToArray())).ToList();

        var clusters = ClusterGenesByExpression(profiles, random.Next(1, 25), random.Next(2) == 0 ? null : random.NextDouble()).ToList();
        Assert.That(clusters.SelectMany(c => c.Genes), Is.EquivalentTo(profiles.Select(p => p.Item1)));
        Assert.That(clusters.Select(c => c.MeanCorrelation), Is.All.InRange(-1 - 1e-12, 1 + 1e-12));
        Assert.That(clusters.Select(c => c.ClusterId), Is.EqualTo(Enumerable.Range(1, clusters.Count)));

        var points = PerformPCA(profiles, random.Next(1, 10)).ToList();
        Assert.That(points.Select(p => p.SampleId), Is.EqualTo(profiles.Select(p => p.Item1)));
        Assert.That(points.Select(p => double.IsFinite(p.PC1) && double.IsFinite(p.PC2)), Is.All.True);
    }

    #endregion
}
