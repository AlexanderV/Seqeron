using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Normalisation options of the differential-abundance analysis and the ALDEx2 port (META-TAXA-001). Reference values:
/// scikit-bio 0.7.4 (clr), SciPy 1.18.1 (Welch), statsmodels (BH), R 4.3.3 (wilcox.test), ALDEx2 1.34.0
/// (tools/review/oracles/B17/aldex2_fixtures.R; full comparison aldex2_oracle.R).
/// </summary>
[TestFixture]
[Category("META-TAXA-001")]
public class MetagenomicsAnalyzer_Compositional_Tests
{
    private static readonly double[][] Small =
    {
        new double[] { 10, 0, 5, 85 }, new double[] { 20, 3, 7, 70 }, new double[] { 15, 1, 9, 75 },
        new double[] { 40, 2, 1, 57 }, new double[] { 55, 6, 2, 37 }, new double[] { 48, 0, 3, 49 }
    };

    private static List<IReadOnlyDictionary<string, double>> Profiles(IEnumerable<double[]> samples) => samples
        .Select(s => (IReadOnlyDictionary<string, double>)s.Select((v, f) => (f, v))
            .ToDictionary(p => $"f{p.f + 1}", p => p.v))
        .ToList();

    // The table of aldex2_fixtures.R: 120 features, samples 1-4 condition 1, 5-8 condition 2.
    private static List<IReadOnlyDictionary<string, double>> FixtureSamples() => Profiles(Enumerable.Range(1, 8).Select(s =>
        Enumerable.Range(1, 120).Select(f =>
        {
            double v = (10 + f * 37 % 400) * (1 + (f * s * 13 + s * 7) % 11 / 20.0 * (1 + f % 3));
            if (s > 4 && f <= 15) v *= 6;
            if ((f * 7 + s) % 29 == 0) v = 0;
            if (f > 100 && f <= 112) v = 2000 + 10 * f + f * s % 7;
            return Math.Floor(v);
        }).ToArray()));

    private static IReadOnlyList<MetagenomicsAnalyzer.Aldex2Taxon> Aldex(MetagenomicsAnalyzer.Aldex2Options options)
    {
        var samples = FixtureSamples();
        return MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(samples.Take(4), samples.Skip(4), options);
    }

    [Test]
    public void TransformAbundances_CentredLogRatio_MatchesScikitBio()
    {
        var clr = MetagenomicsAnalyzer.TransformAbundances(Profiles(Small), MetagenomicsAnalyzer.AbundanceTransform.CentredLogRatio);

        // skbio.stats.composition.clr(x + 0.5) / ln 2
        Assert.Multiple(() =>
        {
            Assert.That(clr[0]["f1"], Is.EqualTo(0.57491703).Within(1e-8));
            Assert.That(clr[0]["f2"], Is.EqualTo(-3.81740039).Within(1e-8));
            Assert.That(clr[3]["f3"], Is.EqualTo(-2.68809516).Within(1e-8));
            Assert.That(clr[5]["f4"], Is.EqualTo(2.62020052).Within(1e-8));
        });
    }

    [Test]
    public void TransformAbundances_TotalSumScaling_GivesRelativeAbundancesOverAllTaxa()
    {
        var profiles = new[]
        {
            new Dictionary<string, double> { ["a"] = 1, ["b"] = 3 },
            new Dictionary<string, double> { ["c"] = 5 }
        };

        var tss = MetagenomicsAnalyzer.TransformAbundances(profiles, MetagenomicsAnalyzer.AbundanceTransform.TotalSumScaling);

        Assert.Multiple(() =>
        {
            Assert.That(tss[0]["a"], Is.EqualTo(0.25));
            Assert.That(tss[0]["c"], Is.EqualTo(0));
            Assert.That(tss[1]["c"], Is.EqualTo(1));
            Assert.That(tss[1]["a"], Is.EqualTo(0));
        });
    }

    [Test]
    public void TransformAbundances_InvalidInput_Throws()
    {
        var empty = new[] { new Dictionary<string, double> { ["a"] = 0 }, new Dictionary<string, double> { ["a"] = 1 } };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.TransformAbundances(
                empty, MetagenomicsAnalyzer.AbundanceTransform.TotalSumScaling));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.TransformAbundances(
                empty, MetagenomicsAnalyzer.AbundanceTransform.CentredLogRatio, pseudocount: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.TransformAbundances(
                empty, MetagenomicsAnalyzer.AbundanceTransform.CentredLogRatio, pseudocount: -1));
        });
    }

    [Test]
    public void DifferentialAbundance_CentredLogRatio_MatchesScikitBioAndScipy()
    {
        var samples = Profiles(Small);

        var result = MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(samples.Take(3), samples.Skip(3),
            new MetagenomicsAnalyzer.DifferentialAbundanceOptions { Transform = MetagenomicsAnalyzer.AbundanceTransform.CentredLogRatio });

        double[] difference = { 1.70436967, 0.57101547, -1.6056694, -0.66971574 };
        double[] p = { 0.00858781, 0.61129759, 0.05623767, 0.27514317 };
        double[] adjusted = { 0.03435122, 0.61129759, 0.11247535, 0.36685756 };
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 4; i++)
            {
                Assert.That(result[i].Log2FoldChange, Is.EqualTo(difference[i]).Within(1e-7));
                Assert.That(result[i].PValue, Is.EqualTo(p[i]).Within(1e-8));
                Assert.That(result[i].AdjustedPValue, Is.EqualTo(adjusted[i]).Within(1e-8));
            }
            Assert.That(result.Select(t => t.Significant), Is.EqualTo(new[] { true, false, false, false }));
        });
    }

    [Test]
    public void DifferentialAbundance_TotalSumScaling_TestsRelativeAbundances()
    {
        var samples = Profiles(Small);

        var result = MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(samples.Take(3), samples.Skip(3),
            new MetagenomicsAnalyzer.DifferentialAbundanceOptions { Transform = MetagenomicsAnalyzer.AbundanceTransform.TotalSumScaling });

        double[] fold = { 1.66801824, 1, -1.80735492, -0.68561871 };
        double[] p = { 0.00517164, 0.54830873, 0.03156223, 0.01886658 };
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 4; i++)
            {
                Assert.That(result[i].Log2FoldChange, Is.EqualTo(fold[i]).Within(1e-7));
                Assert.That(result[i].PValue, Is.EqualTo(p[i]).Within(1e-8));
            }
        });
    }

    [Test]
    public void DifferentialAbundance_DefaultOptions_EqualTheExistingAnalysis()
    {
        var samples = Profiles(Small);

        Assert.That(
            MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(samples.Take(3), samples.Skip(3),
                new MetagenomicsAnalyzer.DifferentialAbundanceOptions()),
            Is.EqualTo(MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(samples.Take(3), samples.Skip(3))));
    }

    private static readonly Lazy<IReadOnlyList<MetagenomicsAnalyzer.Aldex2Taxon>> Unpaired =
        new(() => Aldex(new MetagenomicsAnalyzer.Aldex2Options { MonteCarloSamples = 2048 }));

    private static readonly Lazy<IReadOnlyList<MetagenomicsAnalyzer.Aldex2Taxon>> Paired =
        new(() => Aldex(new MetagenomicsAnalyzer.Aldex2Options { MonteCarloSamples = 2048, Paired = true }));

    // ALDEx2 1.34.0 with mc.samples = 4096 (port: 2048); tolerances cover the Monte-Carlo spread of both sides.
    [TestCase(false, 0, 2.30160, 0.55337, 4.12220, 0.00034681, 0.0045005, 0.0, 0.0)]
    [TestCase(false, 57, -0.35063, 0.40816, -0.81895, 0.16929, 0.43192, 0.22794, 0.43253)]
    [TestCase(false, 100, -0.33547, 0.12975, -2.50560, 0.0068042, 0.05345, 0.030692, 0.13429)]
    [TestCase(true, 0, 2.46800, 0.35065, 7.03840, 0.0068415, 0.080962, 0.0, 0.0)]
    [TestCase(true, 57, -0.48959, 0.33088, -1.47970, 0.21885, 0.47098, 0.29239, 0.50251)]
    [TestCase(true, 100, -0.34667, 0.15833, -2.18950, 0.031362, 0.14061, 0.13055, 0.30879)]
    public void Aldex2_AllFeatures_AgreesWithAldex2WithinMonteCarloError(bool paired, int feature,
        double between, double within, double effect, double welch, double welchAdjusted, double wilcoxon, double wilcoxonAdjusted)
    {
        var taxon = (paired ? Paired : Unpaired).Value[feature];

        Assert.Multiple(() =>
        {
            Assert.That(taxon.Taxon, Is.EqualTo($"f{feature + 1}"));
            Assert.That(taxon.DifferenceBetween, Is.EqualTo(between).Within(0.05));
            Assert.That(taxon.DifferenceWithin, Is.EqualTo(within).Within(0.05));
            Assert.That(taxon.Effect, Is.EqualTo(effect).Within(Math.Max(0.03 * Math.Abs(effect), 0.08)));
            Assert.That(taxon.WelchPValue, Is.EqualTo(welch).Within(Math.Max(0.1 * welch, 0.005)));
            Assert.That(taxon.WelchAdjustedPValue, Is.EqualTo(welchAdjusted).Within(Math.Max(0.1 * welchAdjusted, 0.005)));
            Assert.That(taxon.WilcoxonPValue, Is.EqualTo(wilcoxon).Within(0.01));
            Assert.That(taxon.WilcoxonAdjustedPValue, Is.EqualTo(wilcoxonAdjusted).Within(0.015));
        });
    }

    // aldex.set.mode of the fixture table selects these features; naming them must give the same analysis.
    [TestCase(MetagenomicsAnalyzer.Aldex2Denominator.InterQuartileLogRatio,
        "1,6,9,10,11,15,21,22,25,31,34,39,42,43,44,54,55,58,64,65,67,72,76,87,88,94,97,98,100")]
    [TestCase(MetagenomicsAnalyzer.Aldex2Denominator.LowVarianceHighAbundance,
        "101,102,103,104,105,106,107,108,109,110,111,112")]
    public void Aldex2_Denominator_SelectsTheFeaturesOfAldex2(MetagenomicsAnalyzer.Aldex2Denominator denominator, string features)
    {
        var chosen = features.Split(',').Select(f => "f" + f).ToList();

        Assert.That(Aldex(new MetagenomicsAnalyzer.Aldex2Options { MonteCarloSamples = 8, Denominator = denominator }),
            Is.EqualTo(Aldex(new MetagenomicsAnalyzer.Aldex2Options { MonteCarloSamples = 8, DenominatorTaxa = chosen })));
    }

    [Test]
    public void Aldex2_SameSeed_Reproduces_AndGammaWidensTheSpread()
    {
        var options = new MetagenomicsAnalyzer.Aldex2Options { MonteCarloSamples = 128 };

        var plain = Aldex(options);
        var again = Aldex(options);
        var scaled = Aldex(options with { Gamma = 1.0, Denominator = MetagenomicsAnalyzer.Aldex2Denominator.LowVarianceHighAbundance });

        Assert.Multiple(() =>
        {
            Assert.That(again, Is.EqualTo(plain));
            Assert.That(scaled[57].DifferenceWithin, Is.GreaterThan(plain[57].DifferenceWithin * 1.5),
                "N(0, 1) scale noise adds to the within-condition spread of condition 2.");
        });
    }

    [Test]
    public void Aldex2_InvalidInput_Throws()
    {
        var samples = Profiles(Small);
        var fractions = Profiles(new[] { new[] { 0.5, 0.5 }, new[] { 0.4, 0.6 } });

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(
                samples.Take(1), samples.Skip(3)));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(fractions, fractions));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(
                samples.Take(2), samples.Skip(3), new MetagenomicsAnalyzer.Aldex2Options { Paired = true }));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(
                samples.Take(3), samples.Skip(3),
                new MetagenomicsAnalyzer.Aldex2Options { Denominator = MetagenomicsAnalyzer.Aldex2Denominator.InterQuartileLogRatio }));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(
                samples.Take(3), samples.Skip(3), new MetagenomicsAnalyzer.Aldex2Options { DenominatorTaxa = new[] { "x" } }));
        });
    }

    // R wilcox.test(x, y, paired = TRUE, alternative = …, correct = FALSE): ties and a zero (normal), then exact.
    [TestCase(new double[] { 10, 12, 9, 15, 20, 11 }, new double[] { 8, 13, 9, 9, 14, 16 },
        StatisticsHelper.RankTestMethod.Asymptotic, 0.171513913656, 0.828486086344)]
    [TestCase(new[] { 5.1, 7.2, 3.3, 9.4, 8.8 }, new[] { 4.0, 7.0, 3.0, 9.9, 6.0 },
        StatisticsHelper.RankTestMethod.Auto, 0.15625, 0.90625)]
    public void WilcoxonSignedRankTest_OneSided_MatchesR(double[] x, double[] y, StatisticsHelper.RankTestMethod method,
        double greater, double less)
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.WilcoxonSignedRankTest(x, y, TestAlternative.Greater, method).PValue,
                Is.EqualTo(greater).Within(1e-11));
            Assert.That(StatisticsHelper.WilcoxonSignedRankTest(x, y, TestAlternative.Less, method).PValue,
                Is.EqualTo(less).Within(1e-11));
        });
    }

    [TestCase(0.5)]
    [TestCase(7.5)]
    public void NextGamma_HasTheMomentsOfTheGammaDistribution(double shape)
    {
        var random = new Random(3);
        var draws = Enumerable.Range(0, 200_000).Select(_ => StatisticsHelper.NextGamma(random, shape)).ToArray();
        double mean = draws.Average();

        Assert.Multiple(() =>
        {
            Assert.That(mean, Is.EqualTo(shape).Within(0.02 * shape));
            Assert.That(draws.Average(v => (v - mean) * (v - mean)), Is.EqualTo(shape).Within(0.04 * shape));
        });
    }
}
