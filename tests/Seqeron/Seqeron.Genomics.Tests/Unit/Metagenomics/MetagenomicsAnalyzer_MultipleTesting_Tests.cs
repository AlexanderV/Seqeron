using NUnit.Framework;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Pathway multiple testing (Bonferroni/Holm, Storey q-values) and one-sided Mann-Whitney / Welch alternatives.
/// Expected values: StoreyLab/qvalue 2.15.0, R 4.3.3 p.adjust / t.test, SciPy mannwhitneyu
/// (tools/review/oracles/B17/multiple_testing_oracle.py fixed).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_MultipleTesting_Tests
{
    private static readonly double[] BenjaminiHochberg1995 =
    {
        0.0001, 0.0004, 0.0019, 0.0095, 0.0201, 0.0278, 0.0298, 0.0344, 0.0459, 0.3240, 0.4262, 0.5719, 0.6528,
        0.7590, 1.0000
    };

    private static readonly double[] X = { 19, 22, 16, 29, 24 };
    private static readonly double[] Y = { 20, 11, 17, 12 };

    private static IReadOnlyList<MetagenomicsAnalyzer.PathwayEnrichment> Enrich(
        bool all, PAdjustMethod adjust, MetagenomicsAnalyzer.PathwayPi0Method pi0)
    {
        string[] genes = Enumerable.Range(0, 20).Select(i => $"g{i}").ToArray();
        var db = new Dictionary<string, IReadOnlyCollection<string>>
        {
            ["A"] = genes[0..4], ["B"] = genes[2..9], ["C"] = genes[8..14], ["D"] = genes[14..20]
        };
        return MetagenomicsAnalyzer.FindPathwayEnrichment(genes[0..5], db, genes,
            new MetagenomicsAnalyzer.PathwayEnrichmentOptions(CorrectOverAllPathways: all)
            {
                PAdjustMethod = adjust,
                Pi0Method = pi0
            });
    }

    [Test]
    public void StoreyPi0_FixedLambdaAndBootstrap_MatchQvalue()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.StoreyPi0AtLambda(BenjaminiHochberg1995, 0.05), Is.EqualTo(0.4210526315789474).Within(1e-12));
            Assert.That(StatisticsHelper.StoreyPi0AtLambda(BenjaminiHochberg1995, 0.5), Is.EqualTo(0.5333333333333333).Within(1e-12));
            Assert.That(StatisticsHelper.StoreyPi0Bootstrap(BenjaminiHochberg1995), Is.EqualTo(0.42105263157894735).Within(1e-12));
            Assert.That(() => StatisticsHelper.StoreyPi0AtLambda(new[] { 0.01, 0.02 }, 0.05), NUnit.Framework.Throws.InvalidOperationException);
            Assert.That(() => StatisticsHelper.StoreyPi0Bootstrap(new[] { 0.01, 0.9 }), NUnit.Framework.Throws.InvalidOperationException);
        });
    }

    [TestCase(PAdjustMethod.BenjaminiHochberg, 0.2067853457172344)]
    [TestCase(PAdjustMethod.Holm, 0.2067853457172344)]
    [TestCase(PAdjustMethod.Bonferroni, 0.4135706914344688)]
    public void FindPathwayEnrichment_AdjustMethodAndDefaultQValue(PAdjustMethod method, double secondAdjusted)
    {
        var r = Enrich(false, method, MetagenomicsAnalyzer.PathwayPi0Method.FixedLambda);

        Assert.Multiple(() =>
        {
            Assert.That(r[0].AdjustedPValue, Is.EqualTo(0.0020639834881320965).Within(1e-12));
            Assert.That(r[1].AdjustedPValue, Is.EqualTo(secondAdjusted).Within(1e-12));
            Assert.That(r[0].QValue, Is.EqualTo(0.0010863070990168929).Within(1e-12));
            Assert.That(r[1].QValue, Is.EqualTo(0.10883439248275494).Within(1e-12));
            Assert.That(r.Skip(2).Select(p => (p.AdjustedPValue, p.QValue)), Is.All.EqualTo((1.0, 1.0)));
        });
    }

    [TestCase(MetagenomicsAnalyzer.PathwayPi0Method.FixedLambda, 0.003258921297050679, 0.32650317744826485, 0.7894736842105263)]
    [TestCase(MetagenomicsAnalyzer.PathwayPi0Method.Smoother, 0.004127966976264193, 0.4135706914344688, 1.0)]
    [TestCase(MetagenomicsAnalyzer.PathwayPi0Method.Bootstrap, 0.003258921297050679, 0.32650317744826485, 0.7894736842105263)]
    public void FindPathwayEnrichment_Pi0Methods_MatchQvalue(
        MetagenomicsAnalyzer.PathwayPi0Method pi0, double first, double second, double rest)
    {
        var r = Enrich(true, PAdjustMethod.BenjaminiHochberg, pi0);

        Assert.That(r.Select(p => p.QValue), Is.EqualTo(new[] { first, second, rest, rest }).Within(1e-12));
    }

    [Test]
    public void FindPathwayEnrichment_QvalueError_GivesNaNForTestedPathways()
    {
        // Largest p below 0.95: qvalue's smoother stops with an error.
        var r = Enrich(false, PAdjustMethod.BenjaminiHochberg, MetagenomicsAnalyzer.PathwayPi0Method.Smoother);

        Assert.Multiple(() =>
        {
            Assert.That(r.Take(2).Select(p => p.QValue), Is.All.NaN);
            Assert.That(r[0].AdjustedPValue, Is.EqualTo(0.0020639834881320965).Within(1e-12));
        });
    }

    [TestCase(TestAlternative.TwoSided, StatisticsHelper.RankTestMethod.Exact, 0.1111111111111111)]
    [TestCase(TestAlternative.TwoSided, StatisticsHelper.RankTestMethod.Asymptotic, 0.11134688653314041)]
    [TestCase(TestAlternative.Less, StatisticsHelper.RankTestMethod.Exact, 0.9682539682539683)]
    [TestCase(TestAlternative.Less, StatisticsHelper.RankTestMethod.Asymptotic, 0.9669037101389033)]
    [TestCase(TestAlternative.Greater, StatisticsHelper.RankTestMethod.Exact, 0.05555555555555555)]
    [TestCase(TestAlternative.Greater, StatisticsHelper.RankTestMethod.Asymptotic, 0.055673443266570206)]
    public void MannWhitneyU_Alternative_MatchesScipy(TestAlternative alternative, StatisticsHelper.RankTestMethod method, double expected)
    {
        var r = MetagenomicsAnalyzer.MannWhitneyU(X, Y, alternative, method: method);

        Assert.That(r.PValue, Is.EqualTo(expected).Within(1e-12));
    }

    [TestCase(TestAlternative.TwoSided, 0.0567509259218757)]
    [TestCase(TestAlternative.Less, 0.9716245370390622)]
    [TestCase(TestAlternative.Greater, 0.02837546296093785)]
    public void DifferentialAbundance_WelchAlternative_MatchesR(TestAlternative alternative, double expected)
    {
        var c1 = X.Select(v => new Dictionary<string, double> { ["t"] = v }).ToList();
        var c2 = Y.Select(v => new Dictionary<string, double> { ["t"] = v }).ToList();

        var r = MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(c1, c2, alternative);

        Assert.That(r.Single().PValue, Is.EqualTo(expected).Within(1e-12));
    }

    [Test]
    public void FindSignificantTaxa_Greater_TestsGroup1AgainstGroup2()
    {
        var profiles = X.Concat(Y).Select(v => (IReadOnlyDictionary<string, double>)new Dictionary<string, double> { ["t"] = v }).ToList();
        var groups = Enumerable.Repeat(1, X.Length).Concat(Enumerable.Repeat(2, Y.Length)).ToList();

        var greater = MetagenomicsAnalyzer.FindSignificantTaxa(profiles, groups, TestAlternative.Greater, pThreshold: 0.06).Single();
        var less = MetagenomicsAnalyzer.FindSignificantTaxa(profiles, groups, TestAlternative.Less, pThreshold: 0.06).Single();

        Assert.Multiple(() =>
        {
            Assert.That(greater.PValue, Is.EqualTo(0.05555555555555555).Within(1e-12));
            Assert.That(greater.Significant, Is.True);
            Assert.That(less.PValue, Is.EqualTo(0.9682539682539683).Within(1e-12));
            Assert.That(less.Significant, Is.False);
        });
    }

    [Test]
    public void OneSided_DegenerateData()
    {
        double[] ones = { 1, 1, 1 }, twos = { 2, 2, 2 };
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.WelchTTestPValueOrLimit(twos, ones, TestAlternative.Greater), Is.EqualTo(0));
            Assert.That(StatisticsHelper.WelchTTestPValueOrLimit(twos, ones, TestAlternative.Less), Is.EqualTo(1));
            Assert.That(StatisticsHelper.WelchTTestPValueOrLimit(ones, ones, TestAlternative.Greater), Is.EqualTo(1));
            Assert.That(MetagenomicsAnalyzer.MannWhitneyU(ones, ones, TestAlternative.Less, method: StatisticsHelper.RankTestMethod.Asymptotic).PValue, Is.EqualTo(1));
            Assert.That(() => MetagenomicsAnalyzer.MannWhitneyU(ones, twos, (TestAlternative)9), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
