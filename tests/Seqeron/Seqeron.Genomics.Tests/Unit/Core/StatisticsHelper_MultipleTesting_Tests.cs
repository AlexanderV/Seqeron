// StatisticsHelper: trigamma, hypergeometric tail, Benjamini-Hochberg, Pearson correlation and LOWESS.
// Reference values: tools/review/oracles/B19/diff_stats_oracle.R (R 4.3.3).

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_MultipleTesting_Tests
{
    [TestCase(1.0, Math.PI * Math.PI / 6)]
    [TestCase(0.5, Math.PI * Math.PI / 2)]
    [TestCase(2.5, 0.4903577561002349)]
    public void Trigamma_MatchesR(double x, double expected) =>
        Assert.That(StatisticsHelper.Trigamma(x), Is.EqualTo(expected).Within(1e-14));

    [Test]
    public void LogRisingFactorialRatio_EqualsTheSumOfLogarithms()
    {
        foreach (double size in new[] { 0.1, 1, 9.99, 10, 123.4, 1e8 })
            foreach (int count in new[] { 0, 1, 2, 17, 3000 })
            {
                double expected = Enumerable.Range(0, count).Sum(i => StatisticsHelper.Log1P(i / size));
                Assert.That(StatisticsHelper.LogRisingFactorialRatio(count, size),
                    Is.EqualTo(expected).Within(1e-11 * Math.Max(1, expected)), $"count={count} size={size}");
            }
    }

    // R 4.3.3 qf(p, df1, df2)
    [TestCase(0.99, 2, 4, 18)]
    [TestCase(0.99, 3, 1, 5403.3520137385321505)]
    [TestCase(0.99, 5, 30, 3.6990188114125719)]
    [TestCase(0.95, 1, 1000, 3.8507746681386568)]
    [TestCase(0.1, 4, 7, 0.2513215591007727)]
    [TestCase(0.99, 12, 3, 27.0518192561424371)]
    public void FQuantile_MatchesR(double p, double df1, double df2, double expected) =>
        Assert.That(StatisticsHelper.FQuantile(p, df1, df2), Is.EqualTo(expected).Within(1e-13 * expected));

    [Test]
    public void FQuantile_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FQuantile(1, 2, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FQuantile(0.5, 0, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FQuantile(0.5, 2, double.NaN));
    }

    [Test]
    public void TryCholesky_ReturnsTheFactorOrReportsDependentColumns()
    {
        Assert.That(StatisticsHelper.TryCholesky(new double[,] { { 4, 0 }, { 6, 10 } }, 0, out double[,] lower), Is.True);
        Assert.That(lower, Is.EqualTo(new double[,] { { 2, 0 }, { 3, 1 } }));
        Assert.That(StatisticsHelper.TryCholesky(new double[,] { { 1, 2 }, { 2, 4 } }, 1e-12, out _), Is.False);
        Assert.Throws<ArgumentException>(() => StatisticsHelper.TryCholesky(new double[1, 2], 0, out _));
    }

    [Test]
    public void TrigammaInverse_InvertsTrigamma()
    {
        foreach (double y in new[] { 1e-4, 0.01, 0.3, 1, 7.5, 1e3, 1e7 })
            Assert.That(StatisticsHelper.TrigammaInverse(StatisticsHelper.Trigamma(y)), Is.EqualTo(y).Within(1e-5).Percent);
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.TrigammaInverse(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.Trigamma(double.NaN));
    }

    [TestCase(5, 100, 20, 10, 0.02546454642704313)]
    [TestCase(3, 1000, 5, 5, 5.99994091103146e-07)]
    [TestCase(60, 20000, 200, 500, 6.636393852522238e-48)]
    [TestCase(0, 10, 3, 4, 1.0)]
    [TestCase(4, 10, 9, 5, 1.0)] // at least 4 successes are certain
    [TestCase(4, 10, 3, 5, 0.0)]
    [TestCase(3, 10, 3, 10, 1.0)]
    [TestCase(0, 0, 0, 0, 1.0)]
    public void HypergeometricUpperTail_MatchesRPhyper(int x, int population, int successes, int draws, double expected) =>
        Assert.That(StatisticsHelper.HypergeometricUpperTail(x, population, successes, draws),
            Is.EqualTo(expected).Within(1e-10).Percent);

    [Test]
    public void HypergeometricUpperTail_EqualsEnumerationForSmallPopulations()
    {
        static double Choose(int n, int k) =>
            k < 0 || k > n ? 0 : Enumerable.Range(1, k).Aggregate(1.0, (c, i) => c * (n - k + i) / i);

        for (int population = 1; population <= 9; population++)
            for (int successes = 0; successes <= population; successes++)
                for (int draws = 0; draws <= population; draws++)
                    for (int x = 0; x <= draws + 1; x++)
                    {
                        double expected = Enumerable.Range(x, Math.Max(0, draws - x + 1))
                            .Sum(k => Choose(successes, k) * Choose(population - successes, draws - k)) / Choose(population, draws);
                        Assert.That(StatisticsHelper.HypergeometricUpperTail(x, population, successes, draws),
                            Is.EqualTo(expected).Within(1e-13), $"x={x} N={population} M={successes} n={draws}");
                    }
    }

    [Test]
    public void HypergeometricUpperTail_ImpossibleCounts_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.HypergeometricUpperTail(1, 10, 11, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.HypergeometricUpperTail(1, 10, 2, -1));
    }

    [Test]
    public void BenjaminiHochberg_MatchesRPAdjust_AndSkipsMissingValues()
    {
        // p.adjust(c(.01, NA, .04, .03, .5), "BH")
        Assert.That(StatisticsHelper.BenjaminiHochbergAdjust(new[] { .01, double.NaN, .04, .03, .5 }, ignoreNaN: true),
            Is.EqualTo(new[] { .04, double.NaN, .16 / 3, .16 / 3, .5 }).Within(1e-15));
        Assert.That(StatisticsHelper.BenjaminiHochbergAdjust(Array.Empty<double>()), Is.Empty);
    }

    [Test]
    public void Pearson_UndefinedCasesAreNaN()
    {
        Assert.That(StatisticsHelper.PearsonCorrelation(new[] { 1.0 }, new[] { 2.0 }), Is.NaN);
        Assert.That(StatisticsHelper.PearsonCorrelation(new[] { .1, .1, .1 }, new[] { .1, .1, .1 }), Is.NaN);
        Assert.That(StatisticsHelper.PearsonCorrelation(new[] { 1.0, 2, 3, 4, 6 }, new[] { 2.0, 1, 4, 3, 7 }),
            Is.EqualTo(0.8806955667454326).Within(1e-14));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.PearsonCorrelation(new[] { 1.0, 2 }, new[] { 1.0 }));
    }

    [Test]
    public void Lowess_MatchesR()
    {
        double[] x = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 }, y = { 2, 4, 3, 6, 8, 30, 9, 12, 11, 15 };
        double[] expected =
        {
            2.267034935573476, 3.188335263660383, 4.206079541745583, 5.723464011205389, 8.0, 8.5, 9.0,
            10.92036208994433, 12.7150377759833, 14.43461211633257,
        };
        Assert.That(StatisticsHelper.Lowess(x, y, span: 0.5), Is.EqualTo(expected).Within(1e-12));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.Lowess(new[] { 2.0, 1 }, new[] { 1.0, 1 }));
    }
}
