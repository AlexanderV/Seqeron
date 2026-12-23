using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>Reference values: R 4.3.3 <c>ks.test</c>, <c>binom.test</c>, <c>chisq.test</c>; scipy.special.kolmogorov.</summary>
[TestFixture]
public class StatisticsHelper_GoodnessOfFit_Tests
{
    [TestCase(new[] { 1.2, 3.4, 0.5, 7.7, 2.1, 0.9 }, 0.97806682815108714)]                     // exact
    [TestCase(new[] { 10.0, 20, 30, 5000, 40, 50, 60, 9000 }, 0.00011129879635651818)]          // exact
    [TestCase(new[] { 1.0, 1, 1, 997 }, 0.023305223406467457)]                                  // ties: limit distribution
    public void KolmogorovSmirnovExponentialPValue_MatchesR(double[] values, double expected)
        => Assert.That(StatisticsHelper.KolmogorovSmirnovExponentialPValue(values, 1 / values.Average()), Is.EqualTo(expected).Within(1e-10 * expected));

    // n = 120 uses the limit distribution. scipy kstest(method="asymp"); R prints 0.3036024 because it stops the series at 1e-6.
    [Test]
    public void KolmogorovSmirnovExponentialPValue_LargeSample_MatchesScipy()
    {
        double[] values = Enumerable.Range(1, 120).Select(i => (double)i * i).ToArray();
        Assert.That(StatisticsHelper.KolmogorovSmirnovExponentialPValue(values, 1 / values.Average()), Is.EqualTo(0.3035830620574195).Within(1e-12));
    }

    [TestCase(7, 10, 0.2, 0.00086435839999999967)]
    [TestCase(2, 40, 0.2, 0.015857991148334354)]
    [TestCase(15, 1426, 0.0869, 6.8609420097463408e-37)]
    [TestCase(3, 12, 0.25, 1.0)]
    [TestCase(0, 5, 0.0, 1.0)]
    [TestCase(1, 5, 0.0, 0.0)]
    public void BinomialTestTwoSidedPValue_MatchesR(long successes, long trials, double probability, double expected)
        => Assert.That(StatisticsHelper.BinomialTestTwoSidedPValue(successes, trials, probability), Is.EqualTo(expected).Within(1e-10 * expected));

    [TestCase(new long[] { 3, 1, 2, 4 }, 0.57240670447087916)]
    [TestCase(new long[] { 9, 1, 0, 1 }, 0.00025072343777242346)]
    public void ChiSquareUniformPValue_MatchesR(long[] counts, double expected)
        => Assert.That(StatisticsHelper.ChiSquareUniformPValue(counts), Is.EqualTo(expected).Within(1e-12));

    [Test]
    public void InvalidArguments_Throw() => Assert.Multiple(() =>
    {
        Assert.Throws<ArgumentException>(() => StatisticsHelper.KolmogorovSmirnovExponentialPValue(Array.Empty<double>(), 1));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.KolmogorovSmirnovExponentialPValue(new[] { double.NaN }, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.KolmogorovSmirnovExponentialPValue(new[] { 1.0 }, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BinomialTestTwoSidedPValue(6, 5, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BinomialTestTwoSidedPValue(1, 5, 1.5));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.ChiSquareUniformPValue(new long[] { 0, 0 }));
    });
}
