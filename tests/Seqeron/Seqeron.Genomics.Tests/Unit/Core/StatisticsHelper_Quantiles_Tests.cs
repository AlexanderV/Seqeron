// StatisticsHelper.GammaQuantile / PoissonQuantile / BinomialUpperTailCriticalValue (B25 audit A1).
// Reference: scipy 1.18.1 gamma.ppf, poisson.ppf, binom.sf; tools/review/oracles/B25/ctdna_detection_oracle.py.

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_Quantiles_Tests
{
    [TestCase(0.001, 1.86, 3.38, 0.11315911425320369)]
    [TestCase(0.001, 0.3, 1, 6.9726990967833443e-11)]
    [TestCase(0.001, 250, 0.1, 20.397348037299963)]
    [TestCase(0.01, 1.86, 3.38, 0.40198497458980514)]
    [TestCase(0.01, 0.3, 1, 1.5022226552360407e-07)]
    [TestCase(0.01, 250, 0.1, 21.469377138728987)]
    [TestCase(0.25, 1.86, 3.38, 2.9045168377522139)]
    [TestCase(0.25, 0.3, 1, 0.0068998025690554573)]
    [TestCase(0.25, 250, 0.1, 23.916151009689614)]
    [TestCase(0.5, 1.86, 3.38, 5.2030547407140837)]
    [TestCase(0.5, 0.3, 1, 0.073131135866951982)]
    [TestCase(0.5, 250, 0.1, 24.966674579443691)]
    [TestCase(0.75, 1.86, 3.38, 8.5042117919214526)]
    [TestCase(0.75, 0.3, 1, 0.34289946081457612)]
    [TestCase(0.75, 250, 0.1, 26.047523478231859)]
    [TestCase(0.99, 1.86, 3.38, 21.548222069009558)]
    [TestCase(0.99, 0.3, 1, 2.6394091570705323)]
    [TestCase(0.99, 250, 0.1, 28.824640625582727)]
    [TestCase(0.999, 1.86, 3.38, 30.198354568001655)]
    [TestCase(0.999, 0.3, 1, 4.6189360427913329)]
    [TestCase(0.999, 250, 0.1, 30.17230028975888)]
    public void GammaQuantile_MatchesScipy(double probability, double shape, double scale, double expected) =>
        Assert.That(StatisticsHelper.GammaQuantile(probability, shape, scale), Is.EqualTo(expected).Within(1e-12 * expected));

    [TestCase(0.001, 0.02, 0)]
    [TestCase(0.001, 0.7, 0)]
    [TestCase(0.001, 5, 0)]
    [TestCase(0.001, 298.3, 246)]
    [TestCase(0.001, 57000, 56264)]
    [TestCase(0.01, 0.02, 0)]
    [TestCase(0.01, 0.7, 0)]
    [TestCase(0.01, 5, 1)]
    [TestCase(0.01, 298.3, 259)]
    [TestCase(0.01, 57000, 56445)]
    [TestCase(0.25, 0.02, 0)]
    [TestCase(0.25, 0.7, 0)]
    [TestCase(0.25, 5, 3)]
    [TestCase(0.25, 298.3, 287)]
    [TestCase(0.25, 57000, 56839)]
    [TestCase(0.5, 0.02, 0)]
    [TestCase(0.5, 0.7, 1)]
    [TestCase(0.5, 5, 5)]
    [TestCase(0.5, 298.3, 298)]
    [TestCase(0.5, 57000, 57000)]
    [TestCase(0.75, 0.02, 0)]
    [TestCase(0.75, 0.7, 1)]
    [TestCase(0.75, 5, 6)]
    [TestCase(0.75, 298.3, 310)]
    [TestCase(0.75, 57000, 57161)]
    [TestCase(0.99, 0.02, 1)]
    [TestCase(0.99, 0.7, 3)]
    [TestCase(0.99, 5, 11)]
    [TestCase(0.99, 298.3, 339)]
    [TestCase(0.99, 57000, 57556)]
    [TestCase(0.999, 0.02, 1)]
    [TestCase(0.999, 0.7, 4)]
    [TestCase(0.999, 5, 13)]
    [TestCase(0.999, 298.3, 353)]
    [TestCase(0.999, 57000, 57739)]
    [TestCase(0.5, 0, 0)]
    public void PoissonQuantile_MatchesScipy(double probability, double lambda, long expected) =>
        Assert.That(StatisticsHelper.PoissonQuantile(probability, lambda), Is.EqualTo(expected));

    [TestCase(1.0, 5000600, 1.5e-8, 1)]
    [TestCase(1e-11, 5000600, 1.5e-8, 7)]
    [TestCase(1e-20, 5000600, 1.5e-8, 11)]
    [TestCase(1e-6, 3, 0.5, 4)]     // even 3 of 3 has probability 0.125: no attainable count
    [TestCase(0.5, 0, 0.5, 1)]
    public void BinomialUpperTailCriticalValue_IsSmallestCountWithinTail(double tail, long trials, double p, long expected) =>
        Assert.That(StatisticsHelper.BinomialUpperTailCriticalValue(tail, trials, p), Is.EqualTo(expected));

    [Test]
    public void InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.GammaQuantile(0, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.GammaQuantile(0.5, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.GammaQuantile(0.5, 1, double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.PoissonQuantile(1, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.PoissonQuantile(0.5, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BinomialUpperTailCriticalValue(0, 10, 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BinomialUpperTailCriticalValue(0.1, -1, 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BinomialUpperTailCriticalValue(0.1, 10, 1.5));
        });
    }
}
