// StatisticsHelper.BenjaminiHochbergAdjust — Benjamini & Hochberg (1995) step-up FDR adjustment.
// References: scipy.stats.false_discovery_control(p, method="bh") (scipy 1.x) = R p.adjust(p, "BH"):
//   [0.01, 0.04, 0.03, 0.005]      -> [0.02, 0.04, 0.04, 0.02]
//   [0.9, 0.03, 0.03, 0.2, 0.0004] -> [0.9, 0.05, 0.05, 0.25, 0.002]   (tied p-values share one adjusted value)
//   [0.5]                           -> [0.5];  [0.9, 0.95] -> [0.95, 0.95] (cumulative minimum, clamped to 1)

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_BenjaminiHochberg_Tests
{
    [TestCase(new[] { 0.01, 0.04, 0.03, 0.005 }, new[] { 0.02, 0.04, 0.04, 0.02 })]
    [TestCase(new[] { 0.9, 0.03, 0.03, 0.2, 0.0004 }, new[] { 0.9, 0.05, 0.05, 0.25, 0.002 })]
    [TestCase(new[] { 0.5 }, new[] { 0.5 })]
    [TestCase(new[] { 0.9, 0.95 }, new[] { 0.95, 0.95 })]
    public void BenjaminiHochbergAdjust_EqualsScipy(double[] p, double[] expected)
    {
        double[] actual = StatisticsHelper.BenjaminiHochbergAdjust(p);

        Assert.That(actual, Is.EqualTo(expected).Within(1e-12));
    }

    [Test]
    public void BenjaminiHochbergAdjust_EmptyAndInvalid()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.BenjaminiHochbergAdjust(Array.Empty<double>()), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => StatisticsHelper.BenjaminiHochbergAdjust(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BenjaminiHochbergAdjust(new[] { 0.1, 1.5 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.BenjaminiHochbergAdjust(new[] { double.NaN }));
        });
    }
}
