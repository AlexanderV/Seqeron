// StatisticsHelper.NormalQuantile — Wichura AS 241 (R nmath/qnorm.c).
// Expected values: scipy 1.18.1 scipy.special.ndtri(p).

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_NormalQuantile_Tests
{
    [TestCase(0.975, 1.959963984540054)]
    [TestCase(0.025, -1.9599639845400545)]
    [TestCase(0.6, 0.2533471031357997)]
    [TestCase(0.9, 1.2815515655446004)]
    [TestCase(0.999, 3.090232306167813)]
    [TestCase(1e-10, -6.361340902404056)]
    [TestCase(1e-20, -9.262340089798409)]
    [TestCase(1e-300, -37.0470962993612)]
    [TestCase(1e-320, -38.26912534303265)]
    public void NormalQuantile_MatchesScipyNdtri(double p, double expected)
    {
        Assert.That(StatisticsHelper.NormalQuantile(p), Is.EqualTo(expected).Within(Math.Abs(expected) * 2e-15));
    }

    [Test]
    public void NormalQuantile_Boundaries()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.NormalQuantile(0.5), Is.Zero);
            Assert.That(StatisticsHelper.NormalQuantile(0.0), Is.EqualTo(double.NegativeInfinity));
            Assert.That(StatisticsHelper.NormalQuantile(1.0), Is.EqualTo(double.PositiveInfinity));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.NormalQuantile(-0.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.NormalQuantile(1.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.NormalQuantile(double.NaN));
        });
    }
}
