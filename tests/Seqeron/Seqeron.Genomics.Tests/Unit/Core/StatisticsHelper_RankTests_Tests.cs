// Mann-Whitney U and Wilcoxon signed-rank tests. Expected values: scipy 1.18.1 mannwhitneyu / wilcoxon (4000 random samples more
// were compared: p-values within 5e-14).

using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Infrastructure.StatisticsHelper;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_RankTests_Tests
{
    private static readonly double[] X = [0.12, 0.35, 0.2, 0.41, 0.3], Y = [0.5, 0.33, 0.61, 0.72];
    private static readonly double[] P = [0.1, 0.4, 0.35, 0.8, 0.62, 0.5, 0.9], Q = [0.2, 0.45, 0.6, 0.75, 0.92, 0.9, 0.97];

    [TestCase(RankTestMethod.Auto, true, 0.06349206349206349)]
    [TestCase(RankTestMethod.Exact, true, 0.06349206349206349)]
    [TestCase(RankTestMethod.Asymptotic, true, 0.06619257972219345)]
    [TestCase(RankTestMethod.Asymptotic, false, 0.050043521248705106)]
    public void MannWhitney_SmallUntiedSamples_EqualScipy(RankTestMethod method, bool continuity, double expected)
    {
        var result = MannWhitneyUTest(X, Y, method, continuity);
        Assert.Multiple(() =>
        {
            Assert.That((result.U1, result.U2), Is.EqualTo((2.0, 18.0)));
            Assert.That(result.Z, Is.Negative);
            Assert.That(result.PValue, Is.EqualTo(expected).Within(1e-14));
            Assert.That(MannWhitneyUTest(Y, X, method, continuity).PValue, Is.EqualTo(expected).Within(1e-14));
        });
    }

    [TestCase(RankTestMethod.Auto, 0.07655084936985342)] // ties: normal approximation
    [TestCase(RankTestMethod.Exact, 0.08225108225108226)]
    public void MannWhitney_TiedSamples_EqualScipy(RankTestMethod method, double expected)
    {
        var result = MannWhitneyUTest([0.1, 0.2, 0.2, 0.3, 0.5, 0.5], [0.2, 0.5, 0.6, 0.6, 0.7], method);
        Assert.That(result.U1, Is.EqualTo(5));
        Assert.That(result.PValue, Is.EqualTo(expected).Within(1e-14));
    }

    [Test]
    public void MannWhitney_LargeSamples_EqualScipy()
    {
        double[] a = Enumerable.Range(1, 30).Select(i => i * 0.017 % 1).ToArray();
        double[] b = Enumerable.Range(1, 28).Select(i => (i * 0.029 + 0.1) % 1).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(MannWhitneyUTest(a, b).PValue, Is.EqualTo(7.735808053031816e-05).Within(1e-9 * 7.7e-5));
            Assert.That(MannWhitneyUTest(a, b, RankTestMethod.Exact).PValue, Is.EqualTo(4.15588100762429e-05).Within(1e-9 * 4.1e-5));
            Assert.That(MannWhitneyUTest(a[..8], b).PValue, Is.EqualTo(1.3218622130484986e-07).Within(1e-9 * 1.3e-7));
        });
    }

    [TestCase(RankTestMethod.Auto, false, 0.046875)]
    [TestCase(RankTestMethod.Asymptotic, false, 0.04252247799805163)]
    [TestCase(RankTestMethod.Asymptotic, true, 0.05191296493501827)]
    public void SignedRank_UntiedPairs_EqualScipy(RankTestMethod method, bool continuity, double expected)
    {
        var result = WilcoxonSignedRankTest(P, Q, method, continuity);
        Assert.That((result.PositiveRankSum, result.NegativeRankSum), Is.EqualTo((2.0, 26.0)));
        Assert.That(result.PValue, Is.EqualTo(expected).Within(1e-14));
    }

    [Test]
    public void SignedRank_TiesAndZeros_EqualScipy()
    {
        double[] x = Enumerable.Range(0, 20).Select(v => (double)v).ToArray();
        double[] y = x.Select(v => v + v * 7 % 5 - 1).ToArray();
        Assert.Multiple(() =>
        {
            // up to 13 pairs: exact over the sign assignments of the mean ranks
            Assert.That(WilcoxonSignedRankTest([1, 2, 3, 4, 5, 6, 7, 8], [2, 3, 5, 4, 4, 8, 9, 10]).PValue,
                Is.EqualTo(0.0625).Within(1e-15));
            Assert.That(WilcoxonSignedRankTest(x, y).PValue, Is.EqualTo(0.008498911869202317).Within(1e-14));
        });
    }

    [Test]
    public void EqualSamples_HavePValueOne()
    {
        Assert.That(MannWhitneyUTest([0.5, 0.5, 0.5], [0.5, 0.5, 0.5]).PValue, Is.EqualTo(1));
        Assert.That(WilcoxonSignedRankTest([0.5, 0.2], [0.5, 0.2]).PValue, Is.EqualTo(1));
    }

    [Test]
    public void InvalidSamples_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MannWhitneyUTest([], Y));
            Assert.Throws<ArgumentException>(() => MannWhitneyUTest([double.NaN], Y));
            Assert.Throws<ArgumentNullException>(() => MannWhitneyUTest(X, null!));
            Assert.Throws<ArgumentException>(() => WilcoxonSignedRankTest([], []));
            Assert.Throws<ArgumentException>(() => WilcoxonSignedRankTest(X, Y));
            Assert.Throws<ArgumentException>(() => WilcoxonSignedRankTest([1, double.NaN], [2, 3]));
        });
    }

    // Expected: scipy.stats.norm.sf, 2 * norm.sf.
    [TestCase(0, 0.5, 1)]
    [TestCase(1, 0.15865525393145707, 0.31731050786291415)]
    [TestCase(-1, 0.8413447460685429, 0.31731050786291415)]
    [TestCase(10, 7.61985302416047e-24, 1.523970604832094e-23)]
    public void NormalTails_EqualScipy(double z, double upper, double twoSided)
    {
        Assert.Multiple(() =>
        {
            Assert.That(NormalUpperTail(z), Is.EqualTo(upper).Within(1e-11).Percent);
            Assert.That(TwoSidedNormalPValue(z), Is.EqualTo(twoSided).Within(1e-11).Percent);
        });
    }

    [Test]
    public void DotProduct_SumsProductsAndRejectsUnequalLengths()
    {
        Assert.Multiple(() =>
        {
            Assert.That(DotProduct([1, 2, 3], [4, -5, 6]), Is.EqualTo(12));
            Assert.That(DotProduct([], []), Is.Zero);
            Assert.Throws<ArgumentException>(() => DotProduct([1], [1, 2]));
            Assert.Throws<ArgumentNullException>(() => DotProduct(null!, [1]));
        });
    }
}
