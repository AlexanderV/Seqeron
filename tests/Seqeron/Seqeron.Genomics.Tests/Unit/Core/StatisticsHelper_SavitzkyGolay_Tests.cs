using NUnit.Framework;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// Canonical Savitzky–Golay filter (<see cref="StatisticsHelper.SavitzkyGolayWeights"/> / <see cref="StatisticsHelper.SavitzkyGolayFilter"/>).
/// Oracles: the convolution coefficients printed in Savitzky &amp; Golay (1964, Anal. Chem. 36:1627) for a 7-point quadratic
/// (smoothing [-2 3 6 7 6 3 -2]/21, first derivative [-3 -2 -1 0 1 2 3]/28) and <c>scipy.signal.savgol_filter</c> 1.18.1 (default
/// <c>mode='interp'</c>) on a 24-point series; the TISEAN <c>sav_gol</c> edge rule is locked in
/// <c>DisorderPredictor_MobiDbLite_Tests</c> against the real program output.
/// </summary>
[TestFixture]
public class StatisticsHelper_SavitzkyGolay_Tests
{
    private static readonly double[] Series =
        { 2, 5, 3, 8, 1, 9, 4, 7, 6, 10, 2, 5, 11, 3, 8, 4, 9, 1, 6, 7, 5, 3, 12, 2 };

    [Test]
    public void Weights_SevenPointQuadratic_MatchPublishedTable()
    {
        double[] smooth = StatisticsHelper.SavitzkyGolayWeights(3, 3, 2);
        double[] derivative = StatisticsHelper.SavitzkyGolayWeights(3, 3, 2, derivative: 1);
        double[] expectedSmooth = { -2, 3, 6, 7, 6, 3, -2 };
        for (int i = 0; i < 7; i++)
        {
            Assert.That(smooth[i], Is.EqualTo(expectedSmooth[i] / 21).Within(1e-13));
            Assert.That(derivative[i], Is.EqualTo((i - 3) / 28.0).Within(1e-13));
        }
    }

    [Test]
    public void Weights_AsymmetricWindow_ReproduceLinearAndQuadraticData()
    {
        // The fit of a polynomial of the fitted order is exact: weights applied to p(u) give p^(d)(0).
        double[] w0 = StatisticsHelper.SavitzkyGolayWeights(2, 4, 2);
        double[] w1 = StatisticsHelper.SavitzkyGolayWeights(2, 4, 2, derivative: 1);
        double[] w2 = StatisticsHelper.SavitzkyGolayWeights(2, 4, 2, derivative: 2);
        double value = 0, slope = 0, curvature = 0;
        for (int j = 0; j < 7; j++)
        {
            double u = j - 2;
            double p = 3 - 2 * u + 0.5 * u * u;
            value += w0[j] * p;
            slope += w1[j] * p;
            curvature += w2[j] * p;
        }

        Assert.That(value, Is.EqualTo(3).Within(1e-12));
        Assert.That(slope, Is.EqualTo(-2).Within(1e-12));
        Assert.That(curvature, Is.EqualTo(1).Within(1e-12));
    }

    [Test]
    public void Weights_DerivativeAboveOrder_AreZero() =>
        Assert.That(StatisticsHelper.SavitzkyGolayWeights(3, 3, 2, derivative: 3), Is.All.EqualTo(0.0));

    [Test]
    public void Weights_UnderdeterminedFit_Throws() =>
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.SavitzkyGolayWeights(1, 1, 3));

    [Test]
    public void Filter_Interp_MatchesScipy_Window7Order2()
    {
        double[] expected =
        {
            2.4523809523809503, 3.714285714285714, 4.642857142857144, 5.238095238095243, 5.047619047619052, 5.71428571428572, 5.190476190476195, 7.619047619047626,
            6.380952380952387, 5.90476190476191, 6.428571428571435, 5.90476190476191, 6.047619047619053, 6.666666666666673, 6.952380952380959, 5.142857142857148,
            5.476190476190481, 4.952380952380958, 5.619047619047624, 4.047619047619052, 6.8095238095238155, 6.785714285714283, 5.9285714285714235, 4.23809523809523
        };
        AssertClose(StatisticsHelper.SavitzkyGolayFilter(Series, 3, 3, 2), expected);
    }

    [Test]
    public void Filter_Interp_MatchesScipy_Window9Order3()
    {
        double[] expected =
        {
            2.474747474747475, 3.7474747474747496, 4.593795093795097, 5.114718614718618, 5.4112554112554045, 5.181818181818175, 6.580086580086572, 6.333333333333325,
            6.2770562770562695, 6.268398268398261, 6.402597402597395, 6.359307359307351, 5.852813852813846, 6.3939393939393865, 6.692640692640685, 5.610389610389603,
            4.982683982683977, 5.861471861471854, 4.372294372294367, 5.761904761904755, 6.380952380952382, 6.571428571428575, 6.000000000000007, 4.333333333333342
        };
        AssertClose(StatisticsHelper.SavitzkyGolayFilter(Series, 4, 4, 3), expected);
    }

    [Test]
    public void Filter_Interp_FirstDerivative_MatchesScipy_Window7Order2()
    {
        double[] expected =
        {
            1.4285714285714306, 1.0952380952380967, 0.7619047619047626, 0.4285714285714253, 0.32142857142856834, 0.3571428571428536, 0.4999999999999969, 0.24999999999999523,
            -0.4642857142857184, 0.4642857142857105, -0.250000000000004, 0.03571428571428181, -0.2857142857142897, 0.5714285714285674, -0.5357142857142904, -0.6428571428571461,
            0.1785714285714251, -0.21428571428571758, -0.17857142857143216, 0.42857142857142627, 0.3928571428571387, -0.440476190476192, -1.2738095238095268, -2.1071428571428616
        };
        AssertClose(StatisticsHelper.SavitzkyGolayFilter(Series, 3, 3, 2, derivative: 1), expected);
    }

    [Test]
    public void Filter_Interp_MatchesScipy_Window11Order5()
    {
        double[] expected =
        {
            2.3548951048951063, 3.660839160839184, 4.991258741258704, 5.461538461538385, 5.202797202797139, 4.881118881119174, 6.263403263403636, 6.941724941725351,
            6.47086247086286, 6.018648018648378, 6.293706293706672, 6.186480186480553, 5.738927738928083, 6.666666666667063, 7.156177156177584, 5.286713286713605,
            4.7808857808860665, 6.100233100233465, 4.1445221445223925, 4.328671328671359, 5.699300699300728, 7.525641025640954, 7.839160839160665, 3.087412587412591
        };
        AssertClose(StatisticsHelper.SavitzkyGolayFilter(Series, 5, 5, 5), expected, 1e-8);
    }

    [Test]
    public void Filter_CopyEnds_CopiesSmoothingEdgesAndZeroesDerivativeEdges()
    {
        double[] smooth = StatisticsHelper.SavitzkyGolayFilter(Series, 2, 3, 2, 0, SavitzkyGolayEdgeMode.CopyEnds);
        double[] slope = StatisticsHelper.SavitzkyGolayFilter(Series, 2, 3, 2, 1, SavitzkyGolayEdgeMode.CopyEnds);
        Assert.That(smooth[..2], Is.EqualTo(Series[..2]));
        Assert.That(smooth[^3..], Is.EqualTo(Series[^3..]));
        Assert.That(slope[..2], Is.All.EqualTo(0.0));
        Assert.That(slope[^3..], Is.All.EqualTo(0.0));
        double[] weights = StatisticsHelper.SavitzkyGolayWeights(2, 3, 2);
        double expected = 0;
        for (int j = 0; j < weights.Length; j++) expected += weights[j] * Series[5 - 2 + j];
        Assert.That(smooth[5], Is.EqualTo(expected).Within(1e-13));
    }

    [Test]
    public void Filter_Interp_Throws_ForAsymmetricWindowOrShortSeries()
    {
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SavitzkyGolayFilter(Series, 2, 3, 2));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SavitzkyGolayFilter(new double[5], 3, 3, 2));
    }

    private static void AssertClose(double[] actual, double[] expected, double tolerance = 1e-10)
    {
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(tolerance), $"index {i}");
    }
}
