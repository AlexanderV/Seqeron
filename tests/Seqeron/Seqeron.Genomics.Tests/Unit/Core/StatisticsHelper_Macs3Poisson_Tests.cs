using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// <see cref="StatisticsHelper.Log10PoissonUpperTailMacs3"/> and <see cref="StatisticsHelper.PythonRoundFiveDecimals"/>
/// (moved from the private helpers of the MACS3 port, audit R3-A9 D4). Oracle: MACS3 3.1.0
/// <c>MACS3.Signal.Prob.poisson_cdf(k, lam, False, True)</c> and Python 3 <c>round(x, 5)</c>, run on the same inputs.
/// </summary>
[TestFixture]
public class StatisticsHelper_Macs3Poisson_Tests
{
    [TestCase(10, 2.5, -4.21023)]
    [TestCase(0, 0.1, -1.02153)]
    [TestCase(50, 12.3, -15.83086)]
    [TestCase(100, 3.7, -104.1768)]
    [TestCase(7, 7.0, -0.39655)]
    [TestCase(3, 0.05, -6.60169)]
    [TestCase(200, 150.0, -4.37615)] // the exact tail log10(scipy poisson.sf) rounds to -4.37614: the truncated MACS3 series is kept
    [TestCase(30, 28.4, -0.47223)]
    public void Log10PoissonUpperTailMacs3_EqualsMacs3PoissonCdf(int k, double lambda, double expected) =>
        Assert.That(StatisticsHelper.Log10PoissonUpperTailMacs3(k, lambda), Is.EqualTo(expected));

    // Python round(x, 5): decimal-exact half-way decisions, ties to even, negative values, sub-resolution values.
    [TestCase(0.123455, 0.12345)]
    [TestCase(1.000005, 1.00001)]
    [TestCase(-3.14159265, -3.14159)]
    [TestCase(2.5e-6, 0.0)]
    [TestCase(5e-6, 1e-5)]
    [TestCase(-1.5e-5, -2e-5)]
    [TestCase(7.000025, 7.00002)]
    public void PythonRoundFiveDecimals_EqualsPythonRound(double value, double expected) =>
        Assert.That(StatisticsHelper.PythonRoundFiveDecimals(value), Is.EqualTo(expected));
}
