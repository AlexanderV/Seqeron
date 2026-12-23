// StatisticsHelper.FitPoissonLogIrls and RSignif: expected values are the output of R 4.3.3 glm(family = poisson) and signif().

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_PoissonGlm_Tests
{
    private static readonly double[] Counts = { 2, 0, 1, 5, 3, 8, 0, 4 };
    private static readonly double[] Covariate = { 0.1, 0.3, 0, 1.2, 0.9, 2, 0.2, 1.1 };
    private static readonly double[] Offset = new double[] { 10, 20, 15, 30, 12, 25, 8, 40 }.Select(width => Math.Log(width)).ToArray();

    private static double[,] Design(IReadOnlyList<double> covariate)
    {
        var x = new double[covariate.Count, 2];
        for (int i = 0; i < covariate.Count; i++)
        {
            x[i, 0] = 1;
            x[i, 1] = covariate[i];
        }

        return x;
    }

    [Test]
    public void FitPoissonLogIrls_WithOffset_EqualsRGlm()
    {
        var fit = StatisticsHelper.FitPoissonLogIrls(Design(Covariate), Counts, Offset);
        var fitted = new[]
        {
            0.60609475334854013, 1.43934811101156446, 0.83432282054417362, 4.67666272183783160,
            1.44578281532383923, 7.74704523296170233, 0.52835786003843754, 5.72238568494548439
        };
        Assert.Multiple(() =>
        {
            Assert.That(fit.Coefficients, Is.EqualTo(new[] { -2.88918507762678578, 0.85881038158133116 }).Within(1e-10));
            Assert.That(fit.Deviance, Is.EqualTo(7.8353830242823719).Within(1e-10));
            Assert.That(fit.Iterations, Is.EqualTo(5));
            Assert.That(fit.Converged, Is.True);
            Assert.That(fit.FittedValues, Is.EqualTo(fitted).Within(1e-10));
        });
    }

    [Test]
    public void FitPoissonLogIrls_ConstantCovariate_IsLeftOutAsInR()
    {
        var fit = StatisticsHelper.FitPoissonLogIrls(Design(Enumerable.Repeat(1.5, 8).ToArray()), Counts, Offset);
        Assert.Multiple(() =>
        {
            Assert.That(fit.Coefficients[0], Is.EqualTo(-1.939679599304662).Within(1e-10));
            Assert.That(fit.Coefficients[1], Is.NaN);
            Assert.That(fit.Deviance, Is.EqualTo(14.484419382108232).Within(1e-10));
        });
    }

    [Test]
    public void FitPoissonLogIrls_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitPoissonLogIrls(null!, Counts, Offset));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.FitPoissonLogIrls(new double[7, 2], Counts, Offset));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.FitPoissonLogIrls(new double[0, 1], [], []));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitPoissonLogIrls(new double[1, 1], [-1], [0]));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitPoissonLogIrls(new double[1, 1], [1], [double.NaN]));
        });
    }

    [TestCase(0.125, 2, 0.12)]
    [TestCase(0.135, 2, 0.14)]
    [TestCase(1250, 2, 1200)]
    [TestCase(0.0445, 2, 0.044)]
    [TestCase(123456, 2, 120000)]
    [TestCase(-0.0365, 2, -0.036)]
    [TestCase(9.96, 2, 10)]
    [TestCase(0.000123456789, 5, 0.00012346)]
    [TestCase(0, 2, 0)]
    public void RSignif_EqualsR(double value, int digits, double expected)
        => Assert.That(StatisticsHelper.RSignif(value, digits), Is.EqualTo(expected).Within(1e-15 * Math.Abs(expected)));

    [Test]
    public void RSignif_DigitsOutOfRange_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.RSignif(1, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.RSignif(1, 16));
    }
}
