// R-equivalent numerics used by the BMIQ port (EPIGEN-AGE-001): dbeta / pbeta / qbeta, optim (Nelder-Mead, BFGS) and
// the default RNG. All expected values were printed by R 4.3.3.

namespace Seqeron.Genomics.Tests.Unit.Core;

using System;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Infrastructure;

[TestFixture]
public class StatisticsHelper_RPorts_Tests
{
    private static readonly double[] X = { 0.001, 0.2, 0.5, 0.97 };

    [TestCase(1.5, 7.25, new[] { -0.31838273999801991, 0.94238187464708423, -1.53699544220168560, -18.78946843541428890 })]
    [TestCase(14.488641748353725, 2.7536493092204308,
        new[] { -86.1360936577665655, -15.0585498392194488, -3.5232539593900096, 0.4817709403649415 })]
    public void BetaLogDensity_MatchesR(double a, double b, double[] expected) =>
        Assert.That(X.Select(x => StatisticsHelper.BetaLogDensity(x, a, b)).ToArray(), Is.EqualTo(expected).Within(1e-11).Percent);

    [Test]
    public void BetaLogDensity_EndsAndOutside_FollowR()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.BetaLogDensity(0, 1, 3), Is.EqualTo(Math.Log(3)));
            Assert.That(StatisticsHelper.BetaLogDensity(1, 3, 1), Is.EqualTo(Math.Log(3)));
            Assert.That(StatisticsHelper.BetaLogDensity(0, 2, 3), Is.EqualTo(double.NegativeInfinity));
            Assert.That(StatisticsHelper.BetaLogDensity(1, 2, 0.5), Is.EqualTo(double.PositiveInfinity));
            Assert.That(StatisticsHelper.BetaLogDensity(-0.1, 2, 3), Is.EqualTo(double.NegativeInfinity));
            Assert.That(StatisticsHelper.BetaLogDensity(0.5, 0, 3), Is.EqualTo(double.NegativeInfinity));
            Assert.That(StatisticsHelper.BetaLogDensity(0.5, -1, 3), Is.NaN);
        });
    }

    [Test]
    public void BetaCdf_UpperTail_MatchesR() =>
        Assert.That(X.Select(x => StatisticsHelper.BetaCdf(x, 5.3404, 74.928, lowerTail: false)).ToArray(),
            Is.EqualTo(new[] { 9.9999999506808002e-01, 2.5356308535928859e-04, 5.7174796251985425e-18, 2.6994299943048547e-108 })
                .Within(1e-10).Percent);

    [TestCase(2.3134, 38.2757, true,
        new[] { 2.5732900830794374e-07, 3.4041157898313072e-02, 8.3741933019728654e-02, 3.6201955332608604e-01 })]
    [TestCase(24.6, 5.3, false,
        new[] { 0.99944407925999268, 0.86409531067111356, 0.76681940744056898, 0.40438830121609370 })]
    public void BetaQuantile_MatchesR(double a, double b, bool lowerTail, double[] expected) =>
        Assert.That(new[] { 1e-12, 0.3, 0.8, 0.999999 }.Select(p => StatisticsHelper.BetaQuantile(p, a, b, lowerTail)).ToArray(),
            Is.EqualTo(expected).Within(1e-8).Percent);

    private static double Banana(double[] p) => 100 * Math.Pow(p[1] - p[0] * p[0], 2) + Math.Pow(1 - p[0], 2);

    // R: optim(c(-1.2, 1), fr, method = ...) — the example of ?optim.
    [Test]
    public void MinimizeNelderMeadR_Rosenbrock_EqualsR()
    {
        var full = StatisticsHelper.MinimizeNelderMeadR(Banana, new[] { -1.2, 1.0 });
        var capped = StatisticsHelper.MinimizeNelderMeadR(Banana, new[] { -1.2, 1.0 }, maxEvaluations: 50);

        Assert.Multiple(() =>
        {
            Assert.That(full.Parameters, Is.EqualTo(new[] { 1.0002601387256695, 1.0005059993037650 }).Within(1e-12));
            Assert.That(full.Value, Is.EqualTo(8.8252410967227472e-08).Within(1e-18));
            Assert.That(full.FunctionEvaluations, Is.EqualTo(195));
            Assert.That(capped.Parameters, Is.EqualTo(new[] { -0.71460362434386515, 0.47018069267272222 }).Within(1e-12));
            Assert.That(capped.FunctionEvaluations, Is.EqualTo(51));
        });
    }

    [Test]
    public void MinimizeBfgsR_Rosenbrock_EqualsR()
    {
        var result = StatisticsHelper.MinimizeBfgsR(Banana, new[] { -1.2, 1.0 });

        Assert.Multiple(() =>
        {
            Assert.That(result.Parameters, Is.EqualTo(new[] { 0.99980443323139745, 0.99960838062348123 }).Within(1e-10));
            Assert.That(result.Value, Is.EqualTo(3.8273827561079511e-08).Within(1e-15));
            Assert.That(result.FunctionEvaluations, Is.EqualTo(118));
        });
    }

    [Test]
    public void Minimizers_NonFiniteStart_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => StatisticsHelper.MinimizeNelderMeadR(Banana, new[] { double.NaN, 1.0 }));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.MinimizeBfgsR(_ => double.PositiveInfinity, new[] { 1.0 }));
        });
    }

    [Test]
    public void RDefaultRandom_SamplesAsR()
    {
        var random = new RDefaultRandom(42);
        var withReplacement = Enumerable.Range(0, 10).Select(_ => random.NextIndex(5) + 1).ToArray();
        var permutation = new RDefaultRandom(1).SampleWithoutReplacement(10, 10).Select(i => i + 1).ToArray();
        var large = new RDefaultRandom(1).SampleWithoutReplacement(21368, 20000).Select(i => i + 1).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(withReplacement, Is.EqualTo(new[] { 1, 5, 1, 1, 2, 4, 2, 2, 1, 4 })); // set.seed(42); sample(5, 10, TRUE)
            Assert.That(permutation, Is.EqualTo(new[] { 9, 4, 7, 1, 2, 5, 3, 10, 6, 8 }));   // set.seed(1); sample(10)
            Assert.That(large.Take(8), Is.EqualTo(new[] { 17401, 4775, 13218, 10539, 8462, 4050, 13499, 11571 }));
            Assert.That(large.TakeLast(3), Is.EqualTo(new[] { 589, 2934, 6200 }));
        });
    }
}
