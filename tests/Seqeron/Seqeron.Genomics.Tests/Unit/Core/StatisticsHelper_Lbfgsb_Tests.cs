// StatisticsHelper.MinimizeLbfgsb (and the normal deviates of RDefaultRandom) against R 4.3.3; optim(method = "L-BFGS-B"). "Rosenbrock" and the 25-dimensional "flb" with bounds
// 2 and 4 are the examples of the help page of optim; the expected values are its output for the settings of each case.

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_Lbfgsb_Tests
{
    private static (double, double[]) Rosenbrock(double[] x)
    {
        double r = x[1] - (x[0] * x[0]);
        return ((100 * r * r) + ((1 - x[0]) * (1 - x[0])), [(-400 * x[0] * r) - (2 * (1 - x[0])), 200 * r]);
    }

    private static (double, double[]) Chain(double[] x)
    {
        double value = (x[0] - 1) * (x[0] - 1);
        var gradient = new double[x.Length];
        gradient[0] = 2 * (x[0] - 1);
        for (int i = 1; i < x.Length; i++)
        {
            double r = x[i] - (x[i - 1] * x[i - 1]);
            value += 4 * r * r;
            gradient[i] += 8 * r;
            gradient[i - 1] -= 16 * r * x[i - 1];
        }

        return (value, gradient);
    }

    private static IEnumerable<TestCaseData> OptimCases()
    {
        TestCaseData Case(
            string name, bool chain, double[] start, double lower, double upper, StatisticsHelper.LbfgsbOptions options,
            double value, int? evaluations, double[] parameters) =>
            new TestCaseData(chain, start, lower, upper, options, value, evaluations, parameters).SetArgDisplayNames(name);
        double[] start = [-1.2, 1];
        yield return Case("no active bound", false, start, -100, 100, new(), 2.8138130204222e-13, 48, [1.00000038524739, 1.00000073403047]);
        // No evaluation count: it depends on whether rounding leaves a gradient of 5e-15 at the optimum.
        yield return Case("optimum at a bound", false, start, -1.5, 0.5, new(), 0.25, null, [0.5, 0.25]);
        yield return Case(
            "iteration limit", false, start, -100, 100, new(MaximumIterations: 5), 2.84086803156126, 16, [-0.643927073013585, 0.377443713813365]);
        yield return Case(
            "2 corrections, gradient tolerance", false, start, -100, 100, new(Corrections: 2, GradientTolerance: 0.1),
            5.46980236431145e-06, 47, [0.998381720612919, 0.996597211773309]);
        yield return Case(
            "25 dimensions, 24 at a bound", true, [.. Enumerable.Repeat(3.0, 25)], 2, 4, new(), 368.105912874334, 6,
            [.. Enumerable.Repeat(2.0, 23), 2.10909328920772, 4]);
        yield return Case(
            "start outside the bounds", true, [3, 2.5, 3.5, 2, 4], 0.5, 1.4, new(), 2.54442927819993e-10, 32,
            [0.999996735284743, 0.999987410453546, 0.99997857852292, 0.99995697116655, 0.999910771205123]);
    }

    [TestCaseSource(nameof(OptimCases))]
    public void MinimizeLbfgsb_FollowsROptim(
        bool chain, double[] start, double lower, double upper, StatisticsHelper.LbfgsbOptions options, double value, int? evaluations,
        double[] parameters)
    {
        OptimResult result = StatisticsHelper.MinimizeLbfgsb(chain ? Chain : Rosenbrock, start, lower, upper, options);

        Assert.Multiple(() =>
        {
            Assert.That(result.Parameters, Is.EqualTo(parameters).Within(1e-9));
            Assert.That(result.Value, Is.EqualTo(value).Within(1e-9 * Math.Max(1.0, value)));
            Assert.That(result.FunctionEvaluations, Is.EqualTo(evaluations ?? result.FunctionEvaluations));
        });
    }

    [Test]
    public void MinimizeLbfgsb_InvalidArguments_Throw()
    {
        double[] start = [0, 0];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => StatisticsHelper.MinimizeLbfgsb(null!, start, -1, 1));
            Assert.Throws<ArgumentNullException>(() => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, null!, -1, 1));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, [0, double.NaN], -1, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, start, 1, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, start, -1, double.PositiveInfinity));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, start, -1, 1, new(Corrections: 0)));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => StatisticsHelper.MinimizeLbfgsb(Rosenbrock, start, -1, 1, new(MaximumIterations: -1)));
            Assert.Throws<InvalidOperationException>(() => StatisticsHelper.MinimizeLbfgsb(x => (double.NaN, x), start, -1, 1));
        });
    }

    // Every start value, also one outside, is moved into the bounds before the first evaluation.
    [Test]
    public void MinimizeLbfgsb_NoIterations_ReturnsTheClampedStart()
    {
        double[] start = [-5, 1];

        OptimResult result = StatisticsHelper.MinimizeLbfgsb(Rosenbrock, start, -2, 2, new(MaximumIterations: 0));

        Assert.That(result.Parameters, Is.EqualTo(new[] { -2.0, 1.0 }));
        Assert.That(start[0], Is.EqualTo(-5));
    }

    // R 4.3.3: optim(start, rosenbrock, method = "L-BFGS-B", lower = <vector>, upper = <vector>) without a gradient
    // (finite differences, ndeps 1e-3, cut off at the bounds); par, value and counts[1]. The count is checked where it
    // does not depend on rounding: with 1-ulp noise in the objective R takes 33-41 and 25-38 evaluations in the first
    // two cases (the last line searches run at the rounding floor) and always 8 in the third.
    [TestCase(new[] { -1.2, 1.0 }, new[] { -2.0, -1.0 }, new[] { 0.5, 3.0 }, 0.5, 0.25, 0.25, null)]
    [TestCase(new[] { 5.0, -5.0 }, new[] { -1.5, 0.5 }, new[] { 2.0, 1.5 }, -0.69845579409472114, 0.5, 2.8995374375060479, null)]
    [TestCase(new[] { 0.0, 0.0 }, new[] { 0.0, 0.0 }, new[] { 1.0, 1e-4 }, 0.16145434919992618, 1e-4, 0.77058994980900575, 8)]
    public void MinimizeLbfgsb_VectorBoundsAndDifferenceGradient_FollowsROptim(
        double[] start, double[] lower, double[] upper, double first, double second, double value, int? evaluations)
    {
        static double Function(double[] x) =>
            (100 * Math.Pow(x[1] - (x[0] * x[0]), 2)) + Math.Pow(1 - x[0], 2);

        OptimResult result = StatisticsHelper.MinimizeLbfgsb(Function, start, lower, upper);

        Assert.Multiple(() =>
        {
            Assert.That(result.Parameters, Is.EqualTo(new[] { first, second }).Within(1e-9));
            Assert.That(result.Value, Is.EqualTo(value).Within(1e-9));
            if (evaluations is { } expected)
                Assert.That(result.FunctionEvaluations, Is.EqualTo(expected));
        });
    }

    // A line search that fails discards the stored steps; the model matrices must go with them (micropan heaps()
    // objective on the new-gene curve [2, 1], which R ends at alpha 1.70930, or 1.70953 after other rounding).
    [Test]
    public void MinimizeLbfgsb_RestartAfterFailedLineSearch_Continues()
    {
        static double Heaps(double[] p) => Math.Sqrt(
            Math.Pow(2 - (p[0] * Math.Pow(2, -p[1])), 2) + Math.Pow(1 - (p[0] * Math.Pow(3, -p[1])), 2)) / 2;

        OptimResult result = StatisticsHelper.MinimizeLbfgsb(Heaps, [2, 1], [0, 0], [10000, 2]);

        Assert.That(result.Parameters[1], Is.EqualTo(1.709297).Within(1e-3));
    }

    [Test]
    public void MinimizeLbfgsb_VectorBounds_InvalidArguments_Throw()
    {
        static double Sum(double[] x) => x[0] + x[1];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => StatisticsHelper.MinimizeLbfgsb(Sum, [0, 0], [0], [1, 1]));
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.MinimizeLbfgsb(Sum, [0, 0], [0, 1], [1, 1]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => StatisticsHelper.MinimizeLbfgsb(Sum, [0, 0], [0, 0], [1, 1], gradientStep: 0));
        });
    }

    // set.seed(5); rnorm(3)
    [Test]
    public void RDefaultRandom_NextNormal_DrawsAsR()
    {
        var random = new RDefaultRandom(5);

        double[] drawn = [random.NextNormal(), random.NextNormal(), random.NextNormal()];

        Assert.That(drawn, Is.EqualTo(new[] { -0.84085548078629846, 1.3843593434785844, -1.2554918626276665 }).Within(1e-14));
    }
}
