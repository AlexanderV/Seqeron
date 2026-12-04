using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-COMPLETE-001 R2-WP8: the MINPACK port never throws on valid problems, is deterministic, stays inside the bounds and never increases the residual norm.</summary>
[TestFixture]
public class AssemblyMinpackFuzzTests
{
    [Test]
    public void MinpackLeastSquares_RandomExponentialProblems_AreDeterministicBoundedAndDescend()
    {
        var rng = new Random(20261213);
        for (int it = 0; it < 150; it++)
        {
            int m = rng.Next(5, 40);
            var t = Enumerable.Range(0, m).Select(i => i * 6.0 / (m - 1)).ToArray();
            double a = 1 + rng.NextDouble() * 5, b = 0.1 + rng.NextDouble() * 2, c = rng.NextDouble() - 0.5;
            var y = t.Select(x => a * Math.Exp(-b * x) + c + (rng.NextDouble() - 0.5) * 0.05).ToArray();
            double[] Residual(double[] q) => t.Select((x, i) => q[0] * Math.Exp(-q[1] * x) + q[2] - y[i]).ToArray();
            var start = new[] { rng.NextDouble() * 8, rng.NextDouble() * 3, rng.NextDouble() * 2 - 1 };
            var lo = new[] { double.NegativeInfinity, 0.0, -2.0 };
            var hi = new[] { 10.0, double.PositiveInfinity, 2.0 };
            GenomeAssemblyAnalyzer.MinpackFit fit = null!;
            Assert.DoesNotThrow(() => fit = GenomeAssemblyAnalyzer.MinpackLeastSquares(Residual, start, lo, hi));
            for (int i = 0; i < 3; i++)
                Assert.That(fit.X[i], Is.InRange(lo[i], hi[i]).And.Not.NaN, $"{it}: x[{i}]");
            double startNorm = Math.Sqrt(Residual(start.Select((v, i) => Math.Min(Math.Max(v, lo[i]), hi[i])).ToArray()).Sum(v => v * v));
            double endNorm = Math.Sqrt(fit.Fvec.Sum(v => v * v));
            Assert.That(endNorm, Is.LessThanOrEqualTo(startNorm * (1 + 1e-12) + 1e-12), $"{it}: residual norm must not increase");
            var again = GenomeAssemblyAnalyzer.MinpackLeastSquares(Residual, start, lo, hi);
            Assert.That(again.X, Is.EqualTo(fit.X));
            Assert.That(again.Info, Is.EqualTo(fit.Info));
            Assert.That(fit.Nfev, Is.GreaterThan(0));
        }
    }
}
