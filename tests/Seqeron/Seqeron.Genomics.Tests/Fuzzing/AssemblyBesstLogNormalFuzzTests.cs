namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-SCAFFOLD-001 R2-WP8: the BESST log-normal gap estimator is deterministic, finite and only throws the documented source errors.</summary>
[TestFixture]
public class AssemblyBesstLogNormalFuzzTests
{
    [Test]
    public void EstimateGapSizeLogNormal_RandomInputs_AreDeterministicAndFiniteOrDocumentedFailure()
    {
        var rng = new Random(20261211);
        int finite = 0;
        for (int it = 0; it < 400; it++)
        {
            double mu = Math.Log(rng.Next(200, 6000)), sigma = 0.05 + rng.NextDouble() * 0.5;
            int r = rng.Next(30, 200), c1 = rng.Next(r, 100_000), c2 = rng.Next(r, 100_000);
            var obs = Enumerable.Range(0, rng.Next(1, 30)).Select(_ => (double)rng.Next(2 * r, (int)Math.Exp(mu + 3 * sigma) + 1)).ToList();
            var method = it % 3 == 0 ? SequenceAssembler.LogNormalGapMethod.Linear : SequenceAssembler.LogNormalGapMethod.NewtonRaphson;
            SequenceAssembler.GapEstimate g;
            try
            {
                g = SequenceAssembler.EstimateGapSizeLogNormal(mu, sigma, r, c1, c2, obs, method);
            }
            catch (InvalidOperationException)
            {
                continue; // the source raises ZeroDivisionError / math domain error here
            }

            Assert.That(double.IsFinite(g.Gap), Is.True, $"{mu} {sigma} {r} {c1} {c2} -> {g.Gap}");
            Assert.That(g, Is.EqualTo(SequenceAssembler.EstimateGapSizeLogNormal(mu, sigma, r, c1, c2, obs, method)));
            finite++;
        }

        Assert.That(finite, Is.GreaterThan(300));
    }
}
