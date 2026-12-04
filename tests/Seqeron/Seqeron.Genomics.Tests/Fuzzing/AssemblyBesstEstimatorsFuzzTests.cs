namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-SCAFFOLD-001 R2-WP7: the BESST stddev and insert-size estimators never throw on valid input, are deterministic and finite/bounded.</summary>
[TestFixture]
public class AssemblyBesstEstimatorsFuzzTests
{
    [Test]
    public void GapObservationStdDev_RandomValidInputs_AreFiniteNonNegativeAndBelowTheInsertRange()
    {
        var rng = new Random(20261207);
        for (int it = 0; it < 500; it++)
        {
            int r = rng.Next(20, 200);
            double mu = rng.Next(150, 6000), sd = mu * (0.03 + rng.NextDouble() * 0.2);
            int c1 = rng.Next(r, 20000), c2 = rng.Next(r, 20000);
            double d = (rng.NextDouble() - 0.7) * 3000;
            double got = double.NaN;
            Assert.DoesNotThrow(() => got = SequenceAssembler.GapObservationStdDev(mu, sd, r, c1, c2, d));
            Assert.That(double.IsFinite(got) && got >= 0, Is.True, $"{mu} {sd} {r} {c1} {c2} {d} -> {got}");
            Assert.That(got, Is.EqualTo(SequenceAssembler.GapObservationStdDev(mu, sd, r, c1, c2, d)));
            Assert.That(got, Is.LessThanOrEqualTo(mu + 5 * sd + c1 + c2), "a standard deviation cannot exceed the support width");
        }
    }

    [Test]
    public void EstimateInsertSize_RandomSamples_AreDeterministicAndConsistent()
    {
        var rng = new Random(20261208);
        for (int it = 0; it < 60; it++)
        {
            int n = rng.Next(5, 200);
            var ins = Enumerable.Range(0, n).Select(_ => rng.Next(100, 4000)).ToList();
            var ctgs = Enumerable.Range(0, rng.Next(1, 30)).Select(_ => rng.Next(100, 60000)).ToList();
            var use = rng.Next(2) == 0 ? ctgs : null;
            SequenceAssembler.InsertSizeEstimate e;
            try
            {
                e = SequenceAssembler.EstimateInsertSize(ins, use, 3);
            }
            catch (ArgumentException)
            {
                continue; // no observation inside the contig range / outlier filter emptied the sample: documented
            }

            Assert.That(e.Retained, Is.InRange(2, n));
            Assert.That(e.StdDev, Is.GreaterThanOrEqualTo(0));
            Assert.That(e.LogNormal || (e.LogNormalMu == 0 && e.LogNormalSigma == 0), Is.True);
            Assert.That(SequenceAssembler.EstimateInsertSize(ins, use, 3), Is.EqualTo(e));
        }
    }
}
