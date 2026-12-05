namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R4-WP7a: random short/long reads never throw; results are deterministic, bounded by the total read bases and the minimum-length filter only removes contigs.</summary>
[TestFixture]
public class AssemblyRockBandFuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGTN"[rng.Next(5)]).ToArray());

    [Test]
    public void ResolveRepeatsWithLongReads_RandomInputs_AreDeterministicAndBounded()
    {
        var rng = new Random(20261206);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(0, 25)).Select(_ => Rand(rng, rng.Next(0, 60))).ToList();
            var longs = Enumerable.Range(0, rng.Next(0, 10)).Select(_ => Rand(rng, rng.Next(0, 150))).ToList();
            if (it % 3 == 0 && reads.Count > 0) longs.AddRange(reads.Take(3).Select(r => r + r)); // overlapping repeats
            int k = rng.Next(3, 12) | 1;
            int cutoff = rng.Next(0, 4);
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithLongReads(reads, longs, k, 5, cutoff, rng.Next(0, 20)));
            var all = SequenceAssembler.ResolveRepeatsWithLongReads(reads, longs, k, 5, cutoff);
            Assert.That(all, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLongReads(reads, longs, k, 5, cutoff)));
            Assert.That(got.All(c => all.Contains(c)), Is.True);
            int total = reads.Sum(r => r.Length) + longs.Sum(r => r.Length);
            foreach (string c in got)
                Assert.That(c.Length, Is.LessThanOrEqualTo(3 * total));
        }
    }
}
