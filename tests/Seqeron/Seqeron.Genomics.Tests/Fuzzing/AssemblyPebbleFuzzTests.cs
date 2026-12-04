namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R1-WP31: random reads/pairs never throw and reads; results are deterministic, bounded by the total read bases and the minimum-length filter only removes contigs.</summary>
[TestFixture]
public class AssemblyPebbleFuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGTN"[rng.Next(5)]).ToArray());

    [Test]
    public void ResolveRepeats_RandomInputs_AreDeterministicAndBounded()
    {
        var rng = new Random(20261205);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(2, 30)).Select(_ => Rand(rng, rng.Next(0, 60))).ToList();
            var pairs = Enumerable.Range(0, rng.Next(0, 8)).Select(_ => (rng.Next(reads.Count), (rng.Next(reads.Count - 1) + 1))).Select(p => (p.Item1, (p.Item1 + p.Item2) % reads.Count)).ToList();
            int k = rng.Next(3, 12) | 1;
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: rng.Next(0, 20)));
            int min = 0;
            var all = SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: min);
            Assert.That(all, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: min)));
            Assert.That(got.All(c => all.Contains(c)), Is.True);
            int total = reads.Sum(r => r.Length);
            foreach (string c in got)
                Assert.That(c.Length, Is.LessThanOrEqualTo(total));
        }
    }
}
