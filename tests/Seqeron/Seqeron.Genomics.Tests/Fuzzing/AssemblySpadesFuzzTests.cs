using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R4-WP9c (SPAdes k iteration + simplification): random reads (ACGTN, mixed lengths, reverse strands, errors),
/// random odd k series and bounds never throw (except documented argument errors); contigs are ACGT-only, canonical (min of strand pair),
/// sorted, longer than the minimum length, the stats are consistent and the result is deterministic.
/// </summary>
[TestFixture]
public class AssemblySpadesFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261207);
        for (int it = 0; it < 120; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(60, 260)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (rng.Next(3) == 0 && genome.Length > 80)
                genome = genome[..40] + genome[10..30] + genome[40..];
            var reads = new List<string>();
            int n = rng.Next(0, 90);
            for (int i = 0; i < n; i++)
            {
                int len = Math.Min(genome.Length, rng.Next(12, 70));
                string r = genome.Substring(rng.Next(0, genome.Length - len + 1), len);
                if (rng.Next(4) == 0) r = r.Remove(rng.Next(r.Length), 1).Insert(rng.Next(r.Length), "ACGTN"[rng.Next(5)].ToString());
                if (rng.Next(2) == 0) r = Rc(r);
                reads.Add(r);
            }

            var ks = new List<int>();
            int k = 3 + 2 * rng.Next(0, 8);
            for (int j = rng.Next(1, 4); j > 0 && k < 40; j--, k += 2 * rng.Next(1, 5))
                ks.Add(k);
            double bound = rng.Next(0, 4) * 1.5, mean = rng.Next(0, 2) * 15.0;
            bool careful = rng.Next(5) == 0;
            int minLen = rng.Next(0, 40);
            SequenceAssembler.AssemblyResult got = default;
            Assert.DoesNotThrow(() => got = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, minLen), $"iteration {it}");
            var again = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, minLen);
            Assert.That(again.Contigs, Is.EqualTo(got.Contigs));
            Assert.That(got.TotalReads, Is.EqualTo(reads.Count));
            Assert.That(got.Contigs.All(c => c.Length >= minLen && c.All(ch => "ACGT".Contains(ch))));
            Assert.That(got.Contigs.All(c => string.CompareOrdinal(c, Rc(c)) <= 0));
            Assert.That(got.Contigs, Is.Ordered.Using<string>(StringComparer.Ordinal));
            Assert.That(got.TotalLength, Is.EqualTo(got.Contigs.Sum(c => (long)c.Length)));
            Assert.That(got.LongestContig, Is.EqualTo(got.Contigs.Count == 0 ? 0 : got.Contigs.Max(c => c.Length)));
            Assert.That(got.N50, Is.LessThanOrEqualTo(got.LongestContig));
        }
    }
}
