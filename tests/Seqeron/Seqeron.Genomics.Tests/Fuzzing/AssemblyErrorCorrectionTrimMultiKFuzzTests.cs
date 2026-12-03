namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-CORRECT-001 R1-WP21 (Musket -maxtrim / -multik): random reads, k-mer sizes and options never
/// throw; count preserved; a trimmed read is a contiguous slice of the untrimmed corrected read that drops at most
/// MaxTrim bases; deterministic; MaxTrim = 0 leaves lengths intact.
/// </summary>
[TestFixture]
public class AssemblyErrorCorrectionTrimMultiKFuzzTests
{
    [Test]
    public void TrimAndMultiK_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261203);
        for (int iteration = 0; iteration < 300; iteration++)
        {
            string genome = new string(Enumerable.Range(0, rng.Next(30, 120)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            int count = rng.Next(1, 40);
            for (int r = 0; r < count; r++)
            {
                int len = rng.Next(0, Math.Min(genome.Length, 40) + 1);
                int start = rng.Next(0, genome.Length - len + 1);
                char[] read = genome.Substring(start, len).ToCharArray();
                for (int j = 0; j < read.Length; j++)
                {
                    if (rng.NextDouble() < 0.05) read[j] = "ACGTN"[rng.Next(5)];
                }

                reads.Add(new string(read));
            }

            int k = rng.Next(1, 12);
            int maxTrim = rng.Next(0, 30);
            int[]? ks = rng.Next(2) == 0 ? null : Enumerable.Range(0, rng.Next(1, 4)).Select(_ => rng.Next(1, 12)).ToArray();
            int? cutoff = rng.Next(2) == 0 ? null : rng.Next(1, 5);
            var options = SequenceAssembler.ErrorCorrectionOptions.Musket with { MaxTrim = maxTrim, MultiKmerSizes = ks };
            var untrimmed = options with { MaxTrim = 0 };

            IReadOnlyList<string> got = null!, plain = null!;
            Assert.DoesNotThrow(() =>
            {
                got = SequenceAssembler.ErrorCorrectReads(reads, k, cutoff, options);
                plain = SequenceAssembler.ErrorCorrectReads(reads, k, cutoff, untrimmed);
            });
            Assert.That(got, Has.Count.EqualTo(reads.Count));
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, k, cutoff, options), Is.EqualTo(got), "deterministic");
            for (int i = 0; i < reads.Count; i++)
            {
                Assert.That(plain[i], Has.Length.EqualTo(reads[i].Length));
                Assert.That(plain[i].Contains(got[i], StringComparison.Ordinal), $"trimmed read {i} is a slice of the corrected read");
                Assert.That(plain[i].Length - got[i].Length, Is.InRange(0, maxTrim));
            }
        }
    }
}
