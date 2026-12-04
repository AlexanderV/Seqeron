using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-CORRECT-001 R1-WP21b (Quake q-mer corrector): random reads / qualities / cut-offs never throw,
/// outputs are slices-or-substitutions of the inputs (same prefix length, only substitutions, trimmed from the 3' end),
/// corrected bases carry Phred 2, results are deterministic, and q-mer counts obey the weight bounds.
/// </summary>
[TestFixture]
public class AssemblyErrorCorrectionQuakeFuzzTests
{
    [Test]
    public void Quake_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261204);
        for (int iteration = 0; iteration < 120; iteration++)
        {
            string genome = new string(Enumerable.Range(0, rng.Next(40, 100)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            var quals = new List<string>();
            int count = rng.Next(0, 40);
            for (int r = 0; r < count; r++)
            {
                int len = rng.Next(1, Math.Min(genome.Length, 45) + 1);
                int start = rng.Next(0, genome.Length - len + 1);
                char[] read = genome.Substring(start, len).ToCharArray();
                var q = new char[len];
                for (int j = 0; j < len; j++)
                {
                    bool bad = rng.NextDouble() < 0.05;
                    if (bad) read[j] = "ACGTN"[rng.Next(5)];
                    q[j] = (char)(33 + (bad ? rng.Next(0, 15) : rng.Next(20, 41)));
                }

                reads.Add(new string(read));
                quals.Add(new string(q));
            }

            int k = rng.Next(3, 12);
            var options = new SequenceAssembler.QuakeOptions
            {
                Cutoff = rng.Next(2) == 0 ? rng.Next(0, 6) + rng.NextDouble() : 1.0 + rng.Next(0, 4),
                LearnErrorModel = rng.Next(2) == 0,
                KeepUncorrected = rng.Next(2) == 0,
                MinReadLength = rng.Next(1, 30),
                TrimQuality = rng.Next(0, 10),
            };

            SequenceAssembler.QuakeResult got = null!, again = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, k, options), $"iteration {iteration}");
            again = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, k, options);
            Assert.That(again.Reads, Is.EqualTo(got.Reads), "deterministic");

            int previous = -1;
            foreach (var read in got.Reads)
            {
                Assert.That(read.Index, Is.GreaterThan(previous));
                previous = read.Index;
                string original = reads[read.Index].ToUpperInvariant();
                Assert.That(read.Sequence.Length, Is.LessThanOrEqualTo(original.Length));
                Assert.That(read.Quality.Length, Is.EqualTo(read.Sequence.Length));
                if (read.Status == SequenceAssembler.QuakeReadStatus.Removed)
                {
                    Assert.That(read.Sequence, Is.EqualTo(original));
                    Assert.That(read.Quality, Is.EqualTo(quals[read.Index]));
                    continue;
                }

                Assert.That(read.Sequence.Length, Is.GreaterThanOrEqualTo(options.MinReadLength));
                for (int i = 0; i < read.Sequence.Length; i++)
                {
                    if (read.Sequence[i] != original[i]) Assert.That(read.Quality[i], Is.EqualTo('#'));
                    else Assert.That(read.Quality[i], Is.EqualTo(quals[read.Index][i]));
                    Assert.That("ACGTN".Contains(read.Sequence[i]), Is.True);
                }

                bool changed = read.Sequence.Where((c, i) => c != original[i]).Any();
                bool trimmed = read.Sequence.Length < original.Length;
                var expected = (changed, trimmed) switch
                {
                    (false, false) => SequenceAssembler.QuakeReadStatus.Validated,
                    (true, false) => SequenceAssembler.QuakeReadStatus.Corrected,
                    (false, true) => SequenceAssembler.QuakeReadStatus.Trimmed,
                    _ => SequenceAssembler.QuakeReadStatus.CorrectedAndTrimmed,
                };
                Assert.That(read.Status, Is.EqualTo(expected));
            }

            var counts = SequenceAssembler.CountQmers(reads, quals, k);
            foreach (var (key, value) in counts)
            {
                Assert.That(key.Length, Is.EqualTo(k));
                Assert.That(value, Is.GreaterThan(0).And.LessThanOrEqualTo(reads.Count * 45.0));
            }
        }
    }
}
