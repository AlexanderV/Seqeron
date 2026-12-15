namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R8-WP3 (F750-F754): BayesHammer never throws on valid input (any characters, ragged quality, odd options), is deterministic,
/// never lengthens a read and returns only ACGTN reads of at least 21 bases.</summary>
[TestFixture]
public class AssemblyBayesHammerFuzzTests
{
    private static string RandomRead(Random rng, string genome, int len)
    {
        int p = rng.Next(0, Math.Max(1, genome.Length - len));
        var a = genome.Substring(p, Math.Min(len, genome.Length)).ToCharArray();
        for (int i = 0; i < a.Length; i++)
        {
            double x = rng.NextDouble();
            if (x < 0.02) a[i] = "ACGT"[rng.Next(4)];
            else if (x < 0.03) a[i] = 'N';
            else if (x < 0.035) a[i] = "acgtRYKM-*"[rng.Next(10)];
        }

        return new string(a);
    }

    [Test]
    public void RandomLibraries_AreDeterministicAndWellFormed()
    {
        var rng = new Random(20261209);
        for (int it = 0; it < 40; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(60, 200)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            int n = rng.Next(0, 40);
            int rl = rng.Next(5, 70);
            var reads = Enumerable.Range(0, n).Select(_ => RandomRead(rng, genome, rl)).ToList();
            var quals = reads.Select(r => rng.Next(4) == 0 ? null : new string(r.Select(_ => (char)(33 + rng.Next(0, 42))).ToArray())).ToList();
            var opts = new BayesHammerOptions
            {
                QualityOffset = 33,
                HammerMode = rng.Next(5) == 0,
                FilterSingletons = rng.Next(5) == 0,
                InitialRefine = rng.Next(2) == 0,
                UseHammingDistance = rng.Next(6) == 0,
                TrimQuality = rng.Next(0, 12),
                MaxIterations = rng.Next(1, 3),
                ExpandMaxIterations = rng.Next(0, 4),
            };
            BayesHammerResult a = null!, b = null!;
            Assert.DoesNotThrow(() => a = SequenceAssembler.CorrectReadsBayesHammer(reads, quals, opts), $"it {it}");
            b = SequenceAssembler.CorrectReadsBayesHammer(reads, quals, opts);
            Assert.That(a.SingleReads, Is.EqualTo(b.SingleReads), "deterministic");
            Assert.That(a.SingleReads.Count, Is.LessThanOrEqualTo(n));
            Assert.That(a.LeftReads, Is.Empty);
            foreach (string r in a.SingleReads)
            {
                Assert.That(r.Length, Is.GreaterThanOrEqualTo(21).And.LessThanOrEqualTo(rl));
                Assert.That(r.All(c => c is 'A' or 'C' or 'G' or 'T' or 'N'), Is.True, r);
            }

            Assert.That(a.Statistics.SolidKmers, Is.LessThanOrEqualTo(a.Statistics.IndexedKmers));
            Assert.That(a.Statistics.ChangedNucleotides, Is.GreaterThanOrEqualTo(a.Statistics.ChangedReads));
        }
    }

    [Test]
    public void RandomPairedLibraries_KeepPairsAligned()
    {
        var rng = new Random(20261210);
        for (int it = 0; it < 20; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(80, 160)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            int n = rng.Next(0, 25);
            var left = Enumerable.Range(0, n).Select(_ => RandomRead(rng, genome, 50)).ToList();
            var right = Enumerable.Range(0, n).Select(_ => RandomRead(rng, genome, 50)).ToList();
            BayesHammerResult r = null!;
            Assert.DoesNotThrow(() => r = SequenceAssembler.CorrectReadsBayesHammer(left, null, right, null, null, null, new BayesHammerOptions()));
            Assert.That(r.LeftReads.Count, Is.EqualTo(r.RightReads.Count));
            Assert.That(r.PairIndices.Count, Is.EqualTo(r.LeftReads.Count));
            Assert.That(r.PairIndices, Is.Ordered.And.Unique);
            Assert.That(r.LeftReads.Count * 2 + r.SingleReads.Count, Is.LessThanOrEqualTo(2 * n));
        }
    }
}
