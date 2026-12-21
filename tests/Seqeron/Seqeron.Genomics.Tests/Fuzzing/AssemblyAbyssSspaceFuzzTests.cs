namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-SCAFFOLD-001 R16-WP7/WP8: the ABySS DistanceEst / abyss-fac ports, the ABySS and SSPACE merge spellings of <c>Scaffold</c> never throw on
/// valid input, are deterministic and keep their invariants (the real-binary parity itself is locked by the *Real_Tests classes).
/// </summary>
[TestFixture]
public class AssemblyAbyssSspaceFuzzTests
{
    private static string RandomSeq(Random rng, int n, string alphabet = "ACGT")
        => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    [Test]
    public void EstimateAbyssDistances_RandomPairs_AreDeterministicOrderIndependentAndBounded()
    {
        var rng = new Random(20261221);
        for (int it = 0; it < 60; it++)
        {
            int mean = rng.Next(250, 600), sd = rng.Next(10, 60);
            var hist = new List<KeyValuePair<int, int>>();
            for (int s = mean - 4 * sd; s <= mean + 4 * sd; s++)
                hist.Add(new(s, (int)(1000 * Math.Exp(-0.5 * Math.Pow((s - mean) / (double)sd, 2))) + rng.Next(0, 3)));
            var lengths = new[] { rng.Next(800, 5000), rng.Next(800, 5000), rng.Next(800, 5000) };
            var reads = new List<AbyssAlignedRead>();
            for (int i = 0; i < rng.Next(0, 400); i++)
            {
                int c0 = rng.Next(0, 3), c1 = (c0 + 1 + rng.Next(0, 2)) % 3;
                int p0 = rng.Next(0, lengths[c0] - 100), p1 = rng.Next(0, lengths[c1] - 100);
                bool rev = rng.Next(2) == 0;
                int flag = 1 | (rev ? 16 : 32) | 64;
                int tl = (p1 + 100) - p0;
                reads.Add(new AbyssAlignedRead(c0, p0, flag, rng.Next(0, 61), rng.Next(3) == 0 ? "20S80M" : "100M", c1, tl));
            }

            var opts = new AbyssDistanceOptions { Kmer = rng.Next(11, 41), SeedLength = rng.Next(1, 600), MinPairs = rng.Next(1, 6), MinAlign = rng.Next(1, 30) };
            if (rng.Next(3) == 0) opts = opts with { Method = rng.Next(2) == 0 ? AbyssDistanceMethod.Mean : AbyssDistanceMethod.Median };
            IReadOnlyList<AbyssDistanceRecord> a = Array.Empty<AbyssDistanceRecord>();
            try
            {
                a = SequenceAssembler.EstimateAbyssDistances(lengths, hist, reads, opts);
            }
            catch (ArgumentException)
            {
                continue; // documented: a fragment not longer than 2(l-1)
            }

            var names = new[] { "0", "1", "2" };
            string text = SequenceAssembler.FormatAbyssDistances(a, names);
            var shuffled = reads.OrderBy(_ => rng.Next()).ToList();
            Assert.That(SequenceAssembler.FormatAbyssDistances(SequenceAssembler.EstimateAbyssDistances(lengths, hist, shuffled, opts), names), Is.EqualTo(text));
            foreach (var e in a.SelectMany(r => r.ForwardStrand.Concat(r.ReverseStrand)))
            {
                Assert.That(e.Pairs, Is.GreaterThanOrEqualTo(opts.MinPairs));
                Assert.That(e.StdDev, Is.GreaterThanOrEqualTo(0));
            }
        }
    }

    [Test]
    public void CalculateAbyssContiguity_RandomSets_KeepTheOrderInvariants()
    {
        var rng = new Random(20261222);
        for (int it = 0; it < 300; it++)
        {
            var seqs = Enumerable.Range(0, rng.Next(0, 25)).Select(_ => RandomSeq(rng, rng.Next(0, 3000), "ACGTNacgtn")).ToList();
            int min = rng.Next(0, 800);
            var c = SequenceAssembler.CalculateAbyssContiguity(seqs, min, rng.Next(0, 3) == 0 ? rng.Next(1, 40000) : 0);
            Assert.That(c.Count, Is.EqualTo(seqs.Count));
            Assert.That(c.CountAtLeastMin, Is.InRange(0, c.Count));
            if (c.CountAtLeastMin == 0) continue;
            Assert.That(c.Min, Is.LessThanOrEqualTo(c.N75).And.LessThanOrEqualTo(c.N50).And.LessThanOrEqualTo(c.N25).And.LessThanOrEqualTo(c.Max));
            Assert.That(c.N75, Is.LessThanOrEqualTo(c.N50));
            Assert.That(c.N50, Is.LessThanOrEqualTo(c.N25));
            Assert.That(c.L50, Is.InRange(1, c.CountAtLeastMin));
            Assert.That(c.Sum, Is.GreaterThanOrEqualTo(c.Max));
            Assert.That(SequenceAssembler.CalculateAbyssContiguity(seqs.AsEnumerable().Reverse(), min, 0).N50, Is.EqualTo(SequenceAssembler.CalculateAbyssContiguity(seqs, min, 0).N50));
        }
    }

    [Test]
    public void Scaffold_AbyssKmerAndSspaceSpellings_RandomChains_AreDeterministicAndKeepTheContigs()
    {
        var rng = new Random(20261223);
        for (int it = 0; it < 200; it++)
        {
            int n = rng.Next(1, 5);
            var contigs = Enumerable.Range(0, n).Select(_ => RandomSeq(rng, rng.Next(30, 140), rng.Next(4) == 0 ? "ACGTNn" : "ACGT")).ToList();
            var links = Enumerable.Range(0, n - 1).Select(i => new SequenceAssembler.ScaffoldLink(i, i + 1, rng.Next(-30, 60), rng.Next(3) == 0, rng.Next(3) == 0)).ToList();
            int k = rng.Next(11, 41);
            var viaAbyss = SequenceAssembler.Scaffold(contigs, links, unknownGapLength: 1, abyssKmer: k);
            Assert.That(SequenceAssembler.Scaffold(contigs, links, unknownGapLength: 1, abyssKmer: k), Is.EqualTo(viaAbyss));
            var viaSspace = SequenceAssembler.Scaffold(contigs, links, sspaceMinOverlap: rng.Next(10, 25));
            Assert.That(viaAbyss.Count, Is.EqualTo(viaSspace.Count));
            Assert.That(viaAbyss.All(s => s.Length > 0), Is.True);   // the chomp retry may remove trailing n's of the contigs, so no tighter length bound holds
            Assert.That(viaSspace.Sum(s => s.Length), Is.GreaterThanOrEqualTo(contigs.Sum(c => c.Length) - (n - 1) * 100));
        }
    }
}
