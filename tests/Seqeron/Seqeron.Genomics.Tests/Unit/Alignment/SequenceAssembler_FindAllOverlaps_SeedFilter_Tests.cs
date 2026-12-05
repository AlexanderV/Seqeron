// ASSEMBLY-OLC-001 — FindAllOverlaps pigeonhole seed prefilter (A1-4): output must be identical to the
// all-pairs FindOverlap scan. Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md
// Source: pigeonhole principle (an overlap of length L with <= m mismatches has an exact segment of length
// floor(L / (m + 1))); seed-and-extend overlap detection (Myers 2005 / Celera, Gusfield "Algorithms on
// Strings, Trees and Sequences" ch.7 q-gram filters).
using System.Diagnostics;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_FindAllOverlaps_SeedFilter_Tests
{
    // Private brute-force reference: every ordered pair through the single-pair FindOverlap.
    private static List<SequenceAssembler.Overlap> BruteForce(IReadOnlyList<string> reads, int minOverlap, double minIdentity)
    {
        var all = new List<SequenceAssembler.Overlap>();
        for (int i = 0; i < reads.Count; i++)
            for (int j = 0; j < reads.Count; j++)
            {
                if (i == j) continue;
                var o = SequenceAssembler.FindOverlap(reads[i], reads[j], minOverlap, minIdentity);
                if (o.HasValue) all.Add(new SequenceAssembler.Overlap(i, j, o.Value.length, o.Value.pos1, o.Value.pos2));
            }
        return all;
    }

    private static string RandomRead(Random rng, string alphabet, int length) =>
        new(Enumerable.Range(0, length).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static string Mutate(Random rng, string s, double rate, string alphabet)
    {
        var c = s.ToCharArray();
        for (int i = 0; i < c.Length; i++)
            if (rng.NextDouble() < rate) c[i] = alphabet[rng.Next(alphabet.Length)];
        return new string(c);
    }

    [Test]
    public void FindAllOverlaps_SeedPrefilter_IdenticalToBruteForce_5000RandomReadSets()
    {
        var rng = new Random(23_001);
        double[] identities = { 1.0, 0.95, 0.9, 0.8, 0.75, 0.6, 0.5, 0.0 };
        string[] alphabets = { "ACGT", "AC", "ACGTNacgtn" };
        for (int trial = 0; trial < 5000; trial++)
        {
            string alphabet = alphabets[rng.Next(alphabets.Length)];
            string genome = RandomRead(rng, alphabet, rng.Next(10, 70));
            int count = rng.Next(0, 9);
            var reads = new List<string>();
            for (int r = 0; r < count; r++)
            {
                if (rng.Next(4) == 0) { reads.Add(RandomRead(rng, alphabet, rng.Next(0, 30))); continue; }
                int start = rng.Next(0, genome.Length);
                int len = rng.Next(1, Math.Min(35, genome.Length - start) + 1);
                string frag = genome.Substring(start, len);
                reads.Add(Mutate(rng, rng.Next(5) == 0 ? frag.ToLowerInvariant() : frag, rng.NextDouble() * 0.3, alphabet));
            }

            int minOverlap = rng.Next(1, 14);
            double minIdentity = identities[rng.Next(identities.Length)];
            var expected = BruteForce(reads, minOverlap, minIdentity);

            Assert.That(SequenceAssembler.FindAllOverlaps(reads, minOverlap, minIdentity), Is.EqualTo(expected),
                $"trial {trial}: minOverlap {minOverlap}, minIdentity {minIdentity}, reads {string.Join(",", reads)}");
            if (trial % 10 == 0)
                Assert.That(SequenceAssembler.FindAllOverlaps(reads, minOverlap, minIdentity, CancellationToken.None), Is.EqualTo(expected),
                    $"cancellable overload, trial {trial}");
        }
    }

    [Test]
    public void FindAllOverlaps_SeedPrefilter_ZeroIdentityFallsBackToBruteForce()
    {
        var reads = new[] { "AAAAAAAAAA", "CCCCCCCCCC", "GGGGGGGGGG" };

        var overlaps = SequenceAssembler.FindAllOverlaps(reads, 5, 0.0);

        Assert.That(overlaps, Has.Count.EqualTo(6), "identity 0 accepts the longest window for every ordered pair.");
        Assert.That(overlaps, Is.EqualTo(BruteForce(reads, 5, 0.0)));
    }

    [Test]
    public void FindAllOverlaps_SeedPrefilter_CancellationStillObserved()
    {
        var reads = Enumerable.Range(0, 20).Select(i => "ACGTACGTAC" + i).ToList();
        using var cts = new CancellationTokenSource();
        cts.Cancel();

        Assert.Throws<OperationCanceledException>(() => SequenceAssembler.FindAllOverlaps(reads, 5, 0.9, cts.Token));
    }

    // Performance (A1-4): N = 2000 reads of length 100 from a 20 kb genome, minOverlap 30, identity 0.9 (seed
    // length 7). The all-pairs scan is quadratic in N (measured once: 250.9 s at N = 2000 vs 1.08 s for the
    // prefilter, 13935 edges, identical output); to keep the test fast the brute force is timed on the first
    // 200 reads and scaled by (2000 / 200)^2 = 100 (pairs). The assertion is a generous ratio (>= 3x).
    [Test]
    [Category("Performance")]
    public void FindAllOverlaps_SeedPrefilter_IsFasterThanBruteForce_N2000()
    {
        var rng = new Random(23_002);
        string genome = RandomRead(rng, "ACGT", 20_000);
        var reads = Enumerable.Range(0, 2000)
            .Select(_ => Mutate(rng, genome.Substring(rng.Next(0, genome.Length - 100), 100), 0.02, "ACGT")).ToList();
        var subset = reads.Take(200).ToList();

        var sw = Stopwatch.StartNew();
        var fast = SequenceAssembler.FindAllOverlaps(reads, 30, 0.9);
        long fastMs = sw.ElapsedMilliseconds;
        sw.Restart();
        var slowSubset = BruteForce(subset, 30, 0.9);
        long slowScaledMs = sw.ElapsedMilliseconds * 100;

        TestContext.Out.WriteLine($"N=2000 L=100 minOverlap=30 id=0.9: prefilter {fastMs} ms, brute force ~{slowScaledMs} ms (200-read subset x100), edges {fast.Count}");
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.FindAllOverlaps(subset, 30, 0.9), Is.EqualTo(slowSubset));
            Assert.That(fastMs * 3, Is.LessThan(slowScaledMs), "prefilter must be at least 3x faster than the all-pairs scan");
        });
    }
}
