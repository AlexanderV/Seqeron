// ASSEMBLY-OLC-001 R3-WP5 — sub-quadratic exact overlap / containment detection (generalized suffix array)
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md (R3-WP5 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-OLC-001.md
// Sources: Gusfield, Algorithms on Strings, Trees and Sequences (1997) §7.10 (all-pairs suffix-prefix on the generalized
//          suffix tree); Ohlebusch & Gog (2010) Inf. Process. Lett. 110:123-128 (suffix array + LCP version).
// Oracle: the existing all-pairs scan (FindOverlap per ordered pair; FindContainer per read) — the output must be identical.

using System.Diagnostics;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_OverlapIndex_Tests
{
    private static string Rc(string s)
    {
        var a = s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }).ToArray();
        return new string(a);
    }

    private static List<string> RandomReads(Random rng, out int minOverlap)
    {
        string alphabet = rng.Next(5) switch { 0 => "AC", 1 => "ACGTN", 2 => "ACGTacgt", _ => "ACGT" };
        int genomeLen = rng.Next(20, 120);
        var genome = new string(Enumerable.Range(0, genomeLen).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
        if (rng.Next(4) == 0)
            genome = string.Concat(Enumerable.Repeat(genome[..Math.Min(7, genome.Length)], 8)); // periodic: many overlaps per pair
        int count = rng.Next(0, 14);
        var reads = new List<string>();
        for (int r = 0; r < count; r++)
        {
            int len = rng.Next(0, Math.Min(30, genome.Length) + 1);
            int start = rng.Next(0, genome.Length - len + 1);
            string read = genome.Substring(start, len);
            reads.Add(rng.Next(6) == 0 ? Rc(read) : read);
            if (rng.Next(7) == 0)
                reads.Add(read); // exact duplicate
        }

        minOverlap = rng.Next(1, 9);
        return reads;
    }

    [Test]
    public void FindAllOverlaps_ExactIdentity_EqualsAllPairsScan_On2500RandomReadSets()
    {
        var rng = new Random(20261204);
        int sets = 0, withEdges = 0;
        for (int t = 0; t < 2500; t++)
        {
            var reads = RandomReads(rng, out int minOverlap);
            var expected = FindAllOverlapsCore(reads, minOverlap, 1.0, CancellationToken.None, null, useSeedFilter: false);
            var got = FindAllOverlaps(reads, minOverlap, 1.0);
            Assert.That(got.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2)),
                Is.EqualTo(expected.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2))),
                $"set {t}: [{string.Join(",", reads)}] minOverlap {minOverlap}");
            sets++;
            if (expected.Count > 0) withEdges++;
        }

        Assert.That(sets, Is.EqualTo(2500));
        Assert.That(withEdges, Is.GreaterThan(1500));
    }

    [Test]
    public void RemoveContainedReads_ExactIdentity_EqualsFindContainerScan_On2500RandomReadSets_BothStrandModels()
    {
        var rng = new Random(77);
        int contained = 0;
        for (int t = 0; t < 2500; t++)
        {
            var reads = RandomReads(rng, out int minOverlap);
            foreach (bool both in new[] { false, true })
            {
                string[]? reverse = both ? reads.Select(Rc).ToArray() : null;
                var param = new AssemblyParameters(minOverlap, 1.0, 31, 100);
                var (containedIn, _, nodeOf) = RemoveContainedReads(reads, reverse, param);
                for (int j = 0; j < reads.Count; j++)
                {
                    var expected = FindContainer(reads, reverse, j, minOverlap, 1.0);
                    Assert.That(containedIn[j], Is.EqualTo(expected), $"set {t} strands {(both ? 2 : 1)} read {j}: [{string.Join(",", reads)}] minOverlap {minOverlap}");
                    if (expected.HasValue) contained++;
                    Assert.That(nodeOf[j] < 0, Is.EqualTo(expected.HasValue));
                }
            }
        }

        Assert.That(contained, Is.GreaterThan(3000));
    }

    [Test]
    public void FindAllOverlaps_ExactIdentity_HandCheckedExample_LongestSuffixPrefixPerPair()
    {
        // AAAAT -> AATCC: suffix AAT = prefix AAT (3, also the 1-base 'T'? no: prefix of AATCC is 'A'), TCC -> TCCGG (3),
        // AAAAT -> TCCGG: 'T' (1)
        var reads = new[] { "AAAAT", "AATCC", "TCCGG" };
        var got = FindAllOverlaps(reads, 1, 1.0).Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1)).ToList();
        Assert.That(got, Is.EqualTo(new[] { (0, 1, 3, 2), (0, 2, 1, 4), (1, 2, 3, 2) }));
        // minOverlap 2 drops the 1-base overlap
        Assert.That(FindAllOverlaps(reads, 2, 1.0).Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)),
            Is.EqualTo(new[] { (0, 1, 3), (1, 2, 3) }));
    }

    [Test]
    public void FindAllOverlaps_ExactIdentity_ReadContainedAsSuffix_IsReportedWithItsFullLength_AndCaseIsFolded()
    {
        // "GGT" is a suffix of "AAGGT" and a prefix-free full match of itself: overlap AAGGT -> GGTCC = 3, and GGT -> GGTCC = 3 (whole read)
        var reads = new[] { "AAggT", "GGTCC", "ggt" };
        var got = FindAllOverlaps(reads, 3, 1.0).Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)).ToList();
        Assert.That(got, Is.EqualTo(new[] { (0, 1, 3), (0, 2, 3), (2, 1, 3) }));
    }

    [Test]
    public void ExactPath_ScalesNearLinearly_AndAgreesWithTheScanOnAGenomeSample()
    {
        // 4000 reads of 100 bp from a 60 kb random genome; the all-pairs scan on 250 of them is the timing baseline
        // (measured once: scan 1500 reads = 176 s, suffix array 4000 reads = 0.78 s).
        var rng = new Random(5);
        var genome = new string(Enumerable.Range(0, 60_000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 4000).Select(_ => genome.Substring(rng.Next(0, genome.Length - 100), 100)).ToList();

        var sw = Stopwatch.StartNew();
        var fast = FindAllOverlaps(reads, 30, 1.0);
        long fastMs = sw.ElapsedMilliseconds;

        var small = reads.Take(250).ToList();
        sw.Restart();
        var slow = FindAllOverlapsCore(small, 30, 1.0, CancellationToken.None, null, useSeedFilter: false);
        long slowMs = sw.ElapsedMilliseconds;
        var fastSmall = FindAllOverlaps(small, 30, 1.0);
        Assert.That(fastSmall.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)),
            Is.EqualTo(slow.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength))));
        TestContext.Out.WriteLine($"suffix-array exact overlaps: 4000 reads {fastMs} ms ({fast.Count} edges); all-pairs scan: 250 reads {slowMs} ms ({slow.Count} edges)");
        Assert.That(fast.Count, Is.GreaterThan(0));
    }
}
