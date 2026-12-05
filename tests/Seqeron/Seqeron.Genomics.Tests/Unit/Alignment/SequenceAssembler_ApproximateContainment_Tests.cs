// ASSEMBLY-OLC-001 R3-WP9 — approximate-identity (MinIdentity < 1, default 0.9) containment on the generalized suffix array
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md (R3-WP9 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-OLC-001.md
// Method: pigeonhole exact-seed filter (a window with <= h mismatches contains one of h+1 disjoint exact segments of the read;
//         the idea of FindAllOverlapsCore's overlap prefilter) + the unchanged identity verification. Oracle: the existing
//         window scan FindContainer (kept internal as the reference) — the output must be identical, read for read.

using System.Diagnostics;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ApproximateContainment_Tests
{
    private static string Rc(string s)
    {
        var a = s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }).ToArray();
        return new string(a);
    }

    private static List<string> RandomReads(Random rng, string alphabet, int minLen, int maxLen)
    {
        int genomeLen = rng.Next(40, 160);
        var genome = new string(Enumerable.Range(0, genomeLen).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
        if (rng.Next(5) == 0)
            genome = string.Concat(Enumerable.Repeat(genome[..Math.Min(6, genome.Length)], 20)); // periodic: many equal windows
        int count = rng.Next(2, 14);
        var reads = new List<string>();
        for (int r = 0; r < count; r++)
        {
            int len = Math.Min(rng.Next(minLen, maxLen + 1), genome.Length);
            int start = rng.Next(0, genome.Length - len + 1);
            var chars = genome.Substring(start, len).ToCharArray();
            int subs = rng.Next(0, 1 + len / 6); // substitutions, also N and lower case
            for (int s = 0; s < subs; s++)
                chars[rng.Next(len)] = rng.Next(4) == 0 ? 'N' : alphabet[rng.Next(alphabet.Length)];
            if (rng.Next(6) == 0)
                for (int k = 0; k < chars.Length; k++)
                    chars[k] = char.ToLowerInvariant(chars[k]);
            string read = new(chars);
            reads.Add(rng.Next(6) == 0 ? Rc(read) : read);
            if (rng.Next(8) == 0)
                reads.Add(reads[^1]); // duplicate
        }

        return reads;
    }

    [Test]
    public void RemoveContainedReads_ApproximateIdentity_EqualsFindContainerScan_On2400RandomReadSets_BothStrandModels()
    {
        var rng = new Random(20261205);
        int sets = 0, contained = 0, nonTrivial = 0;
        foreach (double minIdentity in new[] { 0.8, 0.9, 0.95 })
        {
            for (int t = 0; t < 400; t++)
            {
                string alphabet = rng.Next(6) switch { 0 => "AC", 1 => "ACGTN", 2 => "ACGTacgt", _ => "ACGT" };
                var reads = RandomReads(rng, alphabet, rng.Next(8, 20), rng.Next(20, 60));
                int minOverlap = rng.Next(1, 25);
                foreach (bool both in new[] { false, true })
                {
                    string[]? reverse = both ? reads.Select(Rc).ToArray() : null;
                    var param = new AssemblyParameters(minOverlap, minIdentity, 31, 100);
                    var (containedIn, _, nodeOf) = RemoveContainedReads(reads, reverse, param);
                    for (int j = 0; j < reads.Count; j++)
                    {
                        var expected = FindContainer(reads, reverse, j, minOverlap, minIdentity);
                        Assert.That(containedIn[j], Is.EqualTo(expected),
                            $"identity {minIdentity} set {t} strands {(both ? 2 : 1)} read {j}: [{string.Join(",", reads)}] minOverlap {minOverlap}");
                        Assert.That(nodeOf[j] < 0, Is.EqualTo(expected.HasValue));
                        if (expected.HasValue) contained++;
                        if (expected.HasValue && expected.Value.Reversed) nonTrivial++;
                    }
                }

                sets++;
            }
        }

        Assert.That(sets, Is.EqualTo(1200));
        Assert.That(contained, Is.GreaterThan(1500));
        Assert.That(nonTrivial, Is.GreaterThan(100), "containers found on the reverse-complement strand");
    }

    [Test]
    public void FindContainersApproximate_Directly_EqualsFindContainerScan_On1200RandomReadSets_MoreIdentities()
    {
        var rng = new Random(913);
        int checkedReads = 0, withContainer = 0;
        for (int t = 0; t < 1200; t++)
        {
            double minIdentity = new[] { 0.0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99 }[rng.Next(8)];
            var reads = RandomReads(rng, rng.Next(3) == 0 ? "ACGTN" : "ACGT", 6, 50);
            string[]? reverse = rng.Next(2) == 0 ? reads.Select(Rc).ToArray() : null;
            int minOverlap = rng.Next(1, 12);
            var got = FindContainersApproximate(reads, reverse, minOverlap, minIdentity);
            for (int j = 0; j < reads.Count; j++)
            {
                var expected = FindContainer(reads, reverse, j, minOverlap, minIdentity);
                Assert.That(got[j], Is.EqualTo(expected), $"identity {minIdentity} set {t} read {j}: [{string.Join(",", reads)}] minOverlap {minOverlap}");
                checkedReads++;
                if (expected.HasValue) withContainer++;
            }
        }

        Assert.That(checkedReads, Is.GreaterThan(5000));
        Assert.That(withContainer, Is.GreaterThan(1000));
    }

    [Test]
    public void MaxAllowedMismatches_IsTheLargestHWithIdentityAtLeastMinIdentity()
    {
        // identity (m - h)/m >= minIdentity: m = 100 -> 10 at 0.9, 5 at 0.95, 20 at 0.8; m = 20 -> 2 at 0.9
        var cases = new[] { (100, 0.9, 10), (100, 0.95, 5), (100, 0.8, 20), (20, 0.9, 2), (30, 0.9, 3), (19, 0.9, 1), (50, 1.0, 0), (7, 0.0, 7) };
        foreach (var (m, id, h) in cases)
        {
            var reads = new[] { new string('A', m), new string('A', m) + "C" };
            // a window with exactly h mismatches is contained, h + 1 mismatches is not (identity check through the public containment rule)
            string withH = new string('A', m - h) + new string('C', h);
            string withH1 = h + 1 <= m ? new string('A', m - h - 1) + new string('C', h + 1) : "";
            var host = new string('A', m) + "T";
            Assert.That(FindContainersApproximate(new[] { host, withH }, null, 1, id)[1], Is.Not.Null, $"m {m} id {id}: {h} mismatches allowed");
            if (withH1.Length > 0)
                Assert.That(FindContainersApproximate(new[] { host, withH1 }, null, 1, id)[1], Is.Null, $"m {m} id {id}: {h + 1} mismatches rejected");
        }
    }

    [Test]
    public void ApproximateContainment_HandCheckedExample_SubstitutionWindowAndReverseStrand()
    {
        // 20-mer with 2 substitutions (identity 0.9) inside a 30-mer host at offset 4; its reverse complement is contained on the reverse strand
        string host = "TTTTACGTACGGATCCATGCAAGTCTGGAA";
        string window = host.Substring(4, 20);
        var sub = window.ToCharArray();
        sub[3] = sub[3] == 'A' ? 'C' : 'A';
        sub[15] = sub[15] == 'A' ? 'C' : 'A';
        string read = new(sub);
        var forward = FindContainersApproximate(new[] { host, read }, null, 20, 0.9);
        Assert.That(forward[1], Is.EqualTo((0, 4, false)));
        Assert.That(forward[0], Is.Null);
        var both = FindContainersApproximate(new[] { host, Rc(read) }, new[] { Rc(host), read }, 20, 0.9);
        Assert.That(both[1], Is.Not.Null);
        Assert.That(both[1]!.Value.Reversed, Is.True);
        // one more substitution (3/20 = 0.85 < 0.9) is no longer contained
        sub[8] = sub[8] == 'A' ? 'C' : 'A';
        Assert.That(FindContainersApproximate(new[] { host, new string(sub) }, null, 20, 0.9)[1], Is.Null);
    }

    [Test]
    public void DefaultIdentity_4000Reads_SeedFilterVersusWindowScan_Speed()
    {
        // 4000 reads of 100 bp from a 60 kb genome with 2 % substitutions; default MinIdentity 0.9 / MinOverlap 20.
        var rng = new Random(11);
        var genome = new string(Enumerable.Range(0, 60_000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 4000).Select(_ =>
        {
            var c = genome.Substring(rng.Next(0, genome.Length - 100), 100).ToCharArray();
            for (int k = 0; k < c.Length; k++)
                if (rng.NextDouble() < 0.02) c[k] = "ACGT"[rng.Next(4)];
            return new string(c);
        }).ToList();
        // add some shorter reads that lie inside others so the result is not empty
        for (int k = 0; k < 400; k++)
            reads.Add(reads[rng.Next(4000)].Substring(rng.Next(0, 30), 60));
        var param = new AssemblyParameters(20, 0.9, 31, 100);

        var sw = Stopwatch.StartNew();
        var (containedIn, _, _) = RemoveContainedReads(reads, null, param);
        long fastMs = sw.ElapsedMilliseconds;

        var sample = Enumerable.Range(0, 300).Select(_ => rng.Next(reads.Count)).Distinct().ToList();
        sw.Restart();
        foreach (int j in sample)
            Assert.That(containedIn[j], Is.EqualTo(FindContainer(reads, null, j, 20, 0.9)), $"read {j}");
        long scanMs = sw.ElapsedMilliseconds;
        TestContext.Out.WriteLine($"approximate containment, {reads.Count} reads x 100 bp at 0.9: seed filter {fastMs} ms for all reads; window scan {scanMs} ms for {sample.Count} reads ({scanMs * reads.Count / Math.Max(1, sample.Count)} ms extrapolated)");
        Assert.That(containedIn.Count(c => c.HasValue), Is.GreaterThan(100));

        // approximate overlaps at the same identity (existing pigeonhole prefilter of FindAllOverlapsCore): speed and agreement with the all-pairs scan on a subset
        var subset = reads.Take(250).ToList();
        sw.Restart();
        var edges = FindAllOverlaps(reads.Take(1500).ToList(), 20, 0.9);
        long overlapMs = sw.ElapsedMilliseconds;
        sw.Restart();
        var slow = FindAllOverlapsCore(subset, 20, 0.9, CancellationToken.None, null, useSeedFilter: false);
        long slowMs = sw.ElapsedMilliseconds;
        Assert.That(FindAllOverlaps(subset, 20, 0.9).Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)),
            Is.EqualTo(slow.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength))));
        TestContext.Out.WriteLine($"approximate overlaps, 1500 reads x 100 bp at 0.9: seed filter {overlapMs} ms ({edges.Count} edges); all-pairs scan {slowMs} ms for 250 reads");
    }
}
