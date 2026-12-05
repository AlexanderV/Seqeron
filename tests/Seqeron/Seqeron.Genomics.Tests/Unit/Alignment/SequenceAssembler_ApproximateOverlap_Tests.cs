// ASSEMBLY-OLC-001 R3-WP10 — approximate-identity (MinIdentity < 1, default 0.9) all-pairs overlaps on the generalized suffix array
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md (R3-WP10 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-OLC-001.md
// Method: per overlap length L the pigeonhole seed floor(L/(h_L+1)) (h_L = MaxAllowedMismatches(L)) looked up on the suffix array,
//         keeping only occurrences that line up with the end of read i, + the unchanged identity verification.
//         Oracles: the previous global-seed k-mer prefilter (useSuffixArray: false) and the all-pairs FindOverlap scan (useSeedFilter: false).

using System.Diagnostics;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ApproximateOverlap_Tests
{
    private static string Rc(string s)
    {
        var a = s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }).ToArray();
        return new string(a);
    }

    private static List<string> RandomReads(Random rng, string alphabet)
    {
        int genomeLen = rng.Next(40, 200);
        var genome = new string(Enumerable.Range(0, genomeLen).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
        if (rng.Next(5) == 0)
            genome = string.Concat(Enumerable.Repeat(genome[..Math.Min(6, genome.Length)], 30)); // periodic: many equal overlaps
        int count = rng.Next(2, 16);
        int minLen = rng.Next(6, 30), maxLen = rng.Next(30, 80);
        var reads = new List<string>();
        for (int r = 0; r < count; r++)
        {
            int len = Math.Min(rng.Next(minLen, maxLen + 1), genome.Length);
            int start = rng.Next(0, genome.Length - len + 1);
            var chars = genome.Substring(start, len).ToCharArray();
            int subs = rng.Next(0, 1 + len / 8); // substitutions, also N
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

    private static (int, int, int, int, int)[] Edges(IEnumerable<Overlap> o)
        => o.Select(x => (x.ReadIndex1, x.ReadIndex2, x.OverlapLength, x.Position1, x.Position2)).ToArray();

    [Test]
    public void FindAllOverlaps_ApproximateIdentity_EqualsReferencePaths_On2700RandomReadSets()
    {
        var rng = new Random(20261206);
        int sets = 0, edgeCount = 0, withEdges = 0;
        foreach (double minIdentity in new[] { 0.8, 0.9, 0.95 })
        {
            for (int t = 0; t < 900; t++)
            {
                string alphabet = rng.Next(6) switch { 0 => "AC", 1 => "ACGTN", 2 => "ACGTacgt", _ => "ACGT" };
                var reads = RandomReads(rng, alphabet);
                int minOverlap = rng.Next(5, 41);

                var actual = FindAllOverlapsCore(reads, minOverlap, minIdentity, CancellationToken.None, null);
                var oldSeed = FindAllOverlapsCore(reads, minOverlap, minIdentity, CancellationToken.None, null, useSuffixArray: false);
                var scan = FindAllOverlapsCore(reads, minOverlap, minIdentity, CancellationToken.None, null, useSeedFilter: false);
                Assert.That(Edges(actual), Is.EqualTo(Edges(oldSeed)), $"set {sets} (old seed filter): identity {minIdentity}, minOverlap {minOverlap}");
                Assert.That(Edges(actual), Is.EqualTo(Edges(scan)), $"set {sets} (all-pairs scan): identity {minIdentity}, minOverlap {minOverlap}");
                sets++;
                edgeCount += actual.Count;
                if (actual.Count > 0) withEdges++;
            }
        }

        Assert.That(sets, Is.EqualTo(2700));
        Assert.That(withEdges, Is.GreaterThan(1000), "the generator must produce non-trivial overlap sets");
        TestContext.Out.WriteLine($"{sets} sets, {withEdges} with edges, {edgeCount} edges, all identical");
    }

    [Test]
    public void FindAllOverlaps_BothStrandModels_ReverseComplementReadsAdded_EqualsReferencePaths()
    {
        // The strand model of AssembleOLC (single strand / reads + reverse complements) only changes the read set handed to the overlap scan.
        var rng = new Random(77);
        for (int t = 0; t < 200; t++)
        {
            var reads = RandomReads(rng, "ACGT");
            var both = reads.Concat(reads.Select(Rc)).ToList();
            foreach (var set in new[] { reads, both })
            {
                int minOverlap = rng.Next(5, 30);
                var actual = FindAllOverlapsCore(set, minOverlap, 0.9, CancellationToken.None, null);
                var scan = FindAllOverlapsCore(set, minOverlap, 0.9, CancellationToken.None, null, useSeedFilter: false);
                Assert.That(Edges(actual), Is.EqualTo(Edges(scan)), $"case {t}");
            }
        }
    }

    [Test]
    public void FindAllOverlaps_PublicApi_ApproximateOverlap_FindsKnownEdgeWithMismatch()
    {
        // 30-base overlap with 2 mismatches (identity 28/30 = 0.933 >= 0.9) between suffix of read 0 and prefix of read 1.
        string core = "ACGTTGCAAGCTTCGATCGGATCCATGCAT";
        string mutated = core.Remove(5, 1).Insert(5, "A").Remove(20, 1).Insert(20, "T");
        var reads = new List<string> { "TTTTTTTTTTGGGG" + core, mutated + "CCCCAAAAGGGGTTTT" };
        var edges = FindAllOverlaps(reads, 20, 0.9);
        Assert.That(edges.Any(e => e.ReadIndex1 == 0 && e.ReadIndex2 == 1 && e.OverlapLength == 30), Is.True);
    }

    [Test]
    public void FindAllOverlaps_Approximate_4400Reads_Speed()
    {
        // 4000 reads of 100 bp from a 60 kb genome with 2 % substitutions + 400 inner reads; default MinIdentity 0.9 / MinOverlap 20.
        var rng = new Random(11);
        var genome = new string(Enumerable.Range(0, 60_000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 4000).Select(_ =>
        {
            var c = genome.Substring(rng.Next(0, genome.Length - 100), 100).ToCharArray();
            for (int k = 0; k < c.Length; k++)
                if (rng.NextDouble() < 0.02) c[k] = "ACGT"[rng.Next(4)];
            return new string(c);
        }).ToList();
        for (int k = 0; k < 400; k++)
            reads.Add(reads[rng.Next(4000)].Substring(rng.Next(0, 30), 60));

        var sw = Stopwatch.StartNew();
        var fast = FindAllOverlapsCore(reads, 20, 0.9, CancellationToken.None, null);
        long fastMs = sw.ElapsedMilliseconds;
        var subset = reads.Take(1500).ToList();
        sw.Restart();
        var fastSub = FindAllOverlapsCore(subset, 20, 0.9, CancellationToken.None, null);
        long fastSubMs = sw.ElapsedMilliseconds;
        sw.Restart();
        var old = FindAllOverlapsCore(subset, 20, 0.9, CancellationToken.None, null, useSuffixArray: false);
        long oldMs = sw.ElapsedMilliseconds;
        Assert.That(Edges(fastSub), Is.EqualTo(Edges(old)));
        TestContext.Out.WriteLine($"approximate overlaps at 0.9 / 20: {reads.Count} reads {fastMs} ms ({fast.Count} edges); 1500 reads: suffix array {fastSubMs} ms vs global-seed prefilter {oldMs} ms ({fastSub.Count} edges)");
        Assert.That(fast.Count, Is.GreaterThan(1000));
    }
}
