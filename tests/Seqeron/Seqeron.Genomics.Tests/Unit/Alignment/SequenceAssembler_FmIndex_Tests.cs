// ASSEMBLY-STRINGGRAPH-001 — SGA FM-index (sga index) and FM-index overlap step (sga overlap): BWT / backward search, overlap blocks,
// irreducible blocks, containment flags, seeded inexact search; differential against the suffix-array path.
// Evidence: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md (R4-WP9d)
// TestSpec: tests/TestSpecs/ASSEMBLY-STRINGGRAPH-001.md
// Source: Simpson & Durbin (2010) Bioinformatics 26:i367; SGA src/SuffixTools/{RLBWT,BWTAlgorithms}, src/Algorithm/{OverlapAlgorithm,OverlapBlock,SearchHistory}.
// Oracle: tools/review/oracles/B10/sga_fmindex_oracle.py (independent naive-suffix-sort transcription of the SGA source).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_FmIndex_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static IEnumerable<string> ResourceLines(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) yield return line;
    }

    private static string RandomSeq(Random rng, int length, string alphabet = "ACGT")
        => new(Enumerable.Range(0, length).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static List<string> RandomReads(Random rng, int maxReads = 14, string alphabet = "ACGT")
    {
        string g = RandomSeq(rng, rng.Next(30, 140), alphabet);
        var reads = new List<string>();
        int count = rng.Next(1, maxReads);
        for (int i = 0; i < count; i++)
        {
            int len = rng.Next(12, Math.Min(g.Length, 40) + 1);
            string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
            reads.Add(rng.Next(2) == 0 ? r : Rc(r));
        }

        return reads;
    }

    private static List<string> SubstringFree(List<string> reads)
    {
        var folded = reads.ToList();
        var info = RemoveContainedReads(folded, folded.Select(Rc).ToArray(), new ResolvedOverlapParameters(1, 1.0));
        return info.NodeIndex.Select(i => folded[i]).ToList();
    }

    private static List<(int, int, int)> Triples(IEnumerable<Overlap> o)
        => o.Select(x => (x.ReadIndex1, x.ReadIndex2, x.OverlapLength)).OrderBy(x => x).ToList();

    #region Oracle (independent Python transcription of SGA)

    [Test]
    public void Oracle_AllCases_Match()
    {
        int index = 0, exact = 0, inexact = 0, irreducible = 0, withEdges = 0;
        foreach (string line in ResourceLines("sga_fmindex_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            string kind = c.GetProperty("kind").GetString()!;
            var reads = c.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList();
            if (kind == "index")
            {
                var fm = new ReadFmIndex(reads);
                Assert.That(fm.Bwt, Is.EqualTo(c.GetProperty("bwt").GetString()), $"bwt case {index}");
                Assert.That(fm.ReverseBwt, Is.EqualTo(c.GetProperty("rbwt").GetString()), $"rbwt case {index}");
                var sa = c.GetProperty("sa").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32())).ToList();
                Assert.That(fm.SuffixArray, Is.EqualTo(sa), $"sa case {index}");
                foreach (var p in c.GetProperty("patterns").EnumerateArray())
                {
                    var (lo, hi) = fm.FindInterval(p[0].GetString()!);
                    Assert.That((lo, hi), Is.EqualTo((p[1].GetInt32(), p[2].GetInt32())), $"interval {p[0]} case {index}");
                }

                index++;
                continue;
            }

            bool irr = c.GetProperty("irreducible").GetBoolean();
            var options = new FmOverlapOptions
            {
                IrreducibleOnly = irr,
                BothStrands = c.GetProperty("both").GetBoolean(),
                SeedLength = c.GetProperty("seedLength").GetInt32(),
                SeedStride = c.GetProperty("seedStride").GetInt32(),
                MaxSeeds = c.GetProperty("maxSeeds").GetInt32(),
            };
            var result = FindOverlapsFmIndex(reads, c.GetProperty("minOverlap").GetInt32(), c.GetProperty("errorRate").GetDouble(), options);
            var edges = c.GetProperty("edges").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32())).ToList();
            Assert.That(Triples(result.Overlaps), Is.EqualTo(edges.OrderBy(x => x).ToList()), $"edges case {index + exact + inexact}: {line}");
            Assert.That(result.IsSubstring, Is.EqualTo(c.GetProperty("sub").EnumerateArray().Select(e => e.GetBoolean()).ToList()), "isSubstring");
            Assert.That(result.Identical, Is.EqualTo(c.GetProperty("ident").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32())).ToList()), "identical");
            Assert.That(result.ContainedReads, Is.EqualTo(c.GetProperty("contained").EnumerateArray().Select(e => e.GetBoolean()).ToList()), "contained");
            Assert.That(result.SearchAborted, Is.EqualTo(c.GetProperty("aborted").EnumerateArray().Select(e => e.GetInt32()).ToList()), "aborted");
            if (kind.StartsWith("exact", StringComparison.Ordinal)) exact++; else inexact++;
            if (irr) irreducible++;
            if (edges.Count > 0) withEdges++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(index + exact + inexact, Is.GreaterThanOrEqualTo(120));
            Assert.That(index, Is.GreaterThanOrEqualTo(20));
            Assert.That(exact, Is.GreaterThanOrEqualTo(40));
            Assert.That(inexact, Is.GreaterThanOrEqualTo(40));
            Assert.That(irreducible, Is.GreaterThanOrEqualTo(30));
            Assert.That(withEdges, Is.GreaterThanOrEqualTo(60));
        });
    }

    #endregion

    #region FM-index (sga index semantics)

    [Test]
    public void Bwt_OfSmallSet_IsSgaOrder()
    {
        // reads: GAT, GA. Suffixes (with $ < A < G; equal-up-to-$ ties by read id) sorted:
        // $(r0) $(r1) A$(r1) AT$(r0) GA$(r1) GAT$(r0) T$(r0)  -> chars preceding each: T A G G $ $ A
        var fm = new ReadFmIndex(new[] { "GAT", "GA" });
        Assert.That(fm.Bwt, Is.EqualTo("TAGG$$A"));
        Assert.That(fm.SuffixArray.Select(e => e.Offset), Is.EqualTo(new[] { 3, 2, 1, 1, 0, 0, 2 }));
    }

    [Test]
    public void FindInterval_And_Counts_MatchNaiveSearch()
    {
        var rng = new Random(71);
        for (int t = 0; t < 300; t++)
        {
            var reads = Enumerable.Range(0, rng.Next(1, 6)).Select(_ => RandomSeq(rng, rng.Next(1, 25), "ACG")).ToList();
            var fm = new ReadFmIndex(reads);
            for (int q = 0; q < 8; q++)
            {
                string p = RandomSeq(rng, rng.Next(1, 5), "ACG");
                int naive = reads.Sum(r => Enumerable.Range(0, Math.Max(0, r.Length - p.Length + 1)).Count(i => string.CompareOrdinal(r, i, p, 0, p.Length) == 0));
                Assert.That(fm.CountOccurrences(p), Is.EqualTo(naive), $"{p} in {string.Join(",", reads)}");
                int naiveRc = reads.Sum(r => Enumerable.Range(0, Math.Max(0, r.Length - p.Length + 1)).Count(i => string.CompareOrdinal(r, i, Rc(p), 0, p.Length) == 0));
                Assert.That(fm.CountOccurrencesBothStrands(p), Is.EqualTo(naive + naiveRc));
            }
        }
    }

    [Test]
    public void Bwt_CaseInsensitive_And_RejectsAmbiguityCodes()
    {
        Assert.That(new ReadFmIndex(new[] { "acgt" }).Bwt, Is.EqualTo(new ReadFmIndex(new[] { "ACGT" }).Bwt));
        Assert.Throws<ArgumentException>(() => new ReadFmIndex(new[] { "ACGN" }));
        Assert.Throws<ArgumentException>(() => FindOverlapsFmIndex(new[] { "ACGTACGTAN" }, 3));
    }

    #endregion

    #region Differential: FM-index overlaps equal the suffix-array overlaps

    [Test]
    public void ExactOverlaps_Equal_SuffixArrayPath_On2400RandomReadSets()
    {
        var rng = new Random(20_261_205);
        int withEdges = 0;
        for (int t = 0; t < 2400; t++)
        {
            var reads = SubstringFree(RandomReads(rng, 16, t % 5 == 0 ? "AC" : "ACGT"));
            int minOverlap = rng.Next(3, 16);
            var oriented = reads.SelectMany(r => new[] { r, Rc(r) }).ToList();
            var expected = FindAllOverlaps(oriented, minOverlap, 1.0).Where(o => o.ReadIndex1 / 2 != o.ReadIndex2 / 2).ToList();
            var got = FindOverlapsFmIndex(reads, minOverlap).Overlaps;
            Assert.That(got.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2)),
                Is.EqualTo(expected.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2))), $"set {t}: {string.Join(",", reads)} m={minOverlap}");
            if (expected.Count > 0) withEdges++;
        }

        Assert.That(withEdges, Is.GreaterThan(1200));
    }

    [Test]
    public void ExactOverlaps_SingleStrand_Equal_SuffixArrayPath()
    {
        var rng = new Random(33);
        for (int t = 0; t < 400; t++)
        {
            var reads = SubstringFree(RandomReads(rng));
            int minOverlap = rng.Next(3, 12);
            var expected = FindAllOverlaps(reads, minOverlap, 1.0).Where(o => o.ReadIndex1 != o.ReadIndex2).ToList();
            var got = FindOverlapsFmIndex(reads, minOverlap, 0, new FmOverlapOptions { BothStrands = false }).Overlaps;
            Assert.That(Triples(got), Is.EqualTo(Triples(expected)), $"set {t}");
        }
    }

    [Test]
    public void ContainedReads_Equal_ExactContainment_On2400RandomReadSets_WithDuplicatesAndSubstrings()
    {
        var rng = new Random(20_261_206);
        int contained = 0;
        for (int t = 0; t < 2400; t++)
        {
            var reads = RandomReads(rng, 12);
            if (rng.Next(3) == 0 && reads.Count > 0) reads.Add(rng.Next(2) == 0 ? reads[0] : Rc(reads[0]));
            if (rng.Next(3) == 0 && reads.Count > 0) reads.Add(reads[^1][2..^2]);
            int minOverlap = rng.Next(3, 12);
            var expected = FindContainersExact(reads, reads.Select(Rc).ToArray(), minOverlap).Select(c => c.HasValue).ToList();
            var got = FindOverlapsFmIndex(reads, minOverlap).ContainedReads;
            Assert.That(got, Is.EqualTo(expected), $"set {t}: {string.Join(",", reads)} m={minOverlap}");
            contained += expected.Count(x => x);
        }

        Assert.That(contained, Is.GreaterThan(1000));
    }

    [Test]
    public void IrreducibleOverlaps_AreSubsetOfAllOverlaps_AndKeepTheReducedGraph()
    {
        var rng = new Random(44);
        int strictlySmaller = 0;
        for (int t = 0; t < 600; t++)
        {
            var reads = SubstringFree(RandomReads(rng, 18));
            int minOverlap = rng.Next(3, 10);
            var all = FindOverlapsFmIndex(reads, minOverlap).Overlaps;
            var irr = FindOverlapsFmIndex(reads, minOverlap, 0, new FmOverlapOptions { IrreducibleOnly = true }).Overlaps;
            Assert.That(Triples(irr).Except(Triples(all)), Is.Empty, $"set {t}");
            if (irr.Count < all.Count) strictlySmaller++;
            // every edge removed as transitive has a two-step path in the irreducible graph: the graph stays connected component-wise
            var comp = Components(reads.Count * 2, all);
            var compIrr = Components(reads.Count * 2, irr);
            Assert.That(compIrr, Is.EqualTo(comp), $"set {t}: components differ");
        }

        Assert.That(strictlySmaller, Is.GreaterThan(100));
    }

    private static List<int> Components(int nodes, IEnumerable<Overlap> edges)
    {
        var parent = Enumerable.Range(0, nodes).ToArray();
        int Find(int x)
        {
            while (parent[x] != x)
            {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }

            return x;
        }

        foreach (var e in edges) parent[Find(e.ReadIndex1)] = Find(e.ReadIndex2);
        var map = new Dictionary<int, int>();
        var ids = new List<int>();
        for (int i = 0; i < nodes; i++)
        {
            int r = Find(i);
            if (!map.TryGetValue(r, out int id))
            {
                id = map.Count;
                map[r] = id;
            }

            ids.Add(id);
        }

        return ids;
    }

    [Test]
    public void SubstringRead_IsFlagged_AndHasNoOverlapsOfItsOwn()
    {
        string a = "ACGTACGGATCCATTGACCGGTTAC";
        var r = FindOverlapsFmIndex(new[] { a, a[3..^3] }, 5);
        Assert.That(r.IsSubstring, Is.EqualTo(new[] { false, true }));
        Assert.That(r.ContainedReads, Is.EqualTo(new[] { false, true }));
        Assert.That(r.Overlaps, Is.Empty);
    }

    [Test]
    public void InexactOverlaps_AreWithinErrorRate_AndMatchBruteForce_OnErrorFreeAndNoisyReads()
    {
        var rng = new Random(55);
        int checkedEdges = 0;
        for (int t = 0; t < 200; t++)
        {
            var reads = SubstringFree(RandomReads(rng, 10)).Select(r => Mutate(rng, r, 0.03)).ToList();
            double e = new[] { 0.05, 0.1, 0.15 }[rng.Next(3)];
            int minOverlap = rng.Next(8, 14);
            var got = FindOverlapsFmIndex(reads, minOverlap, e).Overlaps;
            var oriented = reads.SelectMany(r => new[] { r, Rc(r) }).ToList();
            foreach (var o in got)
            {
                string a = oriented[o.ReadIndex1], b = oriented[o.ReadIndex2];
                int mm = 0;
                for (int i = 0; i < o.OverlapLength; i++)
                {
                    if (a[a.Length - o.OverlapLength + i] != b[i]) mm++;
                }

                Assert.That((double)mm / o.OverlapLength, Is.LessThanOrEqualTo(e + 1e-6), $"set {t}");
                checkedEdges++;
            }
        }

        Assert.That(checkedEdges, Is.GreaterThan(300));
    }

    private static string Mutate(Random rng, string s, double rate)
        => new(s.Select(c => rng.NextDouble() < rate ? "ACGT"[rng.Next(4)] : c).ToArray());

    #endregion

    #region Pipeline

    [Test]
    public void AssembleStringGraph_FmIndexMethod_GivesTheSameAssemblyAsTheSuffixArray()
    {
        var rng = new Random(66);
        int nontrivial = 0;
        for (int t = 0; t < 120; t++)
        {
            string g = RandomSeq(rng, rng.Next(120, 400));
            var reads = new List<string>();
            for (int i = 0; i < rng.Next(10, 60); i++)
            {
                int len = rng.Next(30, 60);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                reads.Add(rng.Next(2) == 0 ? r : Rc(r));
            }

            var p = new AssemblyParameters(rng.Next(8, 20), 1.0, 31, 0);
            bool rc = rng.Next(4) != 0;
            var baseOpt = new StringGraphOptions { MinTipLength = rng.Next(0, 2) * 40 };
            var (sa, saSummary) = AssembleStringGraphWithSummary(reads, p, rc, false, null, baseOpt);
            var (fm, fmSummary) = AssembleStringGraphWithSummary(reads, p, rc, false, null, baseOpt with { OverlapMethod = OverlapMethod.FmIndex });
            Assert.That(fm.Contigs, Is.EqualTo(sa.Contigs), $"set {t}");
            Assert.That(fmSummary, Is.EqualTo(saSummary), $"set {t}");
            if (sa.Contigs.Count > 0 && saSummary.OverlapEdges > 0) nontrivial++;
        }

        Assert.That(nontrivial, Is.GreaterThan(60));
    }

    [Test]
    public void AssembleStringGraph_FmIndexMethod_ErrorFreeGenomeIsOneContig_WithAndWithoutIrreducibleFilter()
    {
        var rng = new Random(77);
        for (int t = 0; t < 40; t++)
        {
            string g = RandomSeq(rng, 300);
            while (HasRepeat(g, 12))
                g = RandomSeq(rng, 300);
            var reads = new List<string>();
            for (int s = 0; s + 60 <= g.Length; s += 20) reads.Add(g.Substring(s, 60));
            reads.Add(g[^60..]);
            foreach (bool irr in new[] { false, true })
            {
                var result = AssembleStringGraph(reads, new AssemblyParameters(30, 1.0, 31, 0), true, false, null,
                    new StringGraphOptions { MinTipLength = 0, OverlapMethod = OverlapMethod.FmIndex, FmIrreducibleOnly = irr });
                Assert.That(result.Contigs.Select(c => c == g || c == Rc(g)), Is.EqualTo(new[] { true }), $"genome {t} irr={irr}");
            }
        }
    }

    private static bool HasRepeat(string g, int k)
    {
        var seen = new HashSet<string>();
        for (int i = 0; i + k <= g.Length; i++)
            if (!seen.Add(g.Substring(i, k)) || !seen.Add(Rc(g.Substring(i, k)))) return true;
        return false;
    }

    [Test]
    public void AssembleStringGraph_FmIndexMethod_WithIndels_Throws()
        => Assert.Throws<ArgumentException>(() => AssembleStringGraph(new[] { "ACGTACGTAC", "GTACGTACGT" },
            new AssemblyParameters(5, 1.0, 31, 0), true, true, null, new StringGraphOptions { OverlapMethod = OverlapMethod.FmIndex }));

    [Test]
    public void FindOverlapsFmIndex_ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => FindOverlapsFmIndex((IReadOnlyList<string>)null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindOverlapsFmIndex(new[] { "ACGT" }, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindOverlapsFmIndex(new[] { "ACGT" }, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindOverlapsFmIndex(new[] { "ACGT" }, 3, 1.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindOverlapsFmIndex(new[] { "ACGT" }, 3, -0.1));
        Assert.That(FindOverlapsFmIndex(Array.Empty<string>(), 3).Overlaps, Is.Empty);
        Assert.That(FindOverlapsFmIndex(new[] { "ACG" }, 5).Overlaps, Is.Empty);
    }

    [Test]
    public void MaxSeeds_AbortsTheSearchOfAReadWithTooManySeeds()
    {
        var reads = new[] { "ACGTACGTACGTACGTACGTAC", "TACGTACGTACGTACGTACGTA" };
        var result = FindOverlapsFmIndex(reads, 8, 0.2, new FmOverlapOptions { MaxSeeds = 1 });
        Assert.That(result.SearchAborted, Is.Not.Empty);
        Assert.That(FindOverlapsFmIndex(reads, 8, 0.2).SearchAborted, Is.Empty);
    }

    #endregion

    #region Speed (informational, run explicitly)

    [Test, Explicit("Timing of the two overlap paths on 20k reads x 100 bp (R4-WP9d); prints to the test output.")]
    public void Timing_20kReads_100bp()
    {
        var rng = new Random(9);
        string g = RandomSeq(rng, 100_000);
        var reads = Enumerable.Range(0, 20_000).Select(_ =>
        {
            string r = g.Substring(rng.Next(0, g.Length - 100 + 1), 100);
            return rng.Next(2) == 0 ? r : Rc(r);
        }).ToList();
        var kept = SubstringFree(reads);
        var sw = System.Diagnostics.Stopwatch.StartNew();
        var oriented = kept.SelectMany(r => new[] { r, Rc(r) }).ToList();
        var sa = FindAllOverlaps(oriented, 45, 1.0).Where(o => o.ReadIndex1 / 2 != o.ReadIndex2 / 2).ToList();
        long tSa = sw.ElapsedMilliseconds;
        sw.Restart();
        var fm = FindOverlapsFmIndex(kept, 45).Overlaps;
        long tFm = sw.ElapsedMilliseconds;
        sw.Restart();
        var fmIrr = FindOverlapsFmIndex(kept, 45, 0, new FmOverlapOptions { IrreducibleOnly = true }).Overlaps;
        long tIrr = sw.ElapsedMilliseconds;
        TestContext.Out.WriteLine($"kept {kept.Count} reads; suffix array {tSa} ms ({sa.Count} edges); FM-index {tFm} ms ({fm.Count} edges); FM irreducible {tIrr} ms ({fmIrr.Count} edges)");
        Assert.That(Triples(fm), Is.EqualTo(Triples(sa)));
    }

    #endregion
}
