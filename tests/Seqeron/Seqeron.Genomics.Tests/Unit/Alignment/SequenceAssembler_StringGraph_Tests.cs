// ASSEMBLY-STRINGGRAPH-001 — Myers string-graph assembly (containment, transitive reduction, tips, bubbles, unitigs)
// Evidence: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-STRINGGRAPH-001.md
// Source: Myers (2005) Bioinformatics 21 Suppl 2:ii79; Simpson & Durbin (2012) Genome Res 22:549;
//         SGA src/StringGraph/SGVisitors.cpp (SGTransitiveReductionVisitor, SGTrimVisitor, SGSmoothingVisitor).
// Oracle: tools/review/oracles/B10/string_graph_oracle.py (independent Python port of the SGA transitive reduction).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_StringGraph_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
    private static string Canon(string s) => string.CompareOrdinal(Rc(s), s) < 0 ? Rc(s) : s;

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

    private static string RandomGenome(Random rng, int length, int uniqueK = 10)
    {
        while (true)
        {
            string g = new(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var ks = new HashSet<string>();
            bool unique = true;
            for (int i = 0; i + uniqueK <= g.Length && unique; i++)
                unique = ks.Add(g.Substring(i, uniqueK)) && ks.Add(Rc(g.Substring(i, uniqueK)));
            if (unique) return g;
        }
    }

    #region Transitive reduction (Myers Algorithm 1)

    [Test]
    public void TransitiveReduce_LongEdgeImpliedByPath_IsRemoved()
    {
        // A->B 5, B->C 5, A->C 10: 5 + 5 <= longest(A) = 10.
        var edges = new[] { new StringGraphEdge(0, 1, 5, 20), new StringGraphEdge(1, 2, 5, 20), new StringGraphEdge(0, 2, 10, 15) };
        var kept = TransitiveReduceStringGraph(edges, 3, fuzz: 0);
        Assert.That(kept.Select(e => (e.From, e.To)), Is.EqualTo(new[] { (0, 1), (1, 2) }));
    }

    [Test]
    public void TransitiveReduce_NonTransitiveEdge_IsKept()
    {
        // A->B 5, A->C 8, B->D 3, B->C 12 (node 3 = D): 5 + 12 > 8 and C is not the shortest edge of B.
        var edges = new[]
        {
            new StringGraphEdge(0, 1, 5, 20), new StringGraphEdge(0, 2, 8, 20),
            new StringGraphEdge(1, 3, 3, 20), new StringGraphEdge(1, 2, 12, 20),
        };
        Assert.That(TransitiveReduceStringGraph(edges, 4, fuzz: 0), Has.Count.EqualTo(4));
    }

    [Test]
    public void TransitiveReduce_FuzzAbsorbsAnOverhangMismatch()
    {
        // 5 + 5 = 10 but A->C is 8: kept without fuzz? stage 2 (C is the shortest edge of B) removes it anyway;
        // with B->D 2 first and B->C 5 second, the path sum 10 > 8 + 0 keeps it, fuzz 3 removes it.
        var edges = new[]
        {
            new StringGraphEdge(0, 1, 5, 20), new StringGraphEdge(0, 2, 8, 20),
            new StringGraphEdge(1, 3, 2, 20), new StringGraphEdge(1, 2, 5, 20),
        };
        Assert.Multiple(() =>
        {
            Assert.That(TransitiveReduceStringGraph(edges, 4, fuzz: 0).Select(e => (e.From, e.To)), Does.Contain((0, 2)));
            Assert.That(TransitiveReduceStringGraph(edges, 4, fuzz: 3).Select(e => (e.From, e.To)), Does.Not.Contain((0, 2)));
        });
    }

    [Test]
    public void TransitiveReduce_DoubleStranded_RemovesTheTwinEdgeToo()
    {
        // Reads 0,1,2 (nodes 0..5, twin = id ^ 1): 0->2, 2->4, 0->4 and twins 5->3, 3->1, 5->1.
        var edges = new[]
        {
            new StringGraphEdge(0, 2, 5, 20), new StringGraphEdge(2, 4, 5, 20), new StringGraphEdge(0, 4, 10, 15),
            new StringGraphEdge(5, 3, 5, 20), new StringGraphEdge(3, 1, 5, 20), new StringGraphEdge(5, 1, 10, 15),
        };
        var kept = TransitiveReduceStringGraph(edges, 6, fuzz: 0, doubleStranded: true);
        Assert.That(kept.Select(e => (e.From, e.To)), Is.EquivalentTo(new[] { (0, 2), (2, 4), (5, 3), (3, 1) }));
    }

    [Test]
    public void TransitiveReduce_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => TransitiveReduceStringGraph(null!, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => TransitiveReduceStringGraph(Array.Empty<StringGraphEdge>(), -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => TransitiveReduceStringGraph(Array.Empty<StringGraphEdge>(), 1, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => TransitiveReduceStringGraph(new[] { new StringGraphEdge(0, 5, 1, 1) }, 2));
        });
    }

    // 1200 random string graphs (half random bidirected graphs, half exact overlap graphs of genome reads on
    // both strands), fuzz 0/3/10: remaining edge set equals the independent Python port edge for edge.
    [Test]
    public void TransitiveReduce_MatchesPythonOracle_1200Cases()
    {
        int cases = 0;
        foreach (string line in ResourceLines("string_graph_tr_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            var edges = c.GetProperty("edges").EnumerateArray()
                .Select(e => new StringGraphEdge(e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32(), e[3].GetInt32())).ToList();
            var expected = c.GetProperty("keep").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32())).OrderBy(x => x).ToList();
            var got = TransitiveReduceStringGraph(edges, c.GetProperty("nodes").GetInt32(), c.GetProperty("fuzz").GetInt32(), c.GetProperty("ds").GetBoolean())
                .Select(e => (e.From, e.To)).OrderBy(x => x).ToList();
            Assert.That(got, Is.EqualTo(expected), $"case {cases}");
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(1000));
    }

    #endregion

    #region Pipeline

    // Error-free reads of both strands of a repeat-free genome: one contig = the genome (canonical strand).
    [Test]
    public void AssembleStringGraph_MatchesGenomeOracle_300Genomes()
    {
        int cases = 0;
        foreach (string line in ResourceLines("string_graph_genome_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            var reads = c.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList();
            var result = AssembleStringGraph(reads, new AssemblyParameters(c.GetProperty("min").GetInt32(), 1.0, 31, 1));
            Assert.That(result.Contigs, Is.EqualTo(new[] { c.GetProperty("contig").GetString() }), $"case {cases}");
            Assert.That(result.AssembledReads, Is.EqualTo(reads.Count));
            cases++;
        }

        Assert.That(cases, Is.EqualTo(300));
    }

    [Test]
    public void AssembleStringGraph_SingleStrand_ReconstructsGenomeFromForwardReads()
    {
        var rng = new Random(19_001);
        for (int t = 0; t < 100; t++)
        {
            string g = RandomGenome(rng, rng.Next(80, 200));
            int rl = rng.Next(30, 50);
            var reads = new List<string>();
            for (int p = 0; p + rl < g.Length; p += rng.Next(5, 15)) reads.Add(g.Substring(p, rl));
            reads.Add(g[^rl..]);
            var r = AssembleStringGraph(reads, new AssemblyParameters(15, 1.0, 31, 1), includeReverseComplement: false);
            Assert.That(r.Contigs, Is.EqualTo(new[] { g }));
        }
    }

    [Test]
    public void AssembleStringGraph_OppositeStrandReadsJoinOnlyWithReverseComplement()
    {
        string g = "ATGGCGTGCAAGTTCCGA";
        var reads = new[] { "ATGGCGTGCA", Rc(g.Substring(6, 12)) };
        var p = new AssemblyParameters(4, 1.0, 31, 1);
        Assert.Multiple(() =>
        {
            Assert.That(AssembleStringGraph(reads, p).Contigs, Is.EqualTo(new[] { Canon(g) }));
            Assert.That(AssembleStringGraph(reads, p, includeReverseComplement: false).Contigs, Has.Count.EqualTo(2));
        });
    }

    [Test]
    public void AssembleStringGraph_ContainedReadsAreRemovedAndPlaced()
    {
        string g = "ACGTTGCAACGGATTCCAGGTT";
        var reads = new[] { g[..15], g[7..], g.Substring(5, 8) };
        var (r, s) = AssembleStringGraphWithSummary(reads, new AssemblyParameters(6, 1.0, 31, 1), includeReverseComplement: false);
        Assert.Multiple(() =>
        {
            Assert.That(r.Contigs, Is.EqualTo(new[] { g }));
            Assert.That(s.ContainedReads, Is.EqualTo(1));
            Assert.That(r.AssembledReads, Is.EqualTo(3));
        });
    }

    [Test]
    public void AssembleStringGraph_TransitiveEdgesAreRemovedBeforeLayout()
    {
        var rng = new Random(19_002);
        string g = RandomGenome(rng, 160);
        var reads = new List<string>();
        for (int p = 0; p + 40 < g.Length; p += 5) reads.Add(g.Substring(p, 40));
        reads.Add(g[^40..]);
        var (r, s) = AssembleStringGraphWithSummary(reads, new AssemblyParameters(12, 1.0, 31, 1), includeReverseComplement: false);
        Assert.Multiple(() =>
        {
            Assert.That(s.OverlapEdges, Is.GreaterThan(s.EdgesAfterReduction));
            Assert.That(s.EdgesAfterReduction, Is.EqualTo(reads.Count - 1)); // a path
            Assert.That(r.Contigs, Is.EqualTo(new[] { g }));
        });
    }

    [Test]
    public void AssembleStringGraph_RepeatLongerThanReads_SplitsUnitigsAtTheBranch()
    {
        var rng = new Random(19_003);
        string rep = RandomGenome(rng, 60), x = RandomGenome(rng, 70), y = RandomGenome(rng, 70), z = RandomGenome(rng, 70);
        string g = x + rep + y + rep + z; // 60-base repeat, reads of 30: reads inside the repeat are ambiguous
        var reads = new List<string>();
        for (int p = 0; p + 30 < g.Length; p += 6) reads.Add(g.Substring(p, 30));
        reads.Add(g[^30..]);
        var r = AssembleStringGraph(reads, new AssemblyParameters(12, 1.0, 31, 1), includeReverseComplement: false);
        Assert.Multiple(() =>
        {
            Assert.That(r.Contigs.Count, Is.GreaterThan(1));
            Assert.That(r.Contigs.All(c => g.Contains(c)), Is.True, "every unitig occurs in the genome");
        });
    }

    [Test]
    public void AssembleStringGraph_SimpleBubble_IsCollapsedToTheBetterCoveredBranch()
    {
        var rng = new Random(19_004);
        string a = RandomGenome(rng, 200);
        string b = a[..100] + (a[100] == 'A' ? 'C' : 'A') + a[101..];
        var reads = new List<string>();
        for (int p = 0; p + 40 <= a.Length; p += 5) reads.Add(a.Substring(p, 40));
        for (int p = 65; p <= 100; p += 5) reads.Add(b.Substring(p, 40)); // the minor haplotype covers the SNP only
        reads.Add(a[^40..]);
        var p0 = new AssemblyParameters(20, 1.0, 31, 1);
        var off = AssembleStringGraphWithSummary(reads, p0, false, options: new StringGraphOptions { BubbleRounds = 0 });
        var on = AssembleStringGraphWithSummary(reads, p0, false);
        Assert.Multiple(() =>
        {
            Assert.That(off.Result.Contigs.Count, Is.GreaterThan(1));
            Assert.That(on.Summary.Bubbles, Is.EqualTo(1));
            Assert.That(on.Result.Contigs, Is.EqualTo(new[] { a }));
        });
    }

    [Test]
    public void AssembleStringGraph_DivergentBubble_IsKeptWhenAboveTheLimit()
    {
        var rng = new Random(19_004);
        string a = RandomGenome(rng, 200);
        string b = a[..100] + (a[100] == 'A' ? 'C' : 'A') + a[101..];
        var reads = new List<string>();
        for (int p = 0; p + 40 <= a.Length; p += 5) reads.Add(a.Substring(p, 40));
        for (int p = 65; p <= 100; p += 5) reads.Add(b.Substring(p, 40));
        reads.Add(a[^40..]);
        var strict = new StringGraphOptions { MaxBubbleDivergence = 0.0 };
        var r = AssembleStringGraphWithSummary(reads, new AssemblyParameters(20, 1.0, 31, 1), false, options: strict);
        Assert.That(r.Summary.Bubbles, Is.EqualTo(0));
    }

    [Test]
    public void AssembleStringGraph_ShortDeadEndTip_IsRemovedOnlyWhenRequested()
    {
        var rng = new Random(19_005);
        string g = RandomGenome(rng, 200);
        var reads = new List<string>();
        for (int p = 0; p + 40 <= g.Length; p += 8) reads.Add(g.Substring(p, 40));
        reads.Add(g[^40..]);
        reads.Add(g[88..116] + "TTTTTTTTTTTT"); // diverges after 28 shared bases: a dead-end tip
        var p0 = new AssemblyParameters(20, 1.0, 31, 1);
        var plain = AssembleStringGraphWithSummary(reads, p0, false);
        var trimmed = AssembleStringGraphWithSummary(reads, p0, false, options: new StringGraphOptions { MinTipLength = 60 });
        Assert.Multiple(() =>
        {
            Assert.That(plain.Result.Contigs.Count, Is.GreaterThan(1));
            Assert.That(trimmed.Summary.TipReads, Is.GreaterThanOrEqualTo(1));
            Assert.That(trimmed.Result.Contigs, Is.EqualTo(new[] { g }));
        });
    }

    [Test]
    public void AssembleStringGraph_GappedOverlaps_ReconstructGenomeWithAnIndelRead()
    {
        var rng = new Random(19_006);
        string g = RandomGenome(rng, 120);
        var reads = new List<string> { g[..50], g[30..80], g[60..] };
        var r = AssembleStringGraph(reads, new AssemblyParameters(20, 1.0, 31, 1), false, allowIndels: true);
        Assert.That(r.Contigs, Is.EqualTo(new[] { g }));
    }

    [Test]
    public void AssembleStringGraph_EmptyNullAndInvalid()
    {
        var p = new AssemblyParameters(5, 1.0, 31, 1);
        Assert.Multiple(() =>
        {
            Assert.That(AssembleStringGraph(Array.Empty<string>()).Contigs, Is.Empty);
            Assert.That(AssembleStringGraph(null!).TotalReads, Is.EqualTo(0));
            Assert.That(AssembleStringGraph(new[] { "ACGTACGTAC" }, p).Contigs, Is.EqualTo(new[] { "ACGTACGTAC" }));
            Assert.Throws<ArgumentException>(() => AssembleStringGraph(new string[] { "ACGT", null! }, p));
            Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(new[] { "ACGT" }, new AssemblyParameters(0, 1.0, 31, 1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(new[] { "ACGT" }, p, options: new StringGraphOptions { Fuzz = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(new[] { "ACGT" }, p, options: new StringGraphOptions { MaxBubbleDivergence = double.NaN }));
        });
    }

    #endregion
}
