// ASSEMBLY-STRINGGRAPH-001 — SGA visitors: SGGraphStatsVisitor, SGDuplicateVisitor, SGContainRemoveVisitor (R4-WP9d).
// Evidence: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md; TestSpec: tests/TestSpecs/ASSEMBLY-STRINGGRAPH-001.md
// Source: SGA src/StringGraph/SGVisitors.cpp (SGGraphStatsVisitor::visit, SGDuplicateVisitor, SGContainRemoveVisitor), src/Bigraph/Vertex.cpp (markDuplicateEdges), SGUtil.cpp (loadASQG).
// Oracle: tools/review/oracles/B10/sga_visitors_oracle.py (independent Python transcription).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_StringGraphVisitors_Tests
{
    private static IEnumerable<string> ResourceLines(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0) yield return line;
        }
    }

    private static StringGraphEdge Edge(JsonElement e) => new(e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32(), 0);

    private static long[] Fields(StringGraphStats s)
        => new long[] { s.Vertices, s.Edges, s.Islands, s.Tips, s.Monobranch, s.Dibranch, s.Simple, s.SumEdgeLength };

    [Test]
    public void Oracle_Stats_Duplicates_ContainedVertices_Match()
    {
        int cases = 0, withDuplicates = 0, withContained = 0;
        foreach (string line in ResourceLines("sga_visitors_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            int n = c.GetProperty("n").GetInt32();
            var edges = c.GetProperty("edges").EnumerateArray().Select(Edge).ToList();
            Assert.That(Fields(GetStringGraphStats(2 * n, edges)), Is.EqualTo(c.GetProperty("stats").EnumerateArray().Select(x => x.GetInt64()).ToArray()), $"stats {cases}");
            var dedup = RemoveDuplicateStringGraphEdges(edges);
            Assert.That(dedup.Select(e => (e.From, e.To, e.Overhang)),
                Is.EqualTo(c.GetProperty("dedup").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32()))), $"dedup {cases}");
            Assert.That(Fields(GetStringGraphStats(2 * n, dedup)), Is.EqualTo(c.GetProperty("dedupStats").EnumerateArray().Select(x => x.GetInt64()).ToArray()), $"dedup stats {cases}");
            var contained = c.GetProperty("contained").EnumerateArray().Select(x => x.GetBoolean()).ToList();
            var kept = RemoveContainedStringGraphVertices(edges, contained);
            Assert.That(kept.Select(e => (e.From, e.To, e.Overhang)),
                Is.EqualTo(c.GetProperty("afterContain").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32()))), $"contain {cases}");
            if (dedup.Count < edges.Count) withDuplicates++;
            if (kept.Count < edges.Count) withContained++;
            cases++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(cases, Is.GreaterThanOrEqualTo(400));
            Assert.That(withDuplicates, Is.GreaterThan(100));
            Assert.That(withContained, Is.GreaterThan(100));
        });
    }

    [Test]
    public void Stats_ToString_IsSgaPrintfLine_AndClassifiesVertices()
    {
        // read 0 -> read 1 -> read 2 (double-stranded): vertices 0 and 2 are tips, vertex 1 has one edge on both sides, vertex 3 is an island.
        var edges = new[]
        {
            new StringGraphEdge(0, 2, 5, 20), new StringGraphEdge(3, 1, 7, 20),
            new StringGraphEdge(2, 4, 6, 20), new StringGraphEdge(5, 3, 8, 20),
        };
        var s = GetStringGraphStats(8, edges);
        Assert.That(s.ToString(), Is.EqualTo("Vertices: 4 Edges: 4 Islands: 1 Tips: 2 Monobranch: 0 Dibranch: 0 Simple: 3"));
        Assert.That(s.SumEdgeLength, Is.EqualTo(26));
    }

    [Test]
    public void Duplicate_EdgesToTheSameVertex_KeepOnlyTheShortest_AndTheirTwins()
    {
        // vertex 0 sense side reaches vertex 1 twice: as read 1 forward (node 2, length 9) and reverse complement (node 3, length 4)
        var edges = new[]
        {
            new StringGraphEdge(0, 2, 9, 20), new StringGraphEdge(3, 1, 9, 20),
            new StringGraphEdge(0, 3, 4, 20), new StringGraphEdge(2, 1, 4, 20),
        };
        var kept = RemoveDuplicateStringGraphEdges(edges);
        Assert.That(kept.Select(e => (e.From, e.To)), Is.EqualTo(new[] { (0, 3), (2, 1) }));
    }

    [Test]
    public void Duplicate_WithoutDuplicates_ReturnsTheSameEdges()
    {
        var edges = new[] { new StringGraphEdge(0, 2, 5, 20), new StringGraphEdge(3, 1, 5, 20) };
        Assert.That(RemoveDuplicateStringGraphEdges(edges), Is.EqualTo(edges));
    }

    [Test]
    public void Pipeline_ReportsInputAndFinalStats_AndTheDefaultKeepsTheAssembly()
    {
        var rng = new Random(81);
        string g = new(Enumerable.Range(0, 260).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 50 <= g.Length; s += 15) reads.Add(g.Substring(s, 50));
        var p = new AssemblyParameters(25, 1.0, 31, 0);
        var (r1, s1) = AssembleStringGraphWithSummary(reads, p, true, false, null, new StringGraphOptions { MinTipLength = 0 });
        var (r2, s2) = AssembleStringGraphWithSummary(reads, p, true, false, null, new StringGraphOptions { MinTipLength = 0, RemoveDuplicateEdges = false });
        Assert.That(r1.Contigs, Is.EqualTo(r2.Contigs));
        Assert.That(s1.DuplicateEdges, Is.EqualTo(0));
        Assert.That(s1.InputStats, Is.Not.Null);
        Assert.That(s1.InputStats!.Value.Vertices, Is.EqualTo(reads.Count));
        Assert.That(s1.FinalStats!.Value.Vertices, Is.EqualTo(1));      // one unitig and its twin = one compacted vertex
        Assert.That(s1.FinalStats!.Value.Islands, Is.EqualTo(1));
        Assert.That(s2.DuplicateEdges, Is.EqualTo(0));
    }

    [Test]
    public void ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => GetStringGraphStats(2, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetStringGraphStats(3, Array.Empty<StringGraphEdge>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetStringGraphStats(2, new[] { new StringGraphEdge(0, 5, 1, 1) }));
        Assert.Throws<ArgumentNullException>(() => RemoveDuplicateStringGraphEdges(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => RemoveContainedStringGraphVertices(new[] { new StringGraphEdge(0, 6, 1, 1) }, new[] { false, false }));
        Assert.That(GetStringGraphStats(0, Array.Empty<StringGraphEdge>()).Vertices, Is.EqualTo(0));
        var single = GetStringGraphStats(3, new[] { new StringGraphEdge(0, 1, 4, 5), new StringGraphEdge(1, 2, 6, 5) }, doubleStranded: false);
        Assert.That(single.Vertices, Is.EqualTo(3));
        Assert.That(single.Tips, Is.EqualTo(2));
    }
}
