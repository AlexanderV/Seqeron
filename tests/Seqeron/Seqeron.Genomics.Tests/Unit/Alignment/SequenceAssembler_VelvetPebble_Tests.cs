// ASSEMBLY-DBG-001 R9-WP1 (F760-F769) - Velvet 1.2.10 Pebble on the explicit node graph (shortReadPairs.c, scaffold.c): per-node read-start arrays, the connection splay
// trees and lists built once per round, the incremental scaffold (recenterNode, recenterLocalScaffold, absorbExtensionInScaffold), adjustShortReads, gap markers,
// renumberNodes, dubious reads, -cov_cutoff / -exp_cov auto, the run2.c order of stages, exportLongNodeSequences.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R9-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/velvet_pebble_oracle.py + pebble_ext_oracle.py `faithful` (independent Python transcription of the C text), embedded as
//         TestData/Assembly/velvet_pebble_faithful_oracle.jsonl (240 cases, seed 20261301; the earlier sequence-model result is stored beside the faithful one).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetPebble_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_pebble_faithful_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static double? Num(JsonElement e) => e.ValueKind == JsonValueKind.Null ? null : e.GetDouble();

    private static List<PebbleLibrary> Libraries(JsonElement row) =>
        row.GetProperty("libs").EnumerateArray().Select(l => new PebbleLibrary(
            l.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList(),
            Num(l.GetProperty("ins")), Num(l.GetProperty("sd")),
            l.TryGetProperty("mate", out var m) && m.GetBoolean(),
            l.TryGetProperty("orient", out var o) && o.GetString() == "SS" ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse)).ToList();

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    private static IReadOnlyList<string> RunFaithful(JsonElement row) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), Num(row.GetProperty("expCov")),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0, row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(),
            row.GetProperty("clean").GetBoolean(), row.GetProperty("cutoff").GetDouble(), row.GetProperty("local").GetBoolean(), velvetGraph: true,
            autoCoverageCutoff: row.GetProperty("auto").GetBoolean());

    private static IReadOnlyList<string> RunEarlier(JsonElement row) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), Num(row.GetProperty("expCov")),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0, row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(),
            false, 0, row.GetProperty("local").GetBoolean(), velvetGraph: false);

    [Test]
    public void FaithfulPebble_ContigsMatchTheCTranscription_AllCases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int withGap = 0, cleaned = 0, withCutoff = 0, auto = 0, estimated = 0;
        for (int i = 0; i < rows.Count; i++)
        {
            var got = RunFaithful(rows[i]);
            var want = Lines(rows[i].GetProperty("exp"));
            Assert.That(got, Is.EqualTo(want), $"row {i}");
            if (want.Any(c => c.Contains('N'))) withGap++;
            if (rows[i].GetProperty("clean").GetBoolean()) cleaned++;
            if (rows[i].GetProperty("cutoff").GetDouble() > 0) withCutoff++;
            if (rows[i].GetProperty("auto").GetBoolean()) auto++;
            if (rows[i].GetProperty("libs").EnumerateArray().Any(l => l.GetProperty("ins").ValueKind == JsonValueKind.Null)) estimated++;
        }

        Assert.That(withGap, Is.GreaterThanOrEqualTo(20));
        Assert.That(cleaned, Is.GreaterThanOrEqualTo(50));
        Assert.That(withCutoff, Is.GreaterThanOrEqualTo(50));
        Assert.That(auto, Is.GreaterThanOrEqualTo(10));
        Assert.That(estimated, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void EarlierSequenceModel_StaysAvailable_AndMatchesItsOracle_OnTheSameCases()
    {
        var rows = Rows().Where(r => r.GetProperty("old").ValueKind != JsonValueKind.Null).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        for (int i = 0; i < rows.Count; i++)
            Assert.That(RunEarlier(rows[i]), Is.EqualTo(Lines(rows[i].GetProperty("old"))), $"row {i}");
    }

    [Test]
    public void FaithfulAndEarlierModel_DifferOnManyCases_WhichIsWhyTheOracleComparisonExists()
    {
        var rows = Rows().Where(r => r.GetProperty("old").ValueKind != JsonValueKind.Null).ToList();
        int differ = rows.Count(r => !Lines(r.GetProperty("exp")).SequenceEqual(Lines(r.GetProperty("old"))));
        Assert.That(differ, Is.GreaterThanOrEqualTo(50), "the faithful node-graph model must change the contigs of a large share of the cases");
        Assert.That(differ, Is.LessThan(rows.Count), "and agree on others");
    }
}


/// <summary>Hand-computed checks of the graph operations the node-graph Pebble relies on (graph.c: appendGap, appendNodeGaps, sortGapMarkers, renumberNodes; concatenatedGraph.c).</summary>
[TestFixture]
public class SequenceAssembler_VelvetPebbleGraph_Tests
{
    private static VelvetGraph Graph(params (int Id, string Forward, string Twin)[] nodes)
    {
        var g = new VelvetGraph(nodes.Max(n => n.Id), 5);
        foreach (var (id, f, t) in nodes)
            g.AddNodePair(id, f, t, 10);
        g.ActivateGapMarkers();
        return g;
    }

    [Test]
    public void AppendGap_OnThePositiveNode_PutsTheMarkerAtTheOldLength_AndPadsBothDescriptorsWithAdenine()
    {
        var g = Graph((1, "ACGT", "CGTT"));
        var node = g.GetNode(1)!;
        g.AppendGap(node, 3);
        var gap = g.GetGap(node)!;
        Assert.That((gap.Position, gap.Length), Is.EqualTo((4L, 3L)));
        Assert.That(node.Descriptor, Is.EqualTo("ACGTAAA"));
        Assert.That(node.Twin.Descriptor, Is.EqualTo("AAACGTT"));
        Assert.That(node.Length, Is.EqualTo(7));
    }

    [Test]
    public void AppendGap_OnTheTwin_ShiftsTheExistingGapsAndPutsTheNewOneAtZero()
    {
        var g = Graph((1, "ACGT", "CGTT"));
        var node = g.GetNode(1)!;
        g.AppendGap(node, 3);               // gap at 4, length 3
        g.AppendGap(node.Twin, 2);          // twin side: the old gap moves by 2, the new one sits at 0
        var gaps = new List<(long, long)>();
        for (var m = g.GetGap(node); m != null; m = m.Next)
            gaps.Add((m.Position, m.Length));
        Assert.That(gaps, Is.EqualTo(new[] { (0L, 2L), (6L, 3L) }));
        Assert.That(node.Length, Is.EqualTo(9));
    }

    // node 1: 4 positions, node 2: 6 positions plus a gap (6, 2) = 8 positions; the four sign combinations of graph.c appendNodeGaps
    [TestCase(1, 1, 10L)]    // destination > 0, source > 0: the gap moves behind the destination (6 + 4)
    [TestCase(1, -1, 4L)]    // destination > 0, source < 0: mirrored inside the joined node (8 + 4 - 6 - 2)
    [TestCase(-1, 1, 0L)]    // destination < 0, source > 0: the source gap mirrors inside the source (8 - 6 - 2)
    [TestCase(-1, -1, 6L)]   // destination < 0, source < 0: the source gap keeps its position
    public void AppendNodeGaps_MovesTheGapsOfTheSource_AndEmptiesIt(int destinationSign, int sourceSign, long expectedPosition)
    {
        var g = Graph((1, "ACGT", "CGTT"), (2, "GGGGGG", "CCCCCC"));
        g.AppendGap(g.GetNode(2)!, 2);
        var destination = destinationSign > 0 ? g.GetNode(1)! : g.GetNode(1)!.Twin;
        var source = sourceSign > 0 ? g.GetNode(2)! : g.GetNode(2)!.Twin;
        g.AppendNodeGaps(destination, source);
        var m = g.GetGap(g.GetNode(1)!)!;
        Assert.That((m.Position, m.Length), Is.EqualTo((expectedPosition, 2L)));
        Assert.That(g.GetGap(g.GetNode(2)!), Is.Null);
    }

    [Test]
    public void SortGapMarkers_OrdersEveryListByPosition()
    {
        var g = Graph((1, "ACGTACGT", "ACGTACGT"));
        var node = g.GetNode(1)!;
        g.AppendGap(node, 1);
        g.AppendGap(node.Twin, 1);
        g.AppendGap(node, 1);              // list head insertion: positions are now in a mixed order
        g.SortGapMarkers();
        var positions = new List<long>();
        for (var m = g.GetGap(node); m != null; m = m.Next)
            positions.Add(m.Position);
        Assert.That(positions, Is.Ordered);
        Assert.That(positions, Has.Count.EqualTo(3));
    }

    [Test]
    public void RenumberNodes_ClosesTheHolesInOrder_AndMovesReadStartsAndGaps()
    {
        var g = Graph((1, "AAAA", "TTTT"), (2, "CCCC", "GGGG"), (3, "GGGG", "CCCC"), (4, "TTTT", "AAAA"));
        g.ActivateReadStarts(new[] { 10, 10 });
        g.AddReadStart(g.GetNode(4)!, 2, 3, 1);
        g.AddReadStart(g.GetNode(-4)!, 1, 0, 2);
        g.AppendGap(g.GetNode(4)!, 2);
        g.DestroyNode(g.GetNode(2)!);
        g.DestroyNode(g.GetNode(3)!);
        g.RenumberNodes();
        Assert.That(g.NodeCount, Is.EqualTo(2));
        var moved = g.GetNode(2)!;
        Assert.That(moved.Id, Is.EqualTo(2));
        Assert.That(moved.Twin.Id, Is.EqualTo(-2));
        Assert.That(g.GetNodeReads(moved), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(2, 3, 1) }));
        Assert.That(g.GetNodeReads(moved.Twin), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(1, 0, 2) }));
        Assert.That(g.GetGap(moved)!.Position, Is.EqualTo(4));
        Assert.That(g.LiveNodes().Select(n => n.Id), Is.EqualTo(new[] { 1, 2 }));
    }

    [Test]
    public void ConcatenateGraph_WithRenumber_ShrinksNodeCount_AndKeepsUniqueFlagsOfTheChain()
    {
        var g = Graph((1, "AAAAC", "GTTTT"), (2, "GGGGA", "TCCCC"), (3, "CCCCT", "AGGGG"));
        var a = g.GetNode(1)!;
        var b = g.GetNode(2)!;
        g.CreateArc(a, b);
        b.Unique = b.Twin.Unique = true;
        g.ConcatenateGraph(true);
        Assert.That(g.NodeCount, Is.EqualTo(2));
        Assert.That(g.GetNode(1)!.Length, Is.EqualTo(10));
        Assert.That(g.GetNode(1)!.Unique, Is.True);
    }
}
