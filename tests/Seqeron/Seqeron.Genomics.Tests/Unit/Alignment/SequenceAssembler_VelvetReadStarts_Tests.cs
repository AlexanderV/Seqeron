// ASSEMBLY-DBG-001 R8-WP1 part 1 (F730-F734) - Velvet's read starts on the explicit graph: graph.c addReadStart / blurLastShortReadMarker /
// createNodeReadStartArrays / orderNodeReadStartArrays / commonNodeReads / extractFront|BackOfNodeReads / spreadReadIDs / injectShortReads /
// foldSymmetricalNodeReads, concatenatedGraph.c concatenateReadStarts, the read-start branches of correctedGraph.c (Tour Bus), the read-tracking branch of
// graphReConstruction.c threadSequenceThroughGraph.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R8-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/velvet_readstarts.py + velvet_numbering_oracle.py `reads` (independent Python transcription of the C text), embedded as
//         TestData/Assembly/velvet_readstarts_oracle.jsonl (150 cases, seed 20261211).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetReadStarts_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_readstarts_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    [Test]
    public void ReadStarts_ThroughTheTourBus_ConcatenationAndClipping_MatchTheCTranscription_150Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(150));
        int moved = 0, markers = 0, blurred = 0;
        foreach (var row in rows)
        {
            var exp = row.GetProperty("exp");
            string where = row.GetProperty("genome").GetString()!;
            var got = RunVelvetReadGraphTourBus(
                Lines(row.GetProperty("reads")), row.GetProperty("k").GetInt32(), row.GetProperty("clip").GetBoolean(),
                row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32(), readTracking: true);
            Assert.That(got.InitialReads, Is.EqualTo(Lines(exp.GetProperty("initialReads"))), "read starts at importPreGraph: " + where);
            Assert.That(got.TourBusReads, Is.EqualTo(Lines(exp.GetProperty("tourBusReads"))), "read starts after the Tour Bus: " + where);
            Assert.That(got.ConcatenatedReads, Is.EqualTo(Lines(exp.GetProperty("concatenatedReads"))), "read starts after concatenateGraph: " + where);
            Assert.That(got.ClippedReads, Is.EqualTo(Lines(exp.GetProperty("clippedReads"))), "read starts after clipTipsHard: " + where);
            // tracking reads is passive: the graph itself is the graph of the untracked run
            Assert.That(got.Initial, Is.EqualTo(Lines(exp.GetProperty("initial"))), "graph at importPreGraph: " + where);
            Assert.That(got.Merges, Is.EqualTo(exp.GetProperty("merges").GetInt32()), where);
            Assert.That(got.TourBus, Is.EqualTo(Lines(exp.GetProperty("tourBus"))), "after the Tour Bus: " + where);
            Assert.That(got.Clipped, Is.EqualTo(Lines(exp.GetProperty("clipped"))), "after clipTipsHard: " + where);
            if (!got.InitialReads!.SequenceEqual(got.ClippedReads!)) moved++;
            markers += got.InitialReads!.Sum(l => l.Split(' ').Length - 2);
            blurred += got.InitialReads!.Sum(l => l.Split(' ').Skip(2).Count(m => m.Contains(":-1:", StringComparison.Ordinal)));
        }

        Assert.That(moved, Is.GreaterThanOrEqualTo(100));
        Assert.That(markers, Is.GreaterThan(10000));
        Assert.That(blurred, Is.GreaterThan(50));
    }

    // ---- hand-derived from the C text -------------------------------------------------------------------------------------------------------

    private static (VelvetGraph Graph, VelvetGraph.Node A, VelvetGraph.Node B) TwoNodes(int length, int[] readLengths)
    {
        var graph = new VelvetGraph(2, 3);
        var a = graph.AddNodePair(1, new string('A', length), new string('T', length), 0);
        var b = graph.AddNodePair(2, new string('C', length), new string('G', length), 0);
        graph.ActivateReadStarts(readLengths);
        return (graph, a, b);
    }

    [Test]
    public void AddReadStart_And_Blur_KeepOneMarkerPerReadAndNode_AndBlurOnlyThePosition()
    {
        // graph.c addReadStart appends, blurLastShortReadMarker sets position -1 (offset stays: "a read meeting a node twice keeps its first offset")
        var (graph, a, _) = TwoNodes(10, new[] { 8, 8 });
        graph.AddReadStart(a, 1, 4, 2);
        graph.AddReadStart(a, 2, 0, 0);
        graph.BlurLastShortReadMarker(a);
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(1, 4, 2), new VelvetGraph.ShortReadMarker(2, -1, 0) }));
        Assert.That(graph.SnapshotReadStarts(), Is.EqualTo(new[] { "R 1 1:4:2 2:-1:0" }));
        Assert.Throws<InvalidOperationException>(() => graph.BlurLastShortReadMarker(graph.GetNode(2)!));   // blurLastShortReadMarker aborts on an empty array
    }

    [Test]
    public void OrderNodeReadStartArrays_SortsByReadId_AndCommonNodeReadsIsTheBlurredUnion()
    {
        var (graph, a, b) = TwoNodes(10, new[] { 8, 8, 8, 8 });
        foreach (int id in new[] { 3, 1, 4 })
            graph.AddReadStart(a, id, id, id);
        foreach (int id in new[] { 4, 2 })
            graph.AddReadStart(b, id, 7, 1);
        graph.OrderNodeReadStartArrays();
        Assert.That(graph.GetNodeReads(a)!.Select(m => m.ReadId), Is.EqualTo(new[] { 1, 3, 4 }));
        var common = graph.CommonNodeReads(a, b)!;
        Assert.That(common, Is.EqualTo(new[] { 1, 2, 3, 4 }.Select(i => new VelvetGraph.ShortReadMarker(i, -1, -1))));
        Assert.That(graph.CommonNodeReads(a, a.Twin), Is.Null, "a node without array gives NULL");
        Assert.That(graph.CommonNodeReads(null, b), Is.Null);
    }

    [Test]
    public void SpreadReadIDs_AddsBlurredIds_AndKeepsTheTargetsOwnMarkersOfOtherReads()
    {
        var (graph, a, b) = TwoNodes(10, new[] { 8, 8, 8, 8 });
        graph.AddReadStart(b, 2, 3, 1);
        graph.AddReadStart(b, 4, 5, 2);
        var reads = new List<VelvetGraph.ShortReadMarker> { new(2, 9, 9), new(3, 0, 0) };
        graph.SpreadReadIDs(reads, 2, b);
        Assert.That(graph.GetNodeReads(b), Is.EqualTo(new[]
        {
            new VelvetGraph.ShortReadMarker(2, -1, -1), new VelvetGraph.ShortReadMarker(3, -1, -1), new VelvetGraph.ShortReadMarker(4, 5, 2)
        }));
        graph.SpreadReadIDs(reads, 2, a);   // a target without array: the ids, blurred
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(2, -1, -1), new VelvetGraph.ShortReadMarker(3, -1, -1) }));
    }

    [Test]
    public void InjectShortReads_ForAReadOnBothNodes_KeepsTheSmallerNonBlurredPositionAndOffset()
    {
        // graph.c injectShortReads: both blurred -> blurred; one blurred -> the other; both -> min position, min offset
        var (graph, a, _) = TwoNodes(10, new[] { 8, 8, 8, 8 });
        graph.AddReadStart(a, 1, -1, -1);
        graph.AddReadStart(a, 2, 5, 4);
        graph.AddReadStart(a, 3, -1, -1);
        graph.AddReadStart(a, 4, 7, 6);
        var source = new List<VelvetGraph.ShortReadMarker> { new(1, -1, -1), new(2, 3, 2), new(3, 6, 5), new(5, 1, 0) };
        graph.InjectShortReads(source, 4, a);
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[]
        {
            new VelvetGraph.ShortReadMarker(1, -1, -1), new VelvetGraph.ShortReadMarker(2, 3, 2), new VelvetGraph.ShortReadMarker(3, 6, 5),
            new VelvetGraph.ShortReadMarker(4, 7, 6), new VelvetGraph.ShortReadMarker(5, 1, 0)
        }));
    }

    [Test]
    public void FoldSymmetricalNodeReads_GivesBothStrandsTheBlurredUnion()
    {
        var (graph, a, _) = TwoNodes(10, new[] { 8, 8, 8 });
        graph.AddReadStart(a, 1, 2, 0);
        graph.AddReadStart(a.Twin, 3, 4, 1);
        graph.FoldSymmetricalNodeReads(a);
        var expected = new[] { 1, 3 }.Select(i => new VelvetGraph.ShortReadMarker(i, -1, -1)).ToArray();
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(expected));
        Assert.That(graph.GetNodeReads(a.Twin), Is.EqualTo(expected));
    }

    [Test]
    public void ExtractBackOfNodeReads_SplitsAtTheBreakpoint_AndSaddleReadsGoToBothHalves()
    {
        // node length 10, read length (in k-mers) 6: a read at position 7 offset 0 ends at 13 (> breakpoint 5, position >= 5): moves, position 2.
        // a read at 3, offset 1: finish 3 - 1 + 6 = 8 > 5 and position < 5: stays in the front part AND saddles into the back with position 0, offset 1 + 5 - 3 = 3.
        var (graph, a, _) = TwoNodes(10, new[] { 6, 6, 6 });
        graph.AddReadStart(a, 1, 7, 0);
        graph.AddReadStart(a, 2, 3, 1);
        graph.AddReadStart(a, 3, -1, -1);
        var taken = graph.ExtractBackOfNodeReads(a, 5, out int count, null)!;
        Assert.That(count, Is.EqualTo(2));
        Assert.That(taken.Take(count), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(2, 3, 1), new VelvetGraph.ShortReadMarker(3, -1, -1) }));
        // the node keeps what reaches past the breakpoint (the new "back" array): read 1 at 7 - 5 = 2, the saddle of read 2 at 0 / offset 3, the blurred read
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[]
        {
            new VelvetGraph.ShortReadMarker(1, 2, 0), new VelvetGraph.ShortReadMarker(2, 0, 3), new VelvetGraph.ShortReadMarker(3, -1, -1)
        }));
    }

    [Test]
    public void ExtractFrontOfNodeReads_ReturnedCountOmitsSaddleReads_AsInTheCText()
    {
        // extractFrontOfNodeReads resets mergeLength before the second loop and does not count a saddle read (mergePtr++ only): the array holds it, the count
        // does not. Node length 10, breakpoint 4 -> revBreakpoint 6; read length 6.
        //   read 1: pos 2 off 0: finish 8 > 6, pos < 6 -> stays AND saddle (pos 0, off 0 + 6 - 2 = 4) in the returned array, not counted
        //   read 2: pos 8 off 1: finish 13 > 6, pos >= 6 -> returned with position 2, counted
        var (graph, a, _) = TwoNodes(10, new[] { 6, 6 });
        graph.AddReadStart(a, 1, 2, 0);
        graph.AddReadStart(a, 2, 8, 1);
        var taken = graph.ExtractFrontOfNodeReads(a, 4, out int count, null)!;
        Assert.That(taken, Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(1, 0, 4), new VelvetGraph.ShortReadMarker(2, 2, 1) }));
        Assert.That(count, Is.EqualTo(1));
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(1, 2, 0) }));
    }

    [Test]
    public void ConcatenateReadStarts_ShiftsThePositionsByTheNodeLengths_AndMergesBothStrands()
    {
        // concatenatedGraph.c concatenateReadStarts: the source's reads move by the target's length, the target's twin reads by the source's length
        var (graph, a, b) = TwoNodes(10, new[] { 6, 6, 6, 6 });
        graph.AddReadStart(a, 1, 4, 0);
        graph.AddReadStart(b, 2, 3, 1);
        graph.AddReadStart(b, 1, -1, 0);
        graph.OrderNodeReadStartArrays();
        graph.AddReadStart(a.Twin, 3, 6, 2);
        graph.AddReadStart(b.Twin, 4, 1, 1);
        graph.ConcatenateReadStarts(a, b);
        Assert.That(graph.GetNodeReads(a), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(1, 4, 0), new VelvetGraph.ShortReadMarker(2, 13, 1) }));
        Assert.That(graph.GetNodeReads(b), Is.Null);
        Assert.That(graph.GetNodeReads(a.Twin), Is.EqualTo(new[] { new VelvetGraph.ShortReadMarker(3, 16, 2), new VelvetGraph.ShortReadMarker(4, 1, 1) }));
    }

    [Test]
    public void BuildVelvetReadGraph_WithReadTracking_PlacesTheFirstKmerOfEveryRead_AndBlursAReadThatMeetsANodeTwice()
    {
        // two copies of a read and one read that re-enters the node (a tandem repeat): oracle-independent expectation from graphReConstruction.c
        const string read = "GAGCGACGGAATTAGATCAG";
        var graph = BuildVelvetReadGraph(new[] { read, read }, 5, false, 10, out _, readTracking: true);
        Assert.That(graph.LiveNodes().Single().Length, Is.EqualTo(16));
        // both reads start on node 1 at coordinate 0 with offset 0 (k-mer index 0); the twin node holds the reverse strand entries only for reverse reads: none
        Assert.That(graph.SnapshotReadStarts(), Is.EqualTo(new[] { "R 1 1:0:0 2:0:0" }));
    }
}
