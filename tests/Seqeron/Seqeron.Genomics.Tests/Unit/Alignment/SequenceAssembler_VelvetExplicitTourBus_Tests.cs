// ASSEMBLY-DBG-001 R4-WP8b (A21-29 remainder) - Velvet's explicit node / arc Tour Bus (correctedGraph.c on graph.c / passageMarker.c / concatenatedGraph.c).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP8b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 (dzerbino/velvet) src/correctedGraph.c (correctGraph, tourBus*, comparePaths, extractSequence, compareSequences, mapSlowOntoFast,
//         cleanUpRedundancy, remapNodeOntoNeighbour, remapBackOfNodeOntoNeighbour, remapEmptyPathOntoMiddlePath, foldSymmetricalNode, transferNodeData,
//         concatenateNodesAndVaccinate, concatenateTodoLists, clipTipsHard), graph.c, passageMarker.c, concatenatedGraph.c.
// Oracle: tools/review/oracles/B10/tourbus_explicit_oracle.py (independent Python transcription of the C text on node / arc / marker objects), embedded as
//         TestData/Assembly/tourbus_explicit_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetExplicitTourBus_Tests
{
    private static List<JsonElement> Rows(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static ExplicitTourBusRun Run(JsonElement row) =>
        RunExplicitTourBus(
            row.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList(),
            row.GetProperty("k").GetInt32(),
            row.GetProperty("clip").GetBoolean(),
            row.GetProperty("maxLen").GetInt32(),
            row.GetProperty("div").GetDouble(),
            row.GetProperty("gaps").GetInt32());

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    [Test]
    public void ExplicitTourBus_NodesArcsMergesAndKmers_MatchTheCTranscription_300Cases()
    {
        var rows = Rows("tourbus_explicit_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        var operations = new Dictionary<string, int>();
        foreach (var row in rows)
        {
            var exp = row.GetProperty("exp");
            var got = Run(row);
            string where = row.GetProperty("genome").GetString()!;
            Assert.That(got.Merges, Is.EqualTo(exp.GetProperty("merges").GetInt32()), where);
            Assert.That(got.Trace.Where(t => t.StartsWith("merge", StringComparison.Ordinal)), Is.EqualTo(Lines(exp.GetProperty("trace"))), "merge order (fast / slow path node ids): " + where);
            Assert.That(got.TourBus, Is.EqualTo(Lines(exp.GetProperty("tourBus"))), "graph after the Tour Bus: " + where);
            Assert.That(got.Concatenated, Is.EqualTo(Lines(exp.GetProperty("concatenated"))), "graph after concatenateGraph: " + where);
            Assert.That(got.Clipped, Is.EqualTo(Lines(exp.GetProperty("clipped"))), "graph after clipTipsHard: " + where);
            Assert.That(got.Kmers.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(exp.GetProperty("kmers").EnumerateArray().Select(v => v.GetString()!)), "k-mers: " + where);
            var expStats = exp.GetProperty("stats").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32());
            Assert.That(got.Stats.Where(p => p.Key != "identity_swap").ToDictionary(p => p.Key, p => p.Value),
                Is.EqualTo(expStats.Where(p => !p.Key.StartsWith("identity_swap", StringComparison.Ordinal)).ToDictionary(p => p.Key, p => p.Value)), "operation counts: " + where);
            foreach (var key in got.Stats.Keys)
                operations[key] = operations.GetValueOrDefault(key) + 1;
        }

        // the corpus reaches every explicit-graph operation of the port
        Assert.That(operations["back_slow_to_fast"], Is.GreaterThanOrEqualTo(100));
        Assert.That(operations["back_fast_to_slow"], Is.GreaterThanOrEqualTo(100));
        Assert.That(operations["fold"], Is.GreaterThanOrEqualTo(50));
        Assert.That(operations["empty_path_simple"], Is.GreaterThanOrEqualTo(20));
        Assert.That(operations["empty_path_devious"], Is.GreaterThanOrEqualTo(1));
        Assert.That(operations["equal_length_remap"], Is.GreaterThanOrEqualTo(100));
        Assert.That(operations["ticket_merge_common"], Is.GreaterThanOrEqualTo(100));
        Assert.That(operations["ticket_merge_active"], Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void SplitNodeDescriptor_SourceKeepsTheBack_TargetTakesTheFront_AndTheTwinsFollow()
    {
        // graph.c splitNodeDescriptor: source.length = offset; target gets the first (length - offset) nucleotides of the forward descriptor and
        // the twin descriptor from index offset; the source keeps the last offset nucleotides, its twin the first offset.
        var graph = new VelvetGraph(2, 3);
        var source = graph.AddNodePair(1, "ACGTAC", "GTACGT", 12);
        var target = graph.AddNodePair(2, "", "", 0);
        VelvetGraph.SplitNodeDescriptor(source, target, 4);
        Assert.That((source.Descriptor, source.Twin.Descriptor), Is.EqualTo(("GTAC", "GTAC")));
        Assert.That((target.Descriptor, target.Twin.Descriptor), Is.EqualTo(("AC", "GT")));

        var other = graph.AddNodePair(2, "", "", 0);
        var slow = graph.AddNodePair(2, "ACGTAC", "GTACGT", 0);
        VelvetGraph.SplitNodeDescriptor(slow, null, 2);          // slow-to-fast: the front is discarded
        Assert.That((slow.Descriptor, slow.Twin.Descriptor, other.Length), Is.EqualTo(("AC", "GT", 0)));
    }

    [Test]
    public void CreateArc_Hairpin_HasMultiplicityTwoAndIsItsOwnTwin_AnalogousArcDoublesAForwardReference()
    {
        var graph = new VelvetGraph(2, 3);
        var a = graph.AddNodePair(1, "A", "T", 1);
        var b = graph.AddNodePair(2, "C", "G", 1);
        var hairpin = graph.CreateArc(a, a.Twin);                  // graph.c createArc: hairpin case adds the second count
        Assert.That((hairpin.Multiplicity, hairpin.Twin == hairpin, a.ArcCount, a.Twin.ArcCount), Is.EqualTo((2L, true, 1, 0)));

        var forward = graph.CreateArc(a, b);
        graph.CreateArc(a, b);                                     // an existing arc: +1 on the arc and its twin
        Assert.That((forward.Multiplicity, forward.Twin.Multiplicity, forward.Twin.Destination.Id), Is.EqualTo((2L, 2L, -1)));

        var analogous = new VelvetGraph(2, 3);
        var x = analogous.AddNodePair(1, "A", "T", 1);
        var y = analogous.AddNodePair(2, "C", "G", 1);
        analogous.CreateAnalogousArc(x, x.Twin, forward);          // createAnalogousArc: a hairpin from an ordinary reference doubles it
        Assert.That(x.FirstArc!.Multiplicity, Is.EqualTo(4));
        analogous.CreateAnalogousArc(y, y.Twin, hairpin);          // from a hairpin reference: unchanged
        Assert.That(y.FirstArc!.Multiplicity, Is.EqualTo(2));
    }

    [Test]
    public void ConcatenateGraph_ChainOfSimpleNodes_AppendsDescriptorsAndSumsCoverage()
    {
        // concatenatedGraph.c concatenateStringOfNodes: forward descriptors append, the twin descriptors prepend, the coverage adds, the arc of the last node is kept.
        var graph = new VelvetGraph(3, 3);
        var n1 = graph.AddNodePair(1, "AC", "GT", 4);
        var n2 = graph.AddNodePair(2, "GG", "CC", 6);
        var n3 = graph.AddNodePair(3, "TA", "TA", 10);
        graph.CreateArcWithMultiplicity(n1, n2, 3);
        graph.CreateArcWithMultiplicity(n2, n3, 3);
        graph.ConcatenateGraph();
        Assert.That(graph.GetNode(2), Is.Null);
        Assert.That(graph.GetNode(3), Is.Null);
        Assert.That(graph.Snapshot(), Is.EqualTo(new[] { "N 1 6 ACGGTA TACCGT 20" }));
    }

    private static readonly string[] BubbleReads = BuildBubbleReads();

    private static string[] BuildBubbleReads()
    {
        const string genome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
        var variant = genome.ToCharArray();
        variant[30] = 'A';
        var reads = new List<string>();
        for (int copy = 0; copy < 3; copy++)
        {
            for (int start = 0; start + 24 <= genome.Length; start += 3)
                reads.Add(genome.Substring(start, 24));
        }

        string v = new(variant);
        for (int start = 0; start + 24 <= v.Length; start += 3)
            reads.Add(v.Substring(start, 24));
        return reads.ToArray();
    }

    private static AssemblyResult Assemble(bool explicitTourBus, double divergence, int gaps = 3) =>
        AssembleDeBruijn(BubbleReads, new AssemblyParameters(KmerSize: 7, MinContigLength: 1), true, clipTips: false, 0, 0, false,
            true, 100, divergence, gaps, false, explicitTourBus);

    [Test]
    public void ExplicitTourBus_ComparesTheBranchesAlone_WhileTheUnitigModelAlsoCountedTheJoinNode()
    {
        // correctedGraph.c extractSequence stops before the terminal marker, i.e. the join node is not part of the compared sequences:
        // two branches of 7 descriptor characters with one mismatch have LCS 6, divergence 1 - 6/7 = 0.1429.
        Assert.That(Assemble(true, 0.15).Contigs, Has.Count.EqualTo(1), "0.1429 <= 0.15: merged");
        Assert.That(Assemble(true, 0.14).Contigs, Has.Count.GreaterThan(1), "0.1429 > 0.14: the bubble stays");
        Assert.That(Assemble(false, 0.14).Contigs, Has.Count.EqualTo(1), "the unitig model compared 7 + 24 characters (divergence 1/31) and merged it");
    }

    [Test]
    public void ExplicitTourBus_Pipeline_KeepsTheInputKmers_IsStrandClosed_AndDiffersFromTheUnitigModel()
    {
        var rows = Rows("tourbus_explicit_oracle.jsonl");
        int differs = 0;
        foreach (var row in rows)
        {
            var reads = row.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList();
            int k = row.GetProperty("k").GetInt32();
            bool clip = row.GetProperty("clip").GetBoolean();
            int maxLen = row.GetProperty("maxLen").GetInt32();
            double div = row.GetProperty("div").GetDouble();
            int gaps = row.GetProperty("gaps").GetInt32();
            var p = new AssemblyParameters(KmerSize: k, MinContigLength: 1);
            var viaExplicit = AssembleDeBruijn(reads, p, true, clip, 0, 0, false, true, maxLen, div, gaps, false, true);
            var viaUnitig = AssembleDeBruijn(reads, p, true, clip, 0, 0, false, true, maxLen, div, gaps, false, false);
            var none = AssembleDeBruijn(reads, p, true, false, 0, 0, false, false, maxLen, div, gaps, false, false);   // every k-mer of the reads, before any cleaning
            var inputKmers = none.Contigs.SelectMany(c => Enumerable.Range(0, Math.Max(0, c.Length - k + 1)).Select(i => c.Substring(i, k))).ToHashSet();
            foreach (string contig in viaExplicit.Contigs)
            {
                for (int i = 0; i + k <= contig.Length; i++)
                    Assert.That(inputKmers.Contains(contig.Substring(i, k)) || inputKmers.Contains(RevComp(contig.Substring(i, k))), Is.True,
                        "a merged graph holds only k-mers of the unmerged graph (or their reverse complements): " + row.GetProperty("genome").GetString());
            }

            if (!viaExplicit.Contigs.OrderBy(x => x, StringComparer.Ordinal).SequenceEqual(viaUnitig.Contigs.OrderBy(x => x, StringComparer.Ordinal)))
                differs++;
        }

        Assert.That(differs, Is.GreaterThanOrEqualTo(100), "the explicit port differs from the unitig model on the corpus (see Evidence)");
    }

    private static string RevComp(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    [Test]
    public void CorrectGraphLocally_Statuses_MatchTheCTranscription_160Cases()
    {
        // locallyCorrectedGraph.c correctGraphLocally on a marked area (status 1, random subset / order / unique nodes): clipTipsVeryHardLocally + the local Tour Bus.
        var rows = Rows("tourbus_local_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(160));
        int bubbleCases = 0, tipCases = 0;
        foreach (var row in rows)
        {
            var (statuses, snapshot) = RunExplicitLocalCorrection(
                row.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList(),
                row.GetProperty("k").GetInt32(), row.GetProperty("clip").GetBoolean(), row.GetProperty("start").GetInt32(),
                row.GetProperty("marked").EnumerateArray().Select(x => x.GetInt32()).ToList(),
                row.GetProperty("unique").EnumerateArray().Select(x => x.GetInt32()).ToList(),
                row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());
            var exp = row.GetProperty("exp");
            Assert.That(statuses.Select(x => $"{x.Id}:{x.Status}"),
                Is.EqualTo(exp.GetProperty("statuses").EnumerateArray().Select(e => $"{e[0].GetInt32()}:{e[1].GetInt32()}")), row.GetProperty("genome").GetString());
            Assert.That(snapshot, Is.EqualTo(Lines(exp.GetProperty("snapshot"))), "the local correction never changes the graph");
            if (exp.GetProperty("bubbles").GetInt32() > 0) bubbleCases++;
            if (exp.GetProperty("tips").GetInt32() > 0) tipCases++;
        }

        Assert.That(bubbleCases, Is.GreaterThanOrEqualTo(50));
        Assert.That(tipCases, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void CorrectGraphLocally_HandCase_TipAndSlowBranchAreHandicapped_NothingElse()
    {
        // S -> A -> D and S -> B -> D (A: multiplicity 5, B: 2; descriptors of 10 characters, B differs from A in one), a dead-end E after A.
        // S and D are unique. Hand derivation from locallyCorrectedGraph.c: E is a dead end of the marked area -> handicapNode (10); S and D are unique, A and B have
        // successors and predecessors in the area. Tour Bus from S: arc times 10/5 = 2 (A), 10/2 = 5 (B), D reached through A at 4; B -> D (5 + 5 = 10 > 4) calls
        // comparePaths_local(D, B): the branches A and B (the join node is not compared) have LCS 9 of 10, divergence 0.1 <= 0.2 -> cleanUpRedundancy_local handicaps B.
        var graph = new VelvetGraph(5, 3);
        var s = graph.AddNodePair(1, "ACGTACGTAC", "GTACGTACGT", 10);
        var a = graph.AddNodePair(2, "TTTTTTTTTT", "AAAAAAAAAA", 10);
        var b = graph.AddNodePair(3, "TTTTTATTTT", "AAAATAAAAA", 4);
        var d = graph.AddNodePair(4, "GGGGGGGGGG", "CCCCCCCCCC", 10);
        var e = graph.AddNodePair(5, "CAC", "GTG", 1);
        graph.CreateArcWithMultiplicity(s, a, 5);
        graph.CreateArcWithMultiplicity(s, b, 2);
        graph.CreateArcWithMultiplicity(a, d, 5);
        graph.CreateArcWithMultiplicity(b, d, 2);
        graph.CreateArcWithMultiplicity(a, e, 1);
        s.Unique = d.Unique = true;
        var marked = new List<VelvetGraph.Node> { s, a, b, d, e };
        foreach (var node in marked) node.Status = 1;

        new VelvetLocalCorrection(graph).CorrectGraphLocally(s, marked);

        Assert.That(marked.Select(n => n.Status), Is.EqualTo(new[] { 1, 1, 10, 1, 10 }), "S, A, D stay marked; B (slow branch) and E (tip) are handicapped");
        Assert.That(marked.Select(n => n.Twin.Status), Is.All.EqualTo(0));
    }
}
