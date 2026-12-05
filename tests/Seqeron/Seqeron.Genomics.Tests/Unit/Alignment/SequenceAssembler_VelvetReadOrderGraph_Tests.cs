// ASSEMBLY-DBG-001 R7-WP2 part 1 (F710-F714) - Velvet's node numbering by read order: velveth roadmaps, preGraphConstruction.c, concatenatedPreGraph.c,
// preGraph.c (renumberPreNodes_pg), graphReConstruction.c (importPreGraph threading) feeding the explicit Tour Bus.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R7-WP2 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/velvet_numbering_oracle.py (independent Python transcription of the C text), embedded as
//         TestData/Assembly/velvet_readorder_oracle.jsonl (150 cases, seed 20261210).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetReadOrderGraph_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_readorder_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    private static VelvetReadGraphRun Run(JsonElement row) =>
        RunVelvetReadGraphTourBus(
            Lines(row.GetProperty("reads")), row.GetProperty("k").GetInt32(), row.GetProperty("clip").GetBoolean(),
            row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());

    [Test]
    public void ReadOrderGraph_NodesArcOrderCoverageAndTourBus_MatchTheCTranscription_150Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(150));
        int merged = 0, tightened = 0;
        foreach (var row in rows)
        {
            var exp = row.GetProperty("exp");
            var got = Run(row);
            string where = row.GetProperty("genome").GetString()!;
            Assert.That(got.PreNodeCounts, Is.EqualTo(exp.GetProperty("preNodes").EnumerateArray().Select(v => v.GetInt32())), "pre-node counts: " + where);
            Assert.That(got.Initial, Is.EqualTo(Lines(exp.GetProperty("initial"))), "graph at importPreGraph (ids, descriptors, coverage, arc lists in order): " + where);
            Assert.That(got.Merges, Is.EqualTo(exp.GetProperty("merges").GetInt32()), where);
            Assert.That(got.TourBus, Is.EqualTo(Lines(exp.GetProperty("tourBus"))), "after the Tour Bus: " + where);
            Assert.That(got.Concatenated, Is.EqualTo(Lines(exp.GetProperty("concatenated"))), "after concatenateGraph: " + where);
            Assert.That(got.Clipped, Is.EqualTo(Lines(exp.GetProperty("clipped"))), "after clipTipsHard: " + where);
            Assert.That(got.Kmers, Is.EqualTo(Lines(exp.GetProperty("kmers"))), "exported k-mers: " + where);
            var expStats = exp.GetProperty("stats").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32());
            Assert.That(got.Stats.Where(p => p.Key != "identity_swap").ToDictionary(p => p.Key, p => p.Value),
                Is.EqualTo(expStats.Where(p => !p.Key.StartsWith("identity_swap", StringComparison.Ordinal)).ToDictionary(p => p.Key, p => p.Value)), "operation counts: " + where);
            if (got.Merges > 0) merged++;
            var preNodes = exp.GetProperty("preNodes").EnumerateArray().Select(v => v.GetInt32()).ToList();
            if (preNodes[0] != preNodes[1] || preNodes[1] != preNodes[2]) tightened++;
        }

        Assert.That(merged, Is.GreaterThanOrEqualTo(60));
        Assert.That(tightened, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void ReadOrderGraph_PreNodesAreNumberedInReadOrder_AndALoneReadHasNoNodeForItsUnreferencedTail()
    {
        // preGraphConstruction.c createPreNodes: a pre-node is made only up to an annotation or an insertion marker, so the k-mers seen once at the end of
        // a read have no node; velvetg of a single read has 0 nodes.
        const string read = "GAGCGACGGAATTAGATCAG";
        var lone = BuildVelvetReadGraph(new[] { read }, 5, false, 10, out var kmers);
        Assert.That(lone.LiveNodes().Count(), Is.EqualTo(0));
        Assert.That(kmers, Is.Empty);

        // two identical reads: the second one references the first completely (markers at 0 and at the end): one node, coverage 2 per k-mer.
        var twin = BuildVelvetReadGraph(new[] { read, read }, 5, false, 10, out _);
        var node = twin.LiveNodes().Single();
        Assert.That(node.Length, Is.EqualTo(read.Length - 5 + 1));
        Assert.That(node.Coverage, Is.EqualTo(2L * (read.Length - 5 + 1)));
        Assert.That(node.Descriptor, Is.EqualTo(read[4..]));       // descriptor = last nucleotide of every k-mer
    }

    [Test]
    public void ReadOrderGraph_OppositeStrandRead_GetsTheNodeIdOfTheFirstRead()
    {
        // The k-mer table is canonical; the id and the strand of a pair come from the first read that carried the k-mers.
        const string genome = "CCGTAATGCCTTTCCCTAACAGAG";   // no k-mer equals the reverse complement of another (oracle: 1 node)
        string reverse = new string(genome.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var forwardFirst = BuildVelvetReadGraph(new[] { genome, reverse }, 7, false, 14, out _).LiveNodes().Single();
        var reverseFirst = BuildVelvetReadGraph(new[] { reverse, genome }, 7, false, 14, out _).LiveNodes().Single();
        Assert.That(forwardFirst.Descriptor, Is.EqualTo("TGCCTTTCCCTAACAGAG"));
        Assert.That(reverseFirst.Descriptor, Is.EqualTo("TAGGGAAAGGCATTACGG"));
        Assert.That(forwardFirst.Coverage, Is.EqualTo(36));
    }
}
