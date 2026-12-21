using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R4-WP9d: MCP wrappers of the SGA FM-index overlap step, graph statistics and the new assemble_string_graph options.</summary>
[TestFixture]
public class FmIndexToolsTests
{
    private const string Genome = "ACGTTGCAAGGCTCAGTACCTTAGGCATCGATTACCGGATTCAGTCATCGA";

    private static string[] Reads() => Enumerable.Range(0, 5).Select(i => Genome.Substring(i * 7, 20)).ToArray();

    [Test]
    public void FindOverlapsFmIndex_EqualsFindAllOverlapsOnBothStrands()
    {
        var reads = Reads();
        var fm = AlignmentTools.FindOverlapsFmIndex(reads, 6);
        string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
        var oriented = reads.SelectMany(r => new[] { r, Rc(r) }).ToArray();
        var sa = AlignmentTools.FindAllOverlaps(oriented, 6, 1.0).Items.Where(o => o.ReadIndex1 / 2 != o.ReadIndex2 / 2).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(fm.Overlaps, Is.Not.Empty);
            Assert.That(fm.Overlaps.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)), Is.EqualTo(sa.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength))));
            Assert.That(fm.IsSubstring, Has.Length.EqualTo(5));
            Assert.That(fm.SearchAborted, Is.Empty);
        });
    }

    [Test]
    public void FindOverlapsFmIndex_IrreducibleOnly_KeepsAdjacentReadsOnly()
    {
        var reads = Reads();
        var all = AlignmentTools.FindOverlapsFmIndex(reads, 6, bothStrands: false);
        var irr = AlignmentTools.FindOverlapsFmIndex(reads, 6, irreducibleOnly: true, bothStrands: false);
        Assert.Multiple(() =>
        {
            Assert.That(all.Overlaps.Length, Is.GreaterThan(irr.Overlaps.Length));
            Assert.That(irr.Overlaps.Select(o => (o.ReadIndex1, o.ReadIndex2)), Is.EqualTo(new[] { (0, 1), (1, 2), (2, 3), (3, 4) }));
        });
    }

    [Test]
    public void FindOverlapsFmIndex_Inexact_FindsAnOverlapWithOneMismatch_AndInvalidInputsThrow()
    {
        var reads = new[] { "ACGTTGCAAGGCTCAGTACC", "CTCAGTACCTTAGGCATCGA" };
        reads[1] = reads[1].Remove(3, 1).Insert(3, "T");   // CTCTGTACC...: one mismatch inside the 9-base overlap
        Assert.That(AlignmentTools.FindOverlapsFmIndex(reads, 9, 0.0, bothStrands: false).Overlaps, Is.Empty);
        var r = AlignmentTools.FindOverlapsFmIndex(reads, 9, 0.12, bothStrands: false);
        Assert.That(r.Overlaps.Select(o => (o.ReadIndex1, o.ReadIndex2, o.OverlapLength)), Is.EqualTo(new[] { (0, 1, 9) }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FindOverlapsFmIndex(new[] { "ACGTN" }, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FindOverlapsFmIndex(reads, 1));
        Assert.That(AlignmentTools.FindOverlapsFmIndex(null!).Overlaps, Is.Empty);
    }

    [Test]
    public void StringGraphStats_ReportsSgaLine()
    {
        var edges = new[] { new StringGraphEdgeDto(0, 2, 5, 20), new StringGraphEdgeDto(3, 1, 7, 20) };
        var r = AlignmentTools.StringGraphStats(4, edges);
        Assert.Multiple(() =>
        {
            Assert.That(r.Vertices, Is.EqualTo(2));
            Assert.That(r.Edges, Is.EqualTo(2));
            Assert.That(r.Tips, Is.EqualTo(2));
            Assert.That(r.SumEdgeLength, Is.EqualTo(12));
            Assert.That(r.Summary, Is.EqualTo("Vertices: 2 Edges: 2 Islands: 0 Tips: 2 Monobranch: 0 Dibranch: 0 Simple: 2"));
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.StringGraphStats(2, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.StringGraphStats(3, Array.Empty<StringGraphEdgeDto>()));
    }

    [Test]
    public void AssembleStringGraph_FmIndexOption_GivesTheSameContigs_AndReportsStats()
    {
        var reads = Reads();
        var sa = AlignmentTools.AssembleStringGraph(reads, 6, 1.0, 1, minTipLength: 0, layout: "compact-unitig");
        var fm = AlignmentTools.AssembleStringGraph(reads, 6, 1.0, 1, minTipLength: 0, overlapMethod: "fm-index", layout: "compact-unitig");
        var fmIrr = AlignmentTools.AssembleStringGraph(reads, 6, 1.0, 1, minTipLength: 0, overlapMethod: "fm-index", fmIrreducibleOnly: true, layout: "compact-unitig");
        Assert.Multiple(() =>
        {
            Assert.That(fm.Contigs, Is.EqualTo(sa.Contigs));
            Assert.That(fm.OverlapEdges, Is.EqualTo(sa.OverlapEdges));
            Assert.That(fmIrr.Contigs, Is.EqualTo(sa.Contigs));
            Assert.That(sa.InputStats, Does.StartWith("Vertices: 5 "));
            Assert.That(sa.FinalStats, Does.StartWith("Vertices: 1 "));
            Assert.That(sa.DuplicateEdges, Is.EqualTo(0));
            Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(reads, 6, 1.0, 1, overlapMethod: "bwt"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleStringGraph(reads, 6, 1.0, 1, allowIndels: true, overlapMethod: "fm-index"));
        });
    }

    [Test]
    public void CleanStringGraph_ReportsStats_AndDuplicateOption()
    {
        var seqs = new[] { "AAAAACCCCC", "GGGGGTTTTT" };
        var edges = new[] { new StringGraphEdgeDto(0, 1, 5, 5) };
        var r = AlignmentTools.CleanStringGraph(seqs, edges, new[] { 1, 1 }, doubleStranded: false, minTipLength: 0);
        var r2 = AlignmentTools.CleanStringGraph(seqs, edges, new[] { 1, 1 }, doubleStranded: false, minTipLength: 0, removeDuplicateEdges: false);
        Assert.Multiple(() =>
        {
            Assert.That(r.DuplicateEdges, Is.EqualTo(0));
            Assert.That(r.InputStats, Is.EqualTo("Vertices: 2 Edges: 2 Islands: 0 Tips: 2 Monobranch: 0 Dibranch: 0 Simple: 2"));
            Assert.That(r2.Edges, Is.EqualTo(r.Edges));
        });
    }
}
