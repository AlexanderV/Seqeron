using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>F6104-F6106 through the MCP tools: abyss_pe xtip / simpleGraphMaxCost, abyss_simple_graph maxCost, sga_overlap_asqg targetReads.</summary>
[TestFixture]
public class AssemblyOptionsF6104ToolsTests
{
    [Test]
    public void Binding_SgaOverlapTargetReads_ReachesTheCore()
    {
        // sga index t.fa; sga overlap -m 4 -f t.fa r.fa (apt sga 0.10.15): the query r0 overlaps the target t0 by 5 bases.
        var result = AlignmentTools.SgaOverlapAsqg(["ACGGTCATTG"], minOverlap: 4, inputName: "r.fa", targetReads: ["cattgACCAG"]);
        Assert.That(result.Asqg, Is.EqualTo("HT\tVN:i:1\tER:f:0\tOL:i:4\tIN:Z:r.fa\tCN:i:1\tTE:i:0\nVT\tr0\tACGGTCATTG\tSS:i:0\nED\tr0 t0 5 9 10 0 4 10 0 0\n"));
        Assert.That(result.EdgeCount, Is.EqualTo(1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaOverlapAsqg(["ACGT"], targetReads: ["ACGN"]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaOverlapAsqg(["ACGT"], targetIds: ["a"]));
    }

    [Test]
    public void Binding_MaxCostAndXTip_AreValidatedAndReachTheCore()
    {
        const string graph = "0 100 500\t;\t;\n";
        Assert.DoesNotThrow(() => AlignmentTools.AbyssSimpleGraph(graph, "", 21, maxCost: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AbyssSimpleGraph(graph, "", 21, maxCost: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AbyssPe(["ACGT"], ["ACGT"], 25, simpleGraphMaxCost: 4294967296L));
    }
}
