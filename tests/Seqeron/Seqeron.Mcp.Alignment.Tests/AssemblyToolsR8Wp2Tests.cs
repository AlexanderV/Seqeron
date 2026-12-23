using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R8-WP2: MCP surface of the filtered-mate pair (align_read_pair, F740) and of Bigraph::simplify (process_sga_asqg / process_sga_string_graph, F744).</summary>
[TestFixture]
public class AssemblyToolsR8Wp2Tests
{
    [Test]
    public void AlignReadPair_OneMateAllN_ReportsTheOtherMateUnpaired()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 2000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var r = AlignmentTools.AlignReadPair(reference, reference.Substring(300, 60), new string('N', 40), "q/1", "q/2");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Kind, Is.EqualTo("unpaired"));
            Assert.That(r.Mate1!.Position, Is.EqualTo(300));
            Assert.That(r.Mate2, Is.Null);
        });
        Assert.That(AlignmentTools.AlignReadPair(reference, new string('N', 40), new string('N', 40), "q/1", "q/2").Aligned, Is.False);
    }

    [Test]
    public void ProcessSgaAsqg_Simplify_DelegatesAndMergesTheChain()
    {
        string g = "ACGTTGCAAGGCTTACCGATAGCGCATTAGGCCTAATCGGATCCAGTCAGGTTCAAGCTA";
        string asqg = $"HT\tVN:i:1\tER:f:0\tOL:i:5\tTE:i:0\nVT\tA\t{g[0..30]}\nVT\tB\t{g[10..40]}\nVT\tC\t{g[25..55]}\nED\tA B 10 29 30 0 19 30 0 0\nED\tB C 15 29 30 0 14 30 0 0\n";
        var plain = AlignmentTools.ProcessSgaAsqg(asqg, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false);
        var dto = AlignmentTools.ProcessSgaAsqg(asqg, exactMode: false, simplify: true, smoothingRounds: 0, fullAssemble: false);
        var core = SequenceAssembler.ProcessSgaAsqg(asqg, exactMode: false, simplify: true, smoothingRounds: 0, fullAssemble: false);
        Assert.Multiple(() =>
        {
            Assert.That(plain.Graph.Vertices, Has.Length.EqualTo(3));
            Assert.That(dto.Graph.Vertices, Has.Length.EqualTo(1));
            Assert.That(dto.Graph.Vertices[0].Sequence, Is.EqualTo(g[0..55]));
            Assert.That(dto.Graph.Vertices[0].Coverage, Is.EqualTo(3));
            Assert.That(dto.Asqg, Is.EqualTo(core.Asqg));
        });
    }

    [Test]
    public void ProcessSgaAsqg_SmoothingRounds_ImpliesSimplifyAndReportsBubbleCounts()
    {
        string g = "ACGTTGCAAGGCTTACCGATAGCGCATTAGGCCTAATCGGATCCAGTCAGGTTCAAGCTA";
        string asqg = $"HT\tVN:i:1\tER:f:0\tOL:i:5\tTE:i:0\nVT\tA\t{g[0..30]}\nVT\tB\t{g[10..40]}\nVT\tC\t{g[25..55]}\nED\tA B 10 29 30 0 19 30 0 0\nED\tB C 15 29 30 0 14 30 0 0\n";
        var dto = AlignmentTools.ProcessSgaAsqg(asqg, exactMode: false, smoothingRounds: 3, fullAssemble: false);
        var core = SequenceAssembler.ProcessSgaAsqg(asqg, exactMode: false, smoothingRounds: 3, fullAssemble: false);
        Assert.Multiple(() =>
        {
            Assert.That(dto.Graph.Vertices, Has.Length.EqualTo(1));
            Assert.That(dto.Graph.Vertices[0].Sequence, Is.EqualTo(g[0..55]));
            Assert.That((dto.Graph.SimpleBubblesRemoved, dto.Graph.ComplexBubblesRemoved), Is.EqualTo((0, 0)));
            Assert.That(dto.Asqg, Is.EqualTo(core.Asqg));
        });
    }
}
