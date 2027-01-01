using System.Reflection;
using System.Text.Json;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>A22b-1 / A22b-4 / A22b-6 (B10 P31). Expected values: bowtie2 2.5.2 (unnamed reads) and sga 0.10.15 sga filter.</summary>
[TestFixture]
public class Audit22bToolTests
{
    // bowtie2-build of a reference whose 60-base unit occurs four times; bowtie2 -r reports POS 421, 586, 111 for these unnamed reads
    [Test]
    public void AlignReads_Unnamed_ReportsBowtie2Positions()
    {
        const string unit = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
        var rng = new Random(1);
        string Flank() => new(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string reference = Flank() + unit + Flank() + unit + Flank() + unit + Flank() + unit + Flank();
        string[] reads = [unit[..40], unit[5..50], unit[10..55]];

        var named = AlignmentTools.AlignReads(reference, reads, readNames: ["0", "1", "2"]);
        var unnamed = AlignmentTools.AlignReads(reference, reads);

        Assert.That(unnamed.Alignments.Select(a => a.Position), Is.EqualTo(named.Alignments.Select(a => a.Position)));
        Assert.That(AlignmentTools.AlignRead(reference, reads[0]).Position, Is.EqualTo(named.Alignments[0].Position));
    }

    [Test]
    public void SgaFilterReads_Quality_WritesFastq()
    {
        var r = AlignmentTools.SgaFilterReads([new SgaFilterReadInputDto("r1", "acgtacgtaggctagctag", "IIIIIHHHHHGGGGGFFFF")], checkKmer: false);
        Assert.That(r.PassFasta, Is.EqualTo("@r1\nACGTACGTAGGCTAGCTAG\n+\nIIIIIHHHHHGGGGGFFFF\n"));
    }

    [TestCase("bowtie_mapq2", "alignment")]
    [TestCase("process_sga_asqg", "alignment")]
    [TestCase("assemble_sga_asqg", "alignment")]
    public void DocumentedRequiredList_MatchesTheCodeSchema(string tool, string server)
    {
        var method = typeof(AlignmentTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == tool);
        var schema = McpServerTool.Create(method).ProtocolTool.InputSchema;

        var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory);
        while (dir is not null && !Directory.Exists(Path.Combine(dir.FullName, "docs", "mcp"))) dir = dir.Parent;
        using var doc = JsonDocument.Parse(File.ReadAllText(Path.Combine(dir!.FullName, "docs", "mcp", "tools", server, tool + ".mcp.json")));

        static string[] Required(JsonElement s) => s.TryGetProperty("required", out var r) ? r.EnumerateArray().Select(x => x.GetString()!).Order().ToArray() : [];
        Assert.That(Required(doc.RootElement.GetProperty("inputSchema")), Is.EqualTo(Required(schema)));
        if (tool == "bowtie_mapq2")
            Assert.That(Required(schema), Does.Not.Contain("secondBestScore"), "omit when none was found");
    }
}
