using System.Reflection;
using System.Text.Json;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary><c>evaluate_assembly_metaquast</c>, <c>nucmer_align_assemblies.includeAnchors</c> and the GFF of <c>evaluate_assembly_reference</c> (R33a).</summary>
[TestFixture]
public class MetaQuastAndNucmerAnchorToolsTests
{
    private static string Seq(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void EvaluateAssemblyMetaQuast_ForwardsToTheLibrary()
    {
        string g1 = Seq(1, 4000), g2 = Seq(2, 4000);
        var references = new[] { new MetaReference("g1", [new("chr", g1)]), new MetaReference("g2", [new("chr", g2)]) };
        var assembly = new[] { new NamedSequence("chimera", g1[500..2000] + g2[1000..2500]) };

        var r = ChromosomeTools.EvaluateAssemblyMetaQuast(references, assembly);
        var supplied = ChromosomeTools.EvaluateAssemblyMetaQuast(references, assembly,
            [new("g1_chr", "chimera", 501, 2000, 1, 1500, 100), new("g2_chr", "chimera", 1001, 2500, 1501, 3000, 100)], minContig: 5000);

        Assert.Multiple(() =>
        {
            Assert.That(r.Combined.InterspeciesTranslocations, Is.EqualTo(1));
            Assert.That(r.PerReference.Select(p => p.ContigIds.Count), Is.EqualTo(new[] { 1, 1 }));
            Assert.That(r.InterspeciesTranslocationsByPair[0][1], Is.EqualTo(1));
            Assert.That(supplied.NotAlignedContigIds, Is.EqualTo(new[] { "chimera" }), "minContig is forwarded");
        });
    }

    [Test]
    public void NucmerAlignAssemblies_IncludeAnchors_ReturnsTheLibraryAnchors()
    {
        string reference = Seq(3, 600);
        var a1 = new[] { new NamedSequence("r", reference) };
        var a2 = new[] { new NamedSequence("q", reference[100..400]) };

        var without = ChromosomeTools.NucmerAlignAssemblies(a1, a2);
        var with = ChromosomeTools.NucmerAlignAssemblies(a1, a2, includeAnchors: true);
        var sam = ChromosomeTools.NucmerAlignAssemblies(a1, a2, includeAnchors: true, samFormat: "short");

        Assert.Multiple(() =>
        {
            Assert.That(without.Anchors, Is.Null);
            Assert.That(with.Anchors, Is.EqualTo(new[] { new SourceGa.NucmerAnchor("r", "q", 101, 1, 300, false) }));
            Assert.That(sam.Anchors, Is.EqualTo(with.Anchors));
            Assert.That(with.Items, Has.Count.EqualTo(without.Items.Count));
        });
    }

    [Test]
    public void EvaluateAssemblyReference_SerializesTheMisassemblyGff()
    {
        string reference = Seq(4, 6000);
        var report = ChromosomeTools.EvaluateAssemblyReference(
            [new("r", reference)], [new("c", reference[..1000] + reference[3500..4500])], circularReference: false);
        string json = System.Text.Json.JsonSerializer.Serialize(report, new System.Text.Json.JsonSerializerOptions(System.Text.Json.JsonSerializerDefaults.Web));
        string gff = System.Text.Json.JsonDocument.Parse(json).RootElement.GetProperty("misassembliesGff").GetString()!;
        Assert.That(gff, Does.StartWith("c\tQUAST\tpossible_assembly_error\t1000\t1001\t.\t.\t.\tName=Extensive misassembly;type=relocation"));
    }

    [TestCase("evaluate_assembly_metaquast")]
    [TestCase("nucmer_align_assemblies")]
    public void ToolDoc_MatchesAdvertisedSchema(string tool)
    {
        var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory);
        while (dir is not null && !File.Exists(Path.Combine(dir.FullName, "Seqeron.sln")))
            dir = dir.Parent;
        using var doc = JsonDocument.Parse(File.ReadAllText(
            Path.Combine(dir!.FullName, "docs", "mcp", "tools", "chromosome", tool + ".mcp.json")));

        var method = typeof(ChromosomeTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == tool);
        var advertised = McpServerTool.Create(method, target: null, new McpServerToolCreateOptions { Name = tool }).ProtocolTool.InputSchema;

        Assert.Multiple(() =>
        {
            Assert.That(doc.RootElement.GetProperty("inputSchema").GetProperty("properties").EnumerateObject().Select(p => p.Name),
                Is.EqualTo(advertised.GetProperty("properties").EnumerateObject().Select(p => p.Name)));
            Assert.That(doc.RootElement.GetProperty("description").GetString(),
                Is.EqualTo(method.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()!.Description));
        });
    }
}
