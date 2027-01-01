using System.Reflection;
using System.Text.Json;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>A22b-5 / A22b-6 (B10 P31): clear argument errors instead of internal exceptions; documented required lists.</summary>
[TestFixture]
public class Audit22bToolTests
{
    [Test]
    public void BadInputs_AreArgumentExceptions()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits("MKVLAAGGHW", []));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AlignProteinToWindow("MK", "ACGTACGTACGT", -1));
        });
    }

    [TestCase("show_coords")]
    [TestCase("show_aligns")]
    public void DocumentedRequiredList_MatchesTheCodeSchema(string tool)
    {
        var method = typeof(ChromosomeTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == tool);
        var schema = McpServerTool.Create(method).ProtocolTool.InputSchema;

        var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory);
        while (dir is not null && !Directory.Exists(Path.Combine(dir.FullName, "docs", "mcp"))) dir = dir.Parent;
        using var doc = JsonDocument.Parse(File.ReadAllText(Path.Combine(dir!.FullName, "docs", "mcp", "tools", "chromosome", tool + ".mcp.json")));

        static string[] Required(JsonElement s) => s.TryGetProperty("required", out var r) ? r.EnumerateArray().Select(x => x.GetString()!).Order().ToArray() : [];
        Assert.That(Required(doc.RootElement.GetProperty("inputSchema")), Is.EqualTo(Required(schema)));
    }
}
