using System.Text.Json;
using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>
/// IO-FAIDX-001 tools over the real MCP protocol (stdio): the served input schema and every documented example of
/// <c>docs/mcp/tools/parsers/fasta_{build_index,fetch_region}.mcp.json</c>, run against a workspace that holds the
/// documented <c>ref.fa</c>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
[TestFixture]
public class IndexedFastaToolProtocolTests
{
    private static readonly string[] ToolNames = ["fasta_build_index", "fasta_fetch_region"];

    private DirectoryInfo _directory = null!;
    private McpClient _client = null!;

    [OneTimeSetUp]
    public async Task StartServer()
    {
        _directory = Directory.CreateTempSubdirectory("faidx-mcp-stdio-");
        File.WriteAllText(Path.Combine(_directory.FullName, "ref.fa"), IndexedFastaToolTests.Fasta);
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        _client = await McpClient.CreateAsync(
            new StdioClientTransport(new StdioClientTransportOptions
            {
                Name = "Seqeron.Mcp.Parsers",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Parsers.dll")],
                EnvironmentVariables = new Dictionary<string, string?> { ["SEQERON_WORKSPACE_ROOT"] = _directory.FullName },
            }),
            cancellationToken: timeout.Token);
    }

    [OneTimeTearDown]
    public async Task StopServer()
    {
        if (_client is not null)
            await _client.DisposeAsync();
        _directory.Delete(recursive: true);
    }

    [Test]
    public async Task ServedSchemasAndDocumentedExamples_Agree()
    {
        var tools = await _client.ListToolsAsync();
        foreach (string name in ToolNames) // build first: the fetch examples then find the index
        {
            using var doc = JsonDocument.Parse(File.ReadAllText(Path.Combine(DocsDirectory(), name + ".mcp.json")));
            JsonElement served = tools.Single(t => t.Name == name).ProtocolTool.InputSchema;
            JsonElement documented = doc.RootElement.GetProperty("inputSchema");
            Assert.That(served.GetProperty("properties").EnumerateObject().Select(p => p.Name),
                Is.EquivalentTo(documented.GetProperty("properties").EnumerateObject().Select(p => p.Name)), name);
            Assert.That(served.GetProperty("required").EnumerateArray().Select(e => e.GetString()),
                Is.EquivalentTo(documented.GetProperty("required").EnumerateArray().Select(e => e.GetString())), name);

            foreach (JsonElement example in doc.RootElement.GetProperty("examples").EnumerateArray())
            {
                CallToolResult result = await CallAsync(name, example.GetProperty("input"));
                string text = result.Content.OfType<TextContentBlock>().First().Text;
                Assert.That(result.IsError, Is.Not.True, text);
                using var output = JsonDocument.Parse(text);
                Assert.That(JsonElement.DeepEquals(output.RootElement, example.GetProperty("output")), Is.True, $"{name}: {text}");
            }
        }
    }

    [Test]
    public async Task InputErrors_ReachTheClientWithTheirMessage()
    {
        CallToolResult result = await CallAsync("fasta_fetch_region",
            JsonSerializer.SerializeToElement(new { fastaHandle = "../ref.fa", region = "chr1" }));

        Assert.That(result.IsError, Is.True);
        Assert.That(result.Content.OfType<TextContentBlock>().First().Text, Does.Contain("Invalid workspace handle"));
    }

    private ValueTask<CallToolResult> CallAsync(string tool, JsonElement arguments) =>
        _client.CallToolAsync(tool, arguments.EnumerateObject().ToDictionary(p => p.Name, p => (object?)p.Value.Clone()));

    private static string DocsDirectory()
    {
        var directory = new DirectoryInfo(AppContext.BaseDirectory);
        while (directory is not null && !Directory.Exists(Path.Combine(directory.FullName, "docs", "mcp", "tools")))
            directory = directory.Parent;
        Assert.That(directory, Is.Not.Null, "docs/mcp/tools not found above the test directory");
        return Path.Combine(directory!.FullName, "docs", "mcp", "tools", "parsers");
    }
}
