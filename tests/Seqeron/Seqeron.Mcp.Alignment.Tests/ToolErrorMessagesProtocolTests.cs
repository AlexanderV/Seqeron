using System.Reflection;
using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10: over the real MCP protocol (stdio) the documented refusals of the <c>Alignment</c> server must reach the client.
/// Argument / format errors are passed by the shared <c>ToolErrorMessages</c> filter (B16 F49); the reference-like aborts
/// (InvalidOperation / NotSupported) by <c>DocumentedRefusals</c>. Unexpected framework exceptions stay generic.
/// </summary>
[TestFixture]
public class ToolErrorMessagesProtocolTests
{
    private McpClient _client = null!;

    [OneTimeSetUp]
    public async Task StartServer()
    {
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        _client = await McpClient.CreateAsync(
            new StdioClientTransport(new StdioClientTransportOptions
            {
                Name = "Seqeron.Mcp.Alignment",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Alignment.dll")],
            }),
            cancellationToken: timeout.Token);
    }

    [OneTimeTearDown]
    public async Task StopServer()
    {
        if (_client is not null)
            await _client.DisposeAsync();
    }

    private async Task AssertRefusal(string tool, Dictionary<string, object?> arguments, string message)
    {
        CallToolResult result = await _client.CallToolAsync(tool, arguments);

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True, text);
        Assert.That(text, Does.Contain(message), text);
    }

    [Test]
    public Task ArgumentError_ReachesTheClient()
        => AssertRefusal("quality_trim_reads",
            new() { ["reads"] = new[] { new { sequence = "ACGT", qualityString = "IIII" } }, ["method"] = "x" },
            "method must be 'cutadapt' or 'seqtk_trimfq'.");

    [Test]
    public Task CutadaptNotSupported_ReachesTheClient()
        => AssertRefusal("trim_read_pairs",
            new()
            {
                ["reads1"] = new[] { new { name = "r1", sequence = "AAAACCCCGGGGACGTACGTACGTTTTTGGGGCCCC" } },
                ["adapters1"] = new[] { "-a AAAACCCCGGGG...TTTTGGGGCCCC" },
                ["restFile"] = true,
            },
            "cutadapt's --rest-file fails with linked adapters (LinkedMatch has no rest).");

    [Test]
    public Task QuakeInvalidOperation_ReachesTheClient()
        => AssertRefusal("estimate_quake_cutoff",
            new() { ["counts"] = Enumerable.Repeat(1.0, 100).ToArray() },
            "Cannot identify reliable trusted k-mer coverage peak");

    [TestCase("source")]
    [TestCase("framework")]
    public void OnlySeqeronRefusals_AreDocumented(string origin)
    {
        Exception thrown;
        try
        {
            if (origin == "framework")
                _ = Array.Empty<int>().First(); // InvalidOperationException raised by System.Linq
            else
                global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateQuakeCutoff(Enumerable.Repeat(1.0, 100).ToArray());
            throw new AssertionException("no exception");
        }
        catch (InvalidOperationException e)
        {
            thrown = e;
        }

        MethodInfo isDocumented = Assembly.Load("Seqeron.Mcp.Alignment")
            .GetType("Seqeron.Mcp.Population.DocumentedRefusals", throwOnError: true)!
            .GetMethod("IsDocumented", BindingFlags.NonPublic | BindingFlags.Static)!;

        Assert.That(isDocumented.Invoke(null, [thrown]), Is.EqualTo(origin == "source"));
    }
}
