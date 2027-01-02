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
            new() { ["reads"] = new[] { new { sequence = "ACGT", quality = "IIII" } }, ["method"] = "x" },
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

    // B10 P41: an argument the SDK cannot bind, and a null the tool cannot take, name the value
    [Test]
    public Task NullValueItem_IsNamed()
        => AssertRefusal("transitive_reduce_links",
            new() { ["contigLengths"] = new int?[] { 100, null }, ["links"] = Array.Empty<object>() },
            "Invalid arguments: contigLengths[1] is null (expected integer).");

    [Test]
    public Task NullRequiredArray_IsNamed()
        => AssertRefusal("transitive_reduce_links",
            new() { ["contigLengths"] = new[] { 100 }, ["links"] = null },
            "Links cannot be null");

    [Test]
    public Task MissingItemField_IsNamed()
        => AssertRefusal("transitive_reduce_links",
            new() { ["contigLengths"] = new[] { 100, 100 }, ["links"] = new[] { new { contig1 = 0, contig2 = "x", gapSize = 1 } } },
            "Invalid arguments: links[0].contig2 must be integer, got a string.");

    [Test]
    public Task QualityOfAnotherLength_IsRefused()
        => AssertRefusal("trim_read_pairs",
            new() { ["reads1"] = new[] { new { name = "r1", sequence = "ACGT", quality = "" } }, ["adapters1"] = new[] { "-a GGGG" } },
            "Length of sequence and qualities differ (read 'r1').");

    [TestCase(">")]
    [TestCase("HT\tVN:i:1\nVT\ta")]
    [TestCase("H\tVN:Z:1.0\nS\ta")]
    public Task TruncatedGraphRecord_IsRefused(string graph)
        => AssertRefusal("abyss_convert_graph", new() { ["graph"] = graph, ["k"] = 21, ["format"] = "dot" }, "graph: truncated record");

    [Test]
    public Task OversizedArgument_IsExplained()
        // error_correct_reads with a huge kmerSize is no longer oversized (p43: nothing is allocated); a node array still is
        => AssertRefusal("transitive_reduce_string_graph",
            new() { ["edges"] = Array.Empty<object>(), ["nodeCount"] = int.MaxValue },
            "A numeric argument is too large");

    // B10 p42: a missing input file is reported, not replaced by the SDK's bare text
    [Test]
    public Task MissingInputFile_IsNamed()
        => AssertRefusal("bwa_mem",
            new() { ["referenceNames"] = new[] { "c" }, ["referenceSequences"] = new[] { "ACGTACGTAC" }, ["readsFile"] = "/nonexistent/reads.fq" },
            "/nonexistent/reads.fq");
}
