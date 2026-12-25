using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Phylogenetics.Tests;

/// <summary>
/// Guard for the shared call-tool error filter (<c>Seqeron.Mcp.Population/ToolErrorMessages.cs</c>, B16 F49) in the
/// <c>Phylogenetics</c> server over the real MCP protocol (stdio). The server used to carry an identical private copy;
/// since B04 R22 (F73) it links the single shared file, and this test keeps that link honest: a documented argument
/// error must reach the client with its message instead of the SDK's bare "An error occurred invoking '&lt;tool&gt;'".
/// Research-grade, alpha, not for clinical or diagnostic use.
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
                Name = "Seqeron.Mcp.Phylogenetics",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Phylogenetics.dll")],
            }),
            cancellationToken: timeout.Token);
    }

    [OneTimeTearDown]
    public async Task StopServer()
    {
        if (_client is not null)
            await _client.DisposeAsync();
    }

    [Test]
    public async Task InputError_ReachesTheClientWithItsDocumentedMessage()
    {
        // pairwise_distance rejects sequences of different length: "Sequences must have the same length."
        CallToolResult result = await _client.CallToolAsync("pairwise_distance",
            new Dictionary<string, object?> { ["seq1"] = "ACGT", ["seq2"] = "ACG" });

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True);
        Assert.That(text, Does.Contain("Sequences must have the same length."), text);
    }

    [Test]
    public async Task ValidCall_IsUnaffectedByTheFilter()
    {
        CallToolResult result = await _client.CallToolAsync("pairwise_distance",
            new Dictionary<string, object?> { ["seq1"] = "ACGT", ["seq2"] = "ACGA" });

        Assert.That(result.IsError, Is.Not.True, result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text);
    }
}
