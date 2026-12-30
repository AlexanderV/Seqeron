using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// QUEUE R22 (B04 for B19): over the real MCP protocol (stdio) a documented argument error of the <c>Chromosome</c> server must
/// reach the client. The MCP SDK replaces the message of every exception that is not an <c>McpException</c> with
/// "An error occurred invoking '&lt;tool&gt;'"; the call-tool filter of
/// <c>Seqeron.Mcp.Population/ToolErrorMessages.cs</c> (B16 F49, linked into this server as in Parsers, Analysis and
/// Sequence) re-throws argument and format errors as <c>McpException</c>. Research-grade, alpha, not for clinical or
/// diagnostic use.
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
                Name = "Seqeron.Mcp.Chromosome",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Chromosome.dll")],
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
        // assign_suprachromosomal_family rejects an empty sequence: "Sequence cannot be null or empty".
        CallToolResult result = await _client.CallToolAsync("assign_suprachromosomal_family",
            new Dictionary<string, object?> { ["sequence"] = "" });

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True);
        // The SDK prefixes the message of an McpException with "An error occurred invoking '<tool>': "; without the
        // filter the text after the prefix is missing altogether.
        Assert.That(text, Does.Contain("Sequence cannot be null or empty"), text);
    }

    [Test]
    public async Task DocumentedRefusal_ReachesTheClientWithItsMessage()
    {
        // windowmasker_counts with 1 MB for the hash table of 16-mers: the toolkit's abort (InvalidOperationException).
        CallToolResult result = await _client.CallToolAsync("windowmasker_counts",
            new Dictionary<string, object?>
            {
                ["sequences"] = new[] { new { id = "s", sequence = string.Concat(Enumerable.Repeat("ACGGTCATTGCAGGATCCAT", 20)) } },
                ["unitSize"] = 16,
                ["format"] = "obinary",
                ["smemMb"] = 1,
            });

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True, text);
        Assert.That(text, Does.Contain("Can not find parameters to satisfy memory requirements."), text);
    }
}
