using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.MolTools.Tests;

/// <summary>
/// QUEUE R22 (B04 for B07/B02): over the real MCP protocol (stdio) a documented argument error of the <c>MolTools</c> server must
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
                Name = "Seqeron.Mcp.MolTools",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.MolTools.dll")],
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
        // primer_melting_temperature rejects an empty primer: "Primer cannot be null or empty.".
        CallToolResult result = await _client.CallToolAsync("primer_melting_temperature",
            new Dictionary<string, object?> { ["primer"] = "" });

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True);
        // The SDK prefixes the message of an McpException with "An error occurred invoking '<tool>': "; without the
        // filter the text after the prefix is missing altogether.
        Assert.That(text, Does.Contain("Primer cannot be null or empty."), text);
    }
}
