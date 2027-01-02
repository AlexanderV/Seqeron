using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// B04 audit round 10 (QUEUE R22): over the real MCP protocol (stdio) the documented argument errors of the
/// <c>Analysis</c> server must reach the client. The MCP SDK replaces the message of every exception that is not an
/// <c>McpException</c> with "An error occurred invoking '&lt;tool&gt;'"; the call-tool filter of
/// <c>Seqeron.Mcp.Population/ToolErrorMessages.cs</c> (B16 F49, linked into this server) re-throws argument and format
/// errors as <c>McpException</c>. Research-grade, alpha, not for clinical or diagnostic use.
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
                Name = "Seqeron.Mcp.Analysis",
                Command = "dotnet",
                Arguments = [Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Analysis.dll")],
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
        // wordSize 4 is rejected by the tool ("The DUST score is defined for triplets only (word size 3)").
        CallToolResult result = await _client.CallToolAsync("dust_score",
            new Dictionary<string, object?> { ["sequence"] = "ACGTACGTACGTAAAAAA", ["wordSize"] = 4 });

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True);
        // The SDK prefixes the message of an McpException with "An error occurred invoking '<tool>': "; without the
        // filter the text after the prefix is missing altogether (red run before the fix: the bare generic message).
        Assert.That(text, Does.Contain("triplets only (word size 3)"), text);
    }

    [Test]
    public async Task ValidCall_IsUnaffectedByTheFilter()
    {
        CallToolResult result = await _client.CallToolAsync("dust_score",
            new Dictionary<string, object?> { ["sequence"] = "ACGTACGTACGTAAAAAA" });

        Assert.That(result.IsError, Is.Not.True, result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text);
    }

    private async Task AssertRefusal(string tool, Dictionary<string, object?> arguments, string message)
    {
        CallToolResult result = await _client.CallToolAsync(tool, arguments);

        string text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.True, text);
        Assert.That(text, Does.Contain(message), text);
    }

    // B10 P41
    [Test]
    public Task NegativePwmLength_IsRefused()
        => AssertRefusal("scan_with_pwm",
            new() { ["sequence"] = "ATGC", ["pwm"] = new { matrix = new[] { new[] { 1.0 }, new[] { 1.0 }, new[] { 1.0 }, new[] { 1.0 } }, length = -1 } },
            "PWM length must not be negative, got -1.");
}
