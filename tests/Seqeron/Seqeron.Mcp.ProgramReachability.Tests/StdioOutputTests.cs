// SPDX-License-Identifier: GPL-3.0-or-later
// Test of the standard output of every MCP server (Seqeron.Mcp.* and SuffixTree.Mcp.Core), GPL-3.0-or-later.
using System.Diagnostics;
using System.Text.Json;
using NUnit.Framework;

namespace Seqeron.Mcp.ProgramReachability.Tests;

/// <summary>
/// The standard output of a stdio MCP server is the protocol channel: it carries JSON-RPC messages and nothing else. A log line written there between a response
/// and its line feed makes the client drop the response and wait for it until its own time limit.
/// </summary>
[TestFixture]
public class StdioOutputTests
{
    private static IEnumerable<string> Servers() =>
        Directory.GetFiles(AppContext.BaseDirectory, "*.Mcp.*.runtimeconfig.json")
            .Select(path => Path.GetFileName(path)[..^".runtimeconfig.json".Length])
            .Where(name => !name.EndsWith(".Tests", StringComparison.Ordinal))
            .Order(StringComparer.Ordinal);

    [Test]
    public void EveryServerIsSeen() => Assert.That(Servers().Count(), Is.EqualTo(22));

    [TestCaseSource(nameof(Servers))]
    public async Task StandardOutputCarriesProtocolMessagesOnly(string server)
    {
        var start = new ProcessStartInfo("dotnet") { RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        start.ArgumentList.Add(Path.Combine(AppContext.BaseDirectory, server + ".dll"));
        using var process = Process.Start(start)!;
        using var timeout = new CancellationTokenSource(TimeSpan.FromMinutes(2));
        Task<string> log = process.StandardError.ReadToEndAsync(timeout.Token);

        string[] requests =
        [
            """{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"stdio-output","version":"1.0"}}}""",
            """{"jsonrpc":"2.0","method":"notifications/initialized"}""",
            """{"jsonrpc":"2.0","id":2,"method":"tools/list"}""",
        ];
        foreach (string request in requests)
            await process.StandardInput.WriteLineAsync(request);
        await process.StandardInput.FlushAsync(timeout.Token);

        var lines = new List<string>();
        var answered = new HashSet<int>();
        while (answered.Count < 2 && await process.StandardOutput.ReadLineAsync(timeout.Token) is { } line)
        {
            lines.Add(line);
            if (IdOf(line) is { } id)
                answered.Add(id);
        }

        process.StandardInput.Close(); // the server stops; what it writes while stopping is output too
        while (await process.StandardOutput.ReadLineAsync(timeout.Token) is { } line)
            lines.Add(line);
        await process.WaitForExitAsync(timeout.Token);

        Assert.That(lines.Where(l => !IsMessage(l)), Is.Empty, "lines on standard output that are no protocol message");
        Assert.That(answered, Is.EquivalentTo(new[] { 1, 2 }), await log);
    }

    private static bool IsMessage(string line)
    {
        try
        {
            using var json = JsonDocument.Parse(line);
            return json.RootElement.ValueKind == JsonValueKind.Object && json.RootElement.TryGetProperty("jsonrpc", out _);
        }
        catch (JsonException)
        {
            return false;
        }
    }

    private static int? IdOf(string line)
    {
        if (!IsMessage(line))
            return null;
        using var json = JsonDocument.Parse(line);
        return json.RootElement.TryGetProperty("id", out var id) && id.TryGetInt32(out int value) ? value : null;
    }
}
