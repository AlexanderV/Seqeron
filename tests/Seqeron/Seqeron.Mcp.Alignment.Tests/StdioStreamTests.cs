using System.Diagnostics;
using System.Text.Json;
using NUnit.Framework;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10: stdout of the stdio transport carries only JSON-RPC messages; the host's log lines go to stderr.
/// The same source is compiled into the Chromosome and Analysis server tests.
/// </summary>
[TestFixture]
public class StdioStreamTests
{
#if CHROMOSOME_SERVER
    private const string Server = "Seqeron.Mcp.Chromosome.dll";
#elif ANALYSIS_SERVER
    private const string Server = "Seqeron.Mcp.Analysis.dll";
#else
    private const string Server = "Seqeron.Mcp.Alignment.dll";
#endif

    [Test]
    public async Task Stdout_IsPureJsonRpc_AndLogsGoToStderr()
    {
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        var start = new ProcessStartInfo("dotnet")
        {
            RedirectStandardInput = true,
            RedirectStandardOutput = true,
            RedirectStandardError = true,
        };
        start.ArgumentList.Add(Path.Combine(AppContext.BaseDirectory, Server));
        using Process process = Process.Start(start)!;
        try
        {
            Task<string> stderr = process.StandardError.ReadToEndAsync(timeout.Token);
            var stdout = new List<string>();

            async Task Exchange(string message, int? id)
            {
                await process.StandardInput.WriteLineAsync(message.AsMemory(), timeout.Token);
                await process.StandardInput.FlushAsync(timeout.Token);
                while (id is not null)
                {
                    string line = await process.StandardOutput.ReadLineAsync(timeout.Token)
                        ?? throw new AssertionException("server closed stdout");
                    stdout.Add(line);
                    if (line.StartsWith('{') && JsonDocument.Parse(line).RootElement.TryGetProperty("id", out var got) && got.GetInt32() == id)
                        break;
                }
            }

            await Exchange("""{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}}""", 1);
            await Exchange("""{"jsonrpc":"2.0","method":"notifications/initialized"}""", null);
            await Exchange("""{"jsonrpc":"2.0","id":2,"method":"tools/list"}""", 2);

            process.StandardInput.Close();
            string rest = await process.StandardOutput.ReadToEndAsync(timeout.Token);
            stdout.AddRange(rest.Split('\n', StringSplitOptions.RemoveEmptyEntries));
            string log = await stderr;
            await process.WaitForExitAsync(timeout.Token);

            foreach (string line in stdout)
            {
                Assert.That(line, Does.StartWith("{"), "non JSON-RPC line on stdout: " + line);
                Assert.That(JsonDocument.Parse(line).RootElement.GetProperty("jsonrpc").GetString(), Is.EqualTo("2.0"));
            }

            Assert.That(log, Does.Contain("info:"), "the host's log lines are expected on stderr");
        }
        finally
        {
            if (!process.HasExited)
                process.Kill();
        }
    }
}
