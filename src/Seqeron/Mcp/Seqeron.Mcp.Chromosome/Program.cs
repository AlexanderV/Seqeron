using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;
using Seqeron.Mcp.Chromosome.Tools;
using Seqeron.Mcp.Population;

var builder = Host.CreateApplicationBuilder(args);

// stdout carries the JSON-RPC stream of the stdio transport: every log line goes to stderr.
builder.Logging.AddConsole(options => options.LogToStandardErrorThreshold = LogLevel.Trace);

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Chromosome",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter).AddCallToolFilter(DocumentedRefusals.Filter))
    .WithTools<ChromosomeTools>();

await builder.Build().RunAsync();
