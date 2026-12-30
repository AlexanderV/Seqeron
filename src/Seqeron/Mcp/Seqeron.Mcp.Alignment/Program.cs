using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.Population;

var builder = Host.CreateApplicationBuilder(args);

// stdout carries the JSON-RPC stream of the stdio transport: every log line goes to stderr.
builder.Logging.AddConsole(options => options.LogToStandardErrorThreshold = LogLevel.Trace);

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Alignment",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter).AddCallToolFilter(DocumentedRefusals.Filter))
    .WithTools<AlignmentTools>();

await builder.Build().RunAsync();
