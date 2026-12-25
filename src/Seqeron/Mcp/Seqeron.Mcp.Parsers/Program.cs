using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;
using Seqeron.Mcp.Parsers.Tools;
using Seqeron.Mcp.Population;
using Seqeron.Mcp.Workspace;

var builder = Host.CreateApplicationBuilder(args);

// Standard output carries protocol messages only: a log line there can break a response apart from its line feed.
builder.Logging.AddConsole(options => options.LogToStandardErrorThreshold = LogLevel.Trace);

// Workspace root for file handles: environment variable SEQERON_WORKSPACE_ROOT.
builder.Services.AddSeqeronWorkspace("Seqeron.Mcp.Parsers", "1.0.0");

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Parsers",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter))
    .WithTools<ParsersTools>()
    .WithTools<WorkspaceTools>();

await builder.Build().RunAsync();
