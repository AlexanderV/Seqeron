using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Seqeron.Mcp.Parsers.Tools;
using Seqeron.Mcp.Population;
using Seqeron.Mcp.Workspace;

var builder = Host.CreateApplicationBuilder(args);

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
