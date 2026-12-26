using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;
using Seqeron.Mcp.Phylogenetics;
using Seqeron.Mcp.Phylogenetics.Tools;
using Seqeron.Mcp.Population;

var builder = Host.CreateApplicationBuilder(args);

// Standard output carries protocol messages only: a log line there can break a response apart from its line feed.
builder.Logging.AddConsole(options => options.LogToStandardErrorThreshold = LogLevel.Trace);

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Phylogenetics",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter))
    .WithTools<PhylogeneticsTools>();

await builder.Build().RunAsync();
