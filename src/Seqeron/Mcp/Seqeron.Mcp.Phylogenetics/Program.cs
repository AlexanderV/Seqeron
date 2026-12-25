using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Seqeron.Mcp.Phylogenetics;
using Seqeron.Mcp.Phylogenetics.Tools;
using Seqeron.Mcp.Population;

var builder = Host.CreateApplicationBuilder(args);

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
