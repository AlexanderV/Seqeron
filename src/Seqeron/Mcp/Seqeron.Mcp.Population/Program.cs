using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Seqeron.Mcp.Population;
using Seqeron.Mcp.Population.Tools;

var builder = Host.CreateApplicationBuilder(args);

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Population",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter))
    .WithTools<PopulationTools>();

await builder.Build().RunAsync();
