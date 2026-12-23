using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Seqeron.Mcp.Oncology;
using Seqeron.Mcp.Oncology.Tools;

// The guarded oncology branches (ONCO-MHC-001, ONCO-IMMUNE-001) must never hand the model a number whose
// caveats it cannot see, so the server starts in Strict; only the operator can relax it, with
// SEQERON_LIMITATION_MODE at launch (Evidence MCP-ONCO-001, ASM-1 / INV-9).
LimitationPolicyBootstrap.Apply(
    Environment.GetEnvironmentVariable(LimitationPolicyBootstrap.EnvironmentVariableName));

var builder = Host.CreateApplicationBuilder(args);

builder.Services
    .AddMcpServer(options =>
    {
        options.ServerInfo = new()
        {
            Name = "Seqeron.Mcp.Oncology",
            Version = "1.0.0"
        };
    })
    .WithStdioServerTransport()
    .WithRequestFilters(filters => filters.AddCallToolFilter(ToolErrorMessages.Filter))
    .WithTools<OncologyTools>();

await builder.Build().RunAsync();
