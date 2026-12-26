using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;
using Seqeron.Mcp.Chromosome.Tools;

var builder = Host.CreateApplicationBuilder(args);

// Standard output carries protocol messages only: a log line there can break a response apart from its line feed.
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
    .WithTools<ChromosomeTools>();

await builder.Build().RunAsync();
