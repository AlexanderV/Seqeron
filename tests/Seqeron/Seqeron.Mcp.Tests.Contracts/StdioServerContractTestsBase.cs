using System.Text.Json;
using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Tests.Contracts;

/// <summary>
/// End-to-end server contract over the real MCP protocol (stdio): the server process must start, list
/// its documented tools with the documented input properties, and every documented example of
/// <c>docs/mcp/tools/&lt;server&gt;/*.mcp.json</c> must return a result that conforms to the documented
/// <c>outputSchema</c>. Calling tool methods directly (the per-tool tests) exercises neither schema
/// generation nor result serialization.
/// </summary>
public abstract class StdioServerContractTestsBase
{
    private McpClient _client = null!;

    /// <summary>Assembly name of the server, e.g. <c>Seqeron.Mcp.Population</c> (copied next to the tests).</summary>
    protected abstract string ServerAssemblyName { get; }

    /// <summary>Folder under <c>docs/mcp/tools</c> holding the server's <c>*.mcp.json</c> files.</summary>
    protected abstract string DocsFolder { get; }

    /// <summary>
    /// Whether a documented tool takes part in the list / example checks of this fixture (default: all). A server shared by
    /// several batches can restrict the fixture to the tools its owner is responsible for.
    /// </summary>
    protected virtual bool IncludesTool(string name) => true;

    /// <summary>
    /// The arguments sent for a documented example (default: the example input unchanged). A fixture may substitute
    /// machine-specific values, e.g. the placeholder directory of a licensed parameter set.
    /// </summary>
    protected virtual object PrepareInput(string tool, JsonElement input) => input;

    [OneTimeSetUp]
    public async Task StartServer()
    {
        var dll = Path.Combine(AppContext.BaseDirectory, ServerAssemblyName + ".dll");
        Assert.That(File.Exists(dll), Is.True, $"server assembly not found: {dll}");
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        _client = await McpClient.CreateAsync(
            new StdioClientTransport(new StdioClientTransportOptions
            {
                Name = ServerAssemblyName,
                Command = "dotnet",
                Arguments = [dll],
            }),
            cancellationToken: timeout.Token);
    }

    [OneTimeTearDown]
    public async Task StopServer()
    {
        if (_client is not null)
            await _client.DisposeAsync();
    }

    /// <summary>Calls a tool through the protocol and returns the JSON of its text result.</summary>
    protected async Task<JsonElement> CallAsync(string tool, object arguments)
    {
        var args = JsonSerializer.SerializeToElement(arguments)
            .EnumerateObject()
            .ToDictionary(p => p.Name, p => (object?)p.Value);
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        var result = await _client.CallToolAsync(tool, args, cancellationToken: timeout.Token);
        var text = result.Content.OfType<TextContentBlock>().First().Text;
        Assert.That(result.IsError, Is.Not.True, $"{tool} failed: {text}");
        using var json = JsonDocument.Parse(text);
        return json.RootElement.Clone();
    }

    /// <summary>Calls a tool that must fail and returns the error text the client receives.</summary>
    protected async Task<string> CallForErrorAsync(string tool, object arguments)
    {
        var args = JsonSerializer.SerializeToElement(arguments)
            .EnumerateObject()
            .ToDictionary(p => p.Name, p => (object?)p.Value);
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        var result = await _client.CallToolAsync(tool, args, cancellationToken: timeout.Token);
        Assert.That(result.IsError, Is.True, $"{tool} did not fail");
        return result.Content.OfType<TextContentBlock>().First().Text;
    }

    [Test]
    public async Task ServerListsTheDocumentedToolsAndInputs()
    {
        var docs = LoadDocs();
        var tools = await _client.ListToolsAsync();

        var served = tools.Where(t => IncludesTool(t.Name)).ToList();

        Assert.That(served.Select(t => t.Name), Is.EquivalentTo(docs.Keys));
        foreach (var tool in served)
        {
            var schema = tool.ProtocolTool.InputSchema;
            var documented = docs[tool.Name].GetProperty("inputSchema");
            Assert.That(Names(schema, "properties"), Is.EquivalentTo(Names(documented, "properties")), $"{tool.Name} inputs");
            Assert.That(Strings(schema, "required"), Is.EquivalentTo(Strings(documented, "required")), $"{tool.Name} required inputs");
        }
    }

    [Test]
    public async Task EveryDocumentedExampleReturnsAResultMatchingTheOutputSchema()
    {
        var failures = new List<string>();
        foreach (var (name, doc) in LoadDocs())
        {
            var examples = doc.GetProperty("examples").EnumerateArray().ToList();
            Assert.That(examples, Is.Not.Empty, $"{name} has no example");
            foreach (var example in examples)
            {
                try
                {
                    var output = await CallAsync(name, PrepareInput(name, example.GetProperty("input")));
                    AssertConforms(output, doc.GetProperty("outputSchema"), name);
                }
                catch (AssertionException e)
                {
                    failures.Add($"{name} / {example.GetProperty("name").GetString()}: {e.Message.Split('\n')[0]}");
                }
            }
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures));
    }

    private SortedDictionary<string, JsonElement> LoadDocs()
    {
        var dir = new DirectoryInfo(AppContext.BaseDirectory);
        while (dir is not null && !Directory.Exists(Path.Combine(dir.FullName, "docs", "mcp", "tools")))
            dir = dir.Parent;
        Assert.That(dir, Is.Not.Null, "docs/mcp/tools not found above the test directory");

        var docs = new SortedDictionary<string, JsonElement>(StringComparer.Ordinal);
        foreach (var file in Directory.GetFiles(Path.Combine(dir!.FullName, "docs", "mcp", "tools", DocsFolder), "*.mcp.json"))
        {
            using var json = JsonDocument.Parse(File.ReadAllText(file));
            var name = json.RootElement.GetProperty("toolName").GetString()!;
            if (IncludesTool(name))
                docs.Add(name, json.RootElement.Clone());
        }
        return docs;
    }

    private static List<string> Names(JsonElement schema, string key) =>
        schema.TryGetProperty(key, out var o) ? o.EnumerateObject().Select(p => p.Name).ToList() : [];

    private static List<string> Strings(JsonElement schema, string key) =>
        schema.TryGetProperty(key, out var a) ? a.EnumerateArray().Select(e => e.GetString()!).ToList() : [];

    // The subset of JSON Schema used by docs/mcp: type (name or list), properties, required, items, enum.
    // An object schema with "properties" admits no undeclared member.
    private static void AssertConforms(JsonElement value, JsonElement schema, string path)
    {
        if (schema.TryGetProperty("type", out var type))
        {
            var allowed = type.ValueKind == JsonValueKind.Array
                ? type.EnumerateArray().Select(t => t.GetString()!).ToList()
                : [type.GetString()!];
            Assert.That(allowed.Any(t => IsOfType(value, t)), Is.True,
                $"{path}: {value.GetRawText()} is not of type {string.Join("|", allowed)}");
        }

        if (schema.TryGetProperty("enum", out var values))
            Assert.That(values.EnumerateArray().Select(v => v.ToString()), Does.Contain(value.ToString()), path);

        if (value.ValueKind == JsonValueKind.Object && schema.TryGetProperty("properties", out var properties))
        {
            foreach (var required in Strings(schema, "required"))
                Assert.That(value.TryGetProperty(required, out _), Is.True, $"{path}: required '{required}' is missing");
            foreach (var member in value.EnumerateObject())
            {
                Assert.That(properties.TryGetProperty(member.Name, out var child), Is.True,
                    $"{path}: undeclared member '{member.Name}'");
                AssertConforms(member.Value, child, $"{path}.{member.Name}");
            }
        }

        if (value.ValueKind == JsonValueKind.Array && schema.TryGetProperty("items", out var items))
        {
            int i = 0;
            foreach (var element in value.EnumerateArray())
                AssertConforms(element, items, $"{path}[{i++}]");
        }
    }

    private static bool IsOfType(JsonElement value, string type) => type switch
    {
        "object" => value.ValueKind == JsonValueKind.Object,
        "array" => value.ValueKind == JsonValueKind.Array,
        "string" => value.ValueKind == JsonValueKind.String,
        "number" => value.ValueKind == JsonValueKind.Number,
        "integer" => value.ValueKind == JsonValueKind.Number && value.TryGetInt64(out _),
        "boolean" => value.ValueKind is JsonValueKind.True or JsonValueKind.False,
        "null" => value.ValueKind == JsonValueKind.Null,
        _ => false,
    };
}
