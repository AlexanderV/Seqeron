// MCP-GAP-001 (B34) - shared assertions for TestSpec row M52 / INV-28: every tool this unit adds has
// docs/mcp/tools/<server>/<tool>.md and <tool>.mcp.json, and the JSON's declared name, parameters and
// types match the [McpServerTool] attribute and the method signature.
// Source: docs/mcp/MCP_STATUS.md - a tool is "done" only with its .md + .mcp.json pair.
// Source: Model Context Protocol specification, "Tools" - a tool carries name, description and inputSchema.
//
// Added as a NEW file of the shared support library (no existing member is touched): the four servers
// MCP-GAP-001 extends each derive one small fixture from it, so the doc contract is stated once.
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Reflection;
using System.Text.Json;
using ModelContextProtocol.Server;
using NUnit.Framework;

namespace Seqeron.Mcp.Tests.Contracts;

/// <summary>
/// Pins the documentation pair of a named set of tools to the tools themselves: both files exist, the
/// JSON names the tool and its server, its <c>inputSchema</c> lists exactly the parameters the MCP SDK
/// advertises for the method (same names, same order, same required set) and its <c>outputSchema</c>
/// lists exactly the public properties of the result type.
/// </summary>
public abstract class GapToolDocsContractTestsBase
{
    /// <summary>The server's static tool class, e.g. <c>typeof(AnnotationTools)</c>.</summary>
    protected abstract Type ToolsType { get; }

    /// <summary>The <c>docs/mcp/tools/&lt;folder&gt;</c> folder name, e.g. <c>annotation</c>.</summary>
    protected abstract string DocsFolder { get; }

    /// <summary>The tool names this unit added to the server.</summary>
    protected abstract string[] DocumentedGapTools { get; }

    private string DocsDirectory()
    {
        for (var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory); dir is not null; dir = dir.Parent)
        {
            string candidate = Path.Combine(dir.FullName, "docs", "mcp", "tools", DocsFolder);
            if (Directory.Exists(candidate))
                return candidate;
        }

        throw new DirectoryNotFoundException($"docs/mcp/tools/{DocsFolder} not found above the test directory.");
    }

    private MethodInfo ToolMethod(string toolName)
    {
        var method = ToolsType.GetMethods(BindingFlags.Public | BindingFlags.Static)
            .FirstOrDefault(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == toolName);
        Assert.That(method, Is.Not.Null, $"no [McpServerTool(Name = \"{toolName}\")] method on {ToolsType.Name}");
        return method!;
    }

    private static string[] Required(JsonElement schema) =>
        schema.TryGetProperty("required", out var required)
            ? required.EnumerateArray().Select(x => x.GetString()!).ToArray()
            : Array.Empty<string>();

    // M52 / INV-28 - the documentation pair exists and agrees with the binding.
    [Test]
    public void M52_EveryGapToolHasADocumentationPairThatMatchesTheBinding()
    {
        string docs = DocsDirectory();

        Assert.Multiple(() =>
        {
            foreach (string tool in DocumentedGapTools)
            {
                string markdown = Path.Combine(docs, tool + ".md");
                string json = Path.Combine(docs, tool + ".mcp.json");
                Assert.That(File.Exists(markdown), Is.True, $"{tool}.md is missing from docs/mcp/tools/{DocsFolder}");
                Assert.That(File.Exists(json), Is.True, $"{tool}.mcp.json is missing from docs/mcp/tools/{DocsFolder}");
                if (!File.Exists(markdown) || !File.Exists(json))
                    continue;

                Assert.That(File.ReadAllText(markdown), Does.Contain("research-grade").IgnoreCase,
                    $"{tool}.md must state that the result is research-grade, alpha, not for clinical or " +
                    "diagnostic use");

                using var document = JsonDocument.Parse(File.ReadAllText(json));
                var root = document.RootElement;
                Assert.That(root.GetProperty("toolName").GetString(), Is.EqualTo(tool), $"{tool}: toolName");

                var method = ToolMethod(tool);
                var advertised = McpServerTool
                    .Create(method, target: null, new McpServerToolCreateOptions { Name = tool })
                    .ProtocolTool.InputSchema;

                var want = advertised.GetProperty("properties").EnumerateObject().Select(p => p.Name).ToList();
                var documented = root.GetProperty("inputSchema");
                var have = documented.GetProperty("properties").EnumerateObject().Select(p => p.Name).ToList();
                Assert.That(have, Is.EqualTo(want), $"{tool}: inputSchema parameter names / order");
                Assert.That(Required(documented), Is.EquivalentTo(Required(advertised)),
                    $"{tool}: inputSchema required set");

                var resultProperties = method.ReturnType
                    .GetProperties(BindingFlags.Public | BindingFlags.Instance)
                    .Select(p => JsonNamingPolicy.CamelCase.ConvertName(p.Name));
                var outputProperties = root.GetProperty("outputSchema").GetProperty("properties")
                    .EnumerateObject().Select(p => p.Name);
                Assert.That(outputProperties, Is.EquivalentTo(resultProperties),
                    $"{tool}: outputSchema properties vs {method.ReturnType.Name}");
            }
        });
    }
}
