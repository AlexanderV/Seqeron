using System.Reflection;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// The server builds every tool's JSON schema at start-up (WithTools); one non-serializable default (for example a
/// DTO with <c>double = double.NaN</c>) stops the whole server, which direct method tests do not see.
/// </summary>
[TestFixture]
public class ToolSchemaGenerationTests
{
    [Test]
    public void EveryToolSchemaCanBeGenerated()
    {
        var methods = typeof(AnnotationTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Where(m => m.GetCustomAttribute<McpServerToolAttribute>() is not null)
            .ToList();
        Assert.That(methods, Is.Not.Empty);

        Assert.Multiple(() =>
        {
            foreach (var method in methods)
                Assert.That(() => McpServerTool.Create(method, target: null,
                    new McpServerToolCreateOptions { UseStructuredContent = true }), Throws.Nothing, method.Name);
        });
    }
}
