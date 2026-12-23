using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// The docRef line anchors of the ProteinMotifFinder tools must sit on a declaration of the method they name
/// (same rule as B07ToolDocsContractTests). When this fails run
/// <c>python3 scripts/docs/sync_assembly_docref.py --fix</c> and <c>python3 scripts/skills/gen-catalog.py</c>.
/// </summary>
[TestFixture]
public class ProteinMotifToolDocsContractTests
{
    private static string RepositoryRoot()
    {
        var directory = new DirectoryInfo(AppContext.BaseDirectory);
        while (directory is not null && !File.Exists(Path.Combine(directory.FullName, "Seqeron.sln")))
            directory = directory.Parent;
        return directory?.FullName ?? throw new DirectoryNotFoundException("Seqeron.sln not found above the test directory");
    }

    private static IEnumerable<string> Tools() =>
        Directory.GetFiles(Path.Combine(RepositoryRoot(), "docs", "mcp", "tools", "analysis"), "*.mcp.json")
            .Where(f => File.ReadAllText(f).Contains("\"methodId\": \"ProteinMotifFinder.", StringComparison.Ordinal))
            .Select(f => Path.GetFileName(f)[..^".mcp.json".Length])
            .Order(StringComparer.Ordinal);

    [TestCaseSource(nameof(Tools))]
    public void DocRef_LineAnchor_PointsAtMethodDeclaration(string tool)
    {
        string root = RepositoryRoot();
        string docs = Path.Combine(root, "docs", "mcp", "tools", "analysis");
        using var json = JsonDocument.Parse(File.ReadAllText(Path.Combine(docs, tool + ".mcp.json")));
        string docRef = json.RootElement.GetProperty("docRef").GetString()!;
        string method = json.RootElement.GetProperty("methodId").GetString()!.Split('.')[1];
        var anchor = Regex.Match(docRef, @"^Seqeron\.Genomics\.Analysis/(?<file>[\w.]+\.cs)#L(?<line>\d+)$");
        Assert.That(anchor.Success, Is.True, docRef);

        string source = Path.Combine(root, "src", "Seqeron", "Algorithms", "Seqeron.Genomics.Analysis", anchor.Groups["file"].Value);
        string line = File.ReadLines(source).ElementAt(int.Parse(anchor.Groups["line"].Value) - 1);
        string fileAnchor = docRef[(docRef.IndexOf('/') + 1)..];
        Assert.Multiple(() =>
        {
            Assert.That(line, Does.Match(@"public static\s[^=]*\b" + method + @"\("), $"{docRef} -> '{line}'");
            Assert.That(File.ReadAllText(Path.Combine(docs, tool + ".md")), Does.Contain($"/{fileAnchor})"), "Source link in the .md");
        });
    }
}
