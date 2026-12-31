// MCP assemble_spades_hmm outputFiles (ASSEMBLY-DBG-001 F5100-): the files of the real spades.py --custom-hmms / --bio output directory
// (tools/review/oracles/B10/spades_r43_completeness_real.py).

using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

[TestFixture]
public class AssembleSpadesHmmOutputFilesTests
{
    private static JsonElement Row(string name)
    {
        var assembly = typeof(AssembleSpadesHmmOutputFilesTests).Assembly;
        string resource = assembly.GetManifestResourceNames().Single(n => n.EndsWith("spades_f5100_completeness_real.jsonl.gz", StringComparison.Ordinal));
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream(resource)!, CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
        {
            var row = JsonDocument.Parse(line).RootElement;
            if (row.GetProperty("name").GetString() == name) return row;
        }

        throw new InvalidOperationException(name);
    }

    [TestCase("hmm_custom", "custom")]
    [TestCase("hmm_bio", "bio")]
    public void OutputFiles_EqualRealSpades(string name, string mode)
    {
        var row = Row(name);
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();

        var result = AnalysisTools.AssembleSpadesHmm(reads, row.GetProperty("models").GetString()!, insertSize: 300, hmmMode: mode, outputFiles: true);

        var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        var actual = result.Files!.ToDictionary(f => f.Name, f => f.Content);
        Assert.That(actual.Keys.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(expected.Keys.OrderBy(x => x, StringComparer.Ordinal)));
        Assert.Multiple(() =>
        {
            // domain_graph.dot vertex names start with each program's own path counter
            foreach (var (file, text) in expected.Where(f => f.Key != "domain_graph.dot"))
                Assert.That(actual[file], Is.EqualTo(text), file);
            Assert.That(Normalised(actual["domain_graph.dot"]), Is.EqualTo(Normalised(expected["domain_graph.dot"])), "domain_graph.dot");
            Assert.That(AnalysisTools.AssembleSpadesHmm(reads, row.GetProperty("models").GetString()!, insertSize: 300, hmmMode: mode).Files, Is.Null);
        });
    }

    private static string Normalised(string dot)
        => string.Join('\n', Regex.Replace(dot, "\\b\\d+_([012]_\\d+)", "P_$1").Split('\n').OrderBy(x => x, StringComparer.Ordinal));
}
