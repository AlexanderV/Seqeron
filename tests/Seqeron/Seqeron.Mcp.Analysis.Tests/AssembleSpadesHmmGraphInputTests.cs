// B10 (ASSEMBLY-DBG-001 F5300-): assemble_spades_hmm with assemblyGraph against real spades.py 3.15.5 --custom-hmms --assembly-graph runs
// (tools/review/oracles/B10/spades_p24_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

[TestFixture]
public class AssembleSpadesHmmGraphInputTests
{
    private static JsonElement Row()
    {
        var assembly = typeof(AssembleSpadesHmmGraphInputTests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_f5300_real.jsonl.gz")!, CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
        {
            var row = JsonDocument.Parse(line).RootElement;
            if (row.GetProperty("kind").GetString() == "graph" && row.GetProperty("mode").GetString() == "Default") return row;
        }

        throw new InvalidOperationException("no such row");
    }

    [Test]
    public void AssembleSpadesHmm_AssemblyGraph_EqualsRealSpades()
    {
        var row = Row();
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToArray();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToArray();
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();

        var result = AnalysisTools.AssembleSpadesHmm(reads, insertSize: 300, kSizes: new[] { row.GetProperty("k").GetInt32() }, dnaQueries: row.GetProperty("query").GetString(),
            outputFiles: true, assemblyGraph: row.GetProperty("gfa").GetString());

        var files = result.Files!.ToDictionary(f => f.Name, f => f.Content);
        foreach (var expected in row.GetProperty("files").EnumerateObject().Where(p => p.Name != "domain_graph.dot"))
            Assert.That(files[expected.Name], Is.EqualTo(expected.Value.GetString()), expected.Name);
    }
}
