// B10 (ASSEMBLY-DBG-001 F5300-): assemble_de_bruijn_spades with assemblyGraph / readCovThreshold and analyze_spades_series against
// real spades.py 3.15.5 runs (tools/review/oracles/B10/spades_p24_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class R44SpadesRunOptionsToolsTests
{
    private static JsonElement Row(Func<JsonElement, bool> wanted)
    {
        var assembly = typeof(R44SpadesRunOptionsToolsTests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_f5300_real.jsonl.gz")!, CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
        {
            var row = JsonDocument.Parse(line).RootElement;
            if (wanted(row)) return row;
        }

        throw new InvalidOperationException("no such row");
    }

    private static bool Kind(JsonElement row, string kind) => row.GetProperty("kind").GetString() == kind;

    private static string[] Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    private static string[] Reads(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        if (row.GetProperty("r2").ValueKind == JsonValueKind.Null) return r1;
        var r2 = Strings(row, "r2");
        return r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();
    }

    private static string File(JsonElement row, string name) => row.GetProperty("files").GetProperty(name).GetString()!;

    [Test]
    public void AssembleDeBruijnSpades_ReadCovThreshold_EqualsRealSpades()
    {
        var row = Row(r => Kind(r, "coverage") && r.GetProperty("mode").GetString() == "Default" && r.GetProperty("r2").ValueKind != JsonValueKind.Null);
        var k = row.GetProperty("k").GetString()!.Split(',').Select(int.Parse).ToArray();

        var result = AlignmentTools.AssembleDeBruijnSpades(Reads(row), k, pairedInsertSize: 300, outputFiles: true, readCovThreshold: row.GetProperty("threshold").GetInt32());

        var files = result.Files!.ToDictionary(f => f.Name, f => f.Content);
        foreach (var expected in row.GetProperty("files").EnumerateObject())
            Assert.That(files[expected.Name], Is.EqualTo(expected.Value.GetString()), expected.Name);
    }

    [Test]
    public void AssembleDeBruijnSpades_AssemblyGraph_EqualsRealMetaviral()
    {
        var row = Row(r => Kind(r, "graph") && r.GetProperty("mode").GetString() == "MetaViral" && r.GetProperty("files").TryGetProperty("contigs.fasta", out var c) && c.GetString()!.Length > 0);

        var result = AlignmentTools.AssembleDeBruijnSpades(Reads(row), new[] { row.GetProperty("k").GetInt32() }, pairedInsertSize: 300, mode: "metaviral",
            outputFiles: true, assemblyGraph: row.GetProperty("gfa").GetString());

        static string[] Records(string fasta) => fasta.Split('>', StringSplitOptions.RemoveEmptyEntries);
        var written = result.Files!.Single(f => f.Name == "contigs.fasta").Content;
        Assert.That(Records(written), Is.EquivalentTo(Records(File(row, "contigs.fasta"))));
        Assert.That(result.Files!.Select(f => f.Name), Does.Not.Contain("before_rr.fasta"));
    }

    [Test]
    public void AssembleDeBruijnSpades_AssemblyGraph_RefusedInTheDefaultMode()
    {
        var row = Row(r => Kind(r, "refusal") && r.GetProperty("name").GetString() == "plain_mode");

        var error = Assert.Catch<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(Reads(row), new[] { 33 }, pairedInsertSize: 300, assemblyGraph: row.GetProperty("gfa").GetString()))!;

        Assert.That(error.Message, Does.Contain(row.GetProperty("message").GetString()));
    }

    [Test]
    public void AnalyzeSpadesSeries_EqualsRealSpades()
    {
        var row = Row(r => r.TryGetProperty("kmm", out _));
        int sk = row.GetProperty("sk").GetInt32(), samples = row.GetProperty("samples").GetArrayLength();

        var result = AlignmentTools.AnalyzeSpadesSeries(Reads(row), sk, row.GetProperty("min_len").GetInt32(), row.GetProperty("frag").GetInt32(),
            kmmBase64: row.GetProperty("kmm").GetString(), bprBase64: row.GetProperty("bpr").GetString(), sampleCount: samples,
            kSizes: new[] { row.GetProperty("k").GetInt32() });

        Assert.That(result.EdgesFasta, Is.EqualTo(File(row, "sqn")));
        Assert.That(result.EdgeProfiles, Is.EqualTo(File(row, "mpl")));
        Assert.That(result.EdgeFragmentProfiles, Is.EqualTo(File(row, "frag")));
    }

    [Test]
    public void AnalyzeSpadesSeries_NeedsExactlyOneProfileSource()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.AnalyzeSpadesSeries(new[] { "ACGT" }, 21, 100, 500));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AnalyzeSpadesSeries(new[] { "ACGT" }, 21, 100, 500, kmmBase64: "AA=="));
    }
}
