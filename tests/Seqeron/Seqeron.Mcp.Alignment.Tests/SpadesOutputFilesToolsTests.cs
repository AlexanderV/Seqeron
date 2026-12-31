// MCP assemble_de_bruijn_spades outputFiles (B10 R40, F4800-): the tool returns scaffolds and the files of the real spades.py rows, byte for byte
// (tools/review/oracles/B10/spades_r40_output_files_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class SpadesOutputFilesToolsTests
{
    private static List<JsonElement> Rows()
    {
        var assembly = typeof(SpadesOutputFilesToolsTests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_f4800_output_files_real.jsonl.gz")!, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (reader.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement);
        return rows;
    }

    private static string[] Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    [TestCase("default_careful_gaps_paired", "default")]
    [TestCase("default_mc_repeat_paired", "default")]
    [TestCase("meta_gaps_paired", "meta")]
    [TestCase("rna_repeat_paired", "rna")]
    public void OutputFiles_EqualRealSpades(string prefix, string mode)
    {
        var row = Rows().First(r => r.GetProperty("name").GetString()!.StartsWith(prefix, StringComparison.Ordinal) && r.GetProperty("k").ValueKind == JsonValueKind.Null);
        var r2 = Strings(row, "r2");
        var reads = Strings(row, "r1").SelectMany((s, i) => new[] { s, r2[i] }).ToArray();
        bool? correct = row.GetProperty("mismatch_correction").GetBoolean() ? true : null;
        SpadesAssemblyResultDto Run(bool outputFiles) => AlignmentTools.AssembleDeBruijnSpades(reads, null, careful: row.GetProperty("careful").GetBoolean(),
            pairedInsertSize: 280, mode: mode, mismatchCorrection: correct, outputFiles: outputFiles);

        var with = Run(true);
        var without = Run(false);
        var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);

        Assert.Multiple(() =>
        {
            Assert.That(with.Files!.Select(f => f.Name), Is.EquivalentTo(expected.Keys));
            foreach (var f in with.Files!) Assert.That(f.Content, Is.EqualTo(expected.GetValueOrDefault(f.Name)), f.Name);
            var scaffolds = string.Concat(with.Scaffolds!.Select(s => s.Name + s.Sequence));
            var file = expected.GetValueOrDefault("scaffolds.fasta", "").Replace("\n", "").Replace(">", "");
            Assert.That(scaffolds, Is.EqualTo(file), "scaffolds = the records of scaffolds.fasta");
            Assert.That(with.Contigs, Is.EqualTo(without.Contigs));
            Assert.That(without.Files, Is.Null);
            Assert.That(without.Scaffolds, Is.Null);
            var json = JsonSerializer.Serialize(without);
            Assert.That(json, Does.Not.Contain("Files").And.Not.Contain("Scaffolds"), "the output without outputFiles is the former one");
        });
    }
}
