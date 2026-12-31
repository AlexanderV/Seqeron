// MCP assemble_de_bruijn_spades contigLibraries / mismatchCorrection (B10 R39, F4700-): the tool returns contigs.fasta of the real spades.py rows
// (tools/review/oracles/B10/spades_r39_careful_libs_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class AssemblyToolsR39Tests
{
    private static List<JsonElement> Rows()
    {
        var assembly = typeof(AssemblyToolsR39Tests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_f4700_careful_libs_real.jsonl.gz")!, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (reader.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement);
        return rows;
    }

    private static string[] Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static string[] Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToArray();

    [TestCase("trusted-contigs")]
    [TestCase("untrusted-contigs")]
    [TestCase("pacbio")]
    [TestCase("nanopore")]
    [TestCase("sanger")]
    public void ContigLibrariesAndCareful_EqualRealSpades(string library)
    {
        var rows = Rows().Where(r => r.GetProperty("kind").GetString() == "libs" && r.GetProperty("library").GetString() == library).ToList();
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (var row in rows)
        {
            var r1 = Strings(row, "r1");
            var r2 = Strings(row, "r2");
            var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();
            var result = AlignmentTools.AssembleDeBruijnSpades(reads, row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray(),
                careful: row.GetProperty("careful").GetBoolean(), pairedInsertSize: 300, disableRepeatResolution: row.GetProperty("disable_rr").GetBoolean(),
                contigLibraries: new[] { new SpadesContigLibraryInput(Strings(row, "lib"), library) });

            Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))), row.GetProperty("name").GetString());
        }
    }

    [Test]
    public void MismatchCorrectionSwitch_AndRefusals()
    {
        var reads = new[] { "ACGTACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGTACGT" };
        Assert.Multiple(() =>
        {
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21 }, mode: "isolate", mismatchCorrection: true), Throws.ArgumentException);
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(Array.Empty<string>(), new[] { 21 }, contigLibraries: new[] { new SpadesContigLibraryInput(reads) }), Throws.ArgumentException);
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21 }, contigLibraries: new[] { new SpadesContigLibraryInput(reads, "nope") }), Throws.ArgumentException);
        });
    }
}
