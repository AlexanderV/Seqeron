// MCP assemble_de_bruijn_spades with the dataset-YAML libraries of spades.py (P30, F5900-): types tslr / path-extend-contigs and merged reads of a single library;
// the tool returns contigs.fasta of the real spades.py rows (tools/review/oracles/B10/spades_p30_yaml_libs_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class SpadesYamlLibsMcpTests
{
    private static JsonElement Row(string name)
    {
        var assembly = typeof(SpadesYamlLibsMcpTests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_p30_yaml_libs_real.jsonl.gz")!, CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
        {
            var row = JsonDocument.Parse(line).RootElement;
            if (row.GetProperty("name").GetString() == name) return row;
        }

        throw new AssertionException(name);
    }

    private static string[] Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var value) ? value.EnumerateArray().Select(x => x.GetString()!).ToArray() : Array.Empty<string>();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static (string[] Reads, int[] Pairs) PairedReads(JsonElement library)
    {
        var (left, right) = (Strings(library, "left"), Strings(library, "right"));
        var reads = left.Concat(right).ToArray();
        return (reads, Enumerable.Range(0, left.Length).SelectMany(i => new[] { i, left.Length + i }).ToArray());
    }

    [TestCase("repeat_tslr", "tslr")]
    [TestCase("repeat_path", "path-extend-contigs")]
    [TestCase("gap_tslr", "tslr")]
    public void YamlContigLibraryTypes_EqualRealSpades(string name, string type)
    {
        var row = Row(name);
        var libraries = row.GetProperty("libs").EnumerateArray().ToArray();
        var (reads, pairs) = PairedReads(libraries[0]);

        var result = AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21, 33, 55 }, pairedInsertSize: 300, pairedReadIndices: pairs,
            contigLibraries: new[] { new SpadesContigLibraryInput(Strings(libraries[1], "single"), type) });

        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))));
    }

    [Test]
    public void SingleLibraryWithMergedReads_EqualsRealSpades()
    {
        var row = Row("merged_single");
        var libraries = row.GetProperty("libs").EnumerateArray().ToArray();
        var (paired, pairs) = PairedReads(libraries[0]);
        var (single, merged) = (Strings(libraries[1], "single"), Strings(libraries[1], "merged"));
        var reads = paired.Concat(single).Concat(merged).ToArray();
        var extra = new SpadesLibraryInput(Type: "single", ReadIndices: Enumerable.Range(paired.Length, single.Length).ToArray(),
            MergedReadIndices: Enumerable.Range(paired.Length + single.Length, merged.Length).ToArray());

        var result = AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21, 33, 55 }, pairedInsertSize: 300, pairedReadIndices: pairs, additionalLibraries: new[] { extra });

        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))));
    }

    [Test]
    public void Refusals_EqualSpadesPy()
    {
        var reads = new[] { "ACGTACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGTACGT" };
        var qualities = reads.Select(r => new string('I', r.Length)).ToArray();
        Assert.Multiple(() =>
        {
            // path-extend-contigs (FASTA) cannot pass the read error correction
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21 }, qualities: qualities, bayesHammer: true, qualityOffset: 33,
                contigLibraries: new[] { new SpadesContigLibraryInput(reads, "path-extend-contigs") }), Throws.ArgumentException);
            foreach (var type in new[] { "tslr", "path-extend-contigs" })
                Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21 }, mode: "rna", contigLibraries: new[] { new SpadesContigLibraryInput(reads, type) }),
                    Throws.ArgumentException, type);
        });
    }
}
