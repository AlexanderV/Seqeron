// B10 R43 (ASSEMBLY-DBG-001 F5100-): assemble_de_bruijn_spades with merged reads / large-genome, assemble_spades_rna outputFiles and correct_spades_contigs against
// real spades.py 3.15.5 runs (tools/review/oracles/B10/spades_r43_completeness_real.py).

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class R43SpadesCompletenessToolsTests
{
    private static JsonElement Row(string name)
    {
        var assembly = typeof(R43SpadesCompletenessToolsTests).Assembly;
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream("spades_f5100_completeness_real.jsonl.gz")!, CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
        {
            var row = JsonDocument.Parse(line).RootElement;
            if (row.GetProperty("name").GetString() == name) return row;
        }

        throw new InvalidOperationException(name);
    }

    private static List<string> Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var a) ? a.EnumerateArray().Select(x => x.GetString()!).ToList() : new List<string>();

    /// <summary>Mates interleaved, then the single reads, then the merged reads.</summary>
    private static (string[] Reads, int[] Pairs, int[] Single, int[] Merged) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToList();
        var pairs = Enumerable.Range(0, reads.Count).ToArray();
        var single = Enumerable.Range(reads.Count, Strings(row, "single").Count).ToArray();
        reads.AddRange(Strings(row, "single"));
        var merged = Enumerable.Range(reads.Count, Strings(row, "merged").Count).ToArray();
        reads.AddRange(Strings(row, "merged"));
        return (reads.ToArray(), pairs, single, merged);
    }

    private static void AssertFiles(JsonElement row, IEnumerable<(string Name, string Content)> files)
    {
        var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        var actual = files.ToDictionary(f => f.Name, f => f.Content);
        Assert.That(actual.Keys.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(expected.Keys.OrderBy(x => x, StringComparer.Ordinal)));
        Assert.Multiple(() =>
        {
            foreach (var (file, text) in expected)
                Assert.That(actual[file], Is.EqualTo(text), file);
        });
    }

    private static List<string> Records(string fasta)
        => fasta.Split('>', StringSplitOptions.RemoveEmptyEntries).Select(r => string.Concat(r.Split('\n').Skip(1))).ToList();

    [Test]
    public void AssembleDeBruijnSpades_MergedReads_EqualsRealSpades()
    {
        var row = Row("merged_default_1");
        var (reads, pairs, _, merged) = Dataset(row);
        var result = AlignmentTools.AssembleDeBruijnSpades(reads, null, pairedInsertSize: 300, pairedReadIndices: pairs, mergedReadIndices: merged, outputFiles: true);
        AssertFiles(row, result.Files!.Select(f => (f.Name, f.Content)));
    }

    [Test]
    public void AssembleDeBruijnSpades_MergedReadsWithBayesHammer_EqualsRealSpades()
    {
        var row = Row("hammer_careful_3");
        var (reads, pairs, _, merged) = Dataset(row);
        var qualities = Strings(row, "q_r1").SelectMany((q, i) => new[] { q, Strings(row, "q_r2")[i] }).Concat(Strings(row, "q_single")).Concat(Strings(row, "q_merged")).ToArray();
        var result = AlignmentTools.AssembleDeBruijnSpades(reads, null, pairedInsertSize: 300, pairedReadIndices: pairs, mergedReadIndices: merged,
            qualities: qualities!, careful: true, outputFiles: true);
        AssertFiles(row, result.Files!.Select(f => (f.Name, f.Content)));
    }

    [Test]
    public void AssembleDeBruijnSpades_LargeGenome_EqualsRealSpades()
    {
        var row = Row("gfa_large");
        var (reads, pairs, _, _) = Dataset(row);
        var result = AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21, 33 }, pairedInsertSize: 300, pairedReadIndices: pairs, mode: "large-genome", outputFiles: true);
        AssertFiles(row, result.Files!.Select(f => (f.Name, f.Content)));
    }

    [Test]
    public void AssembleSpadesRna_StrandSpecificOutputFiles_EqualRealSpades()
    {
        var row = Row("rna_ssrf_1");
        var (reads, pairs, _, _) = Dataset(row);
        var result = AlignmentTools.AssembleSpadesRna(reads, [new SpadesLibraryInput(300, ReadIndices: pairs)], new[] { 21, 33 }, "rf", outputFiles: true);
        AssertFiles(row, result.Files!.Select(f => (f.Name, f.Content)));
        Assert.That(AlignmentTools.AssembleSpadesRna(reads, [new SpadesLibraryInput(300, ReadIndices: pairs)], new[] { 21, 33 }, "rf").Files, Is.Null);
    }

    [Test]
    public void CorrectSpadesContigs_EqualsTheMismatchCorrectorOfRealSpades()
    {
        // spades.py --careful: misc/assembled_contigs.fasta -> contigs.fasta (raw_contigs.fasta in the HMM mode)
        var row = Row("hmm_careful");
        var (reads, pairs, _, _) = Dataset(row);
        var assembled = Strings(row, "assembled").ToArray();
        var expected = Records(row.GetProperty("files").GetProperty("raw_contigs.fasta").GetString()!);
        var result = AlignmentTools.CorrectSpadesContigs(assembled, reads, [new SpadesLibraryInput(300, ReadIndices: pairs)]);
        Assert.Multiple(() =>
        {
            Assert.That(result.Contigs, Is.EqualTo(expected));
            Assert.That(result.Changed, Is.EqualTo(Enumerable.Range(0, assembled.Length).Where(i => assembled[i] != expected[i])));
            Assert.That(result.Changed, Is.Not.Empty);
        });
    }

    [Test]
    public void CorrectSpadesContigs_And_MergedInputs_RefuseBadArguments()
    {
        string[] reads = { new('A', 100), new('C', 100) };
        Assert.Multiple(() =>
        {
            Assert.That(() => AlignmentTools.CorrectSpadesContigs([], reads), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => AlignmentTools.CorrectSpadesContigs(["ACGT"], []), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => AlignmentTools.CorrectSpadesContigs(["ACGT"], reads, threads: 0), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => AlignmentTools.CorrectSpadesContigs(["ACGT"], reads, [new SpadesLibraryInput(300, ReadIndices: [0, 9])]), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], mergedReadIndices: [1]), Throws.InstanceOf<ArgumentException>());
            Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], pairedInsertSize: 300, mergedReadIndices: [1]), Throws.InstanceOf<ArgumentException>());
        });
    }
}
