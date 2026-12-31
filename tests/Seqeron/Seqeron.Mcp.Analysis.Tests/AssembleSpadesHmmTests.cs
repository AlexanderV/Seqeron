// MCP assemble_spades_hmm (ASSEMBLY-DBG-001 F4500-): the tool returns the outputs of the real `spades.py --custom-hmms` / `--corona` / `--bio` rows
// (tools/review/oracles/B10/spades_hmm_real.py) and refuses bad arguments.

using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

[TestFixture]
public class AssembleSpadesHmmTests
{
    private static List<JsonElement> Rows(string corpus = "spades_f4500_hmm_real.jsonl.gz")
    {
        var assembly = typeof(AssembleSpadesHmmTests).Assembly;
        string name = assembly.GetManifestResourceNames().Single(n => n.EndsWith(corpus, StringComparison.Ordinal));
        using var reader = new StreamReader(new GZipStream(assembly.GetManifestResourceStream(name)!, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (reader.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement);
        return rows;
    }

    [TestCase("custom")]
    [TestCase("corona")]
    [TestCase("bio")]
    public void GeneClustersAndStatistics_EqualRealSpades(string mode)
    {
        var row = Rows().First(r => r.GetProperty("mode").GetString() == mode);
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();

        var result = AnalysisTools.AssembleSpadesHmm(reads, row.GetProperty("models").GetString()!, insertSize: 300, hmmMode: mode);

        Assert.Multiple(() =>
        {
            Assert.That(result.HmmStatistics, Is.EqualTo(row.GetProperty("statistics").GetString()));
            Assert.That(result.GeneClusters.Select(c => c.Sequence).ToArray(),
                Is.EqualTo(row.GetProperty("clusters").EnumerateArray().Select(c => c[1].GetString()!).ToArray()));
            Assert.That(result.DomainGraphDot, Does.StartWith("digraph domain_graph {"));
        });
    }

    // F4521-F4523: --custom-hmms with .aa / .fa query files, and the bgc_in_gfa subgraphs
    [TestCase("custom_aa_")]
    [TestCase("custom_fa_")]
    public void QuerySequences_EqualRealSpades(string prefix)
    {
        var row = Rows("spades_f4521_hmm_query_real.jsonl.gz").First(r => r.GetProperty("name").GetString()!.StartsWith(prefix, StringComparison.Ordinal));
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();
        var file = row.GetProperty("files")[0];
        Assert.That(row.GetProperty("files").GetArrayLength(), Is.EqualTo(1));
        string text = file[1].GetString()!;
        bool protein = prefix == "custom_aa_";

        var result = AnalysisTools.AssembleSpadesHmm(reads, insertSize: 300, proteinQueries: protein ? text : null, dnaQueries: protein ? null : text);

        Assert.Multiple(() =>
        {
            Assert.That(result.HmmStatistics, Is.EqualTo(row.GetProperty("statistics").GetString()));
            Assert.That(result.GeneClusters.Select(c => c.Sequence).ToArray(),
                Is.EqualTo(row.GetProperty("clusters").EnumerateArray().Select(c => c[1].GetString()!).ToArray()));
            Assert.That(result.GeneClusters.Select(c => c.Gfa).ToArray(),
                Is.EqualTo(result.GeneClusters.Select(c => row.GetProperty("gfa").GetProperty($"{c.Cluster}_{c.Candidate}.gfa").GetString()!).ToArray()));
        });
    }

    // F4700: --careful corrects raw_contigs / raw_scaffolds, not the gene clusters; typed libraries, cov-cutoff and contig libraries are accepted
    [Test]
    public void CarefulAndTypedLibraries_EqualRealSpades()
    {
        var row = Rows("spades_f4700_careful_libs_real.jsonl.gz").First(r => r.GetProperty("name").GetString()!.StartsWith("hmm_default", StringComparison.Ordinal));
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToArray();
        string models = row.GetProperty("models").GetString()!;
        static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());
        static string[] Canon(IEnumerable<string> x) => x.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(s => s, StringComparer.Ordinal).ToArray();

        var result = AnalysisTools.AssembleSpadesHmm(reads, models, careful: true, libraries: new[] { new SpadesLibraryInput(300.0) });

        Assert.Multiple(() =>
        {
            Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))));
            Assert.That(Canon(result.Scaffolds), Is.EqualTo(Canon(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!))));
            Assert.That(result.GeneClusters.Select(c => c.Sequence).ToArray(),
                Is.EqualTo(row.GetProperty("clusters").EnumerateArray().Select(c => c[1].GetString()!).ToArray()));
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, models, insertSize: 300, libraries: new[] { new SpadesLibraryInput(300.0) }), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, models, coverageCutoff: "nope"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, models, contigLibraries: new[] { new SpadesContigLibraryInput(reads, "nope") }), Throws.ArgumentException);
            Assert.That(AnalysisTools.AssembleSpadesHmm(reads, models, insertSize: 300, coverageCutoff: "off",
                contigLibraries: new[] { new SpadesContigLibraryInput(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToArray()) }).Contigs, Is.Not.Empty);
        });
    }

    [Test]
    public void BadArguments_AreRefused()
    {
        string hmm = Rows()[0].GetProperty("models").GetString()!;
        var reads = new[] { "ACGTACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGTACGT" };
        Assert.Multiple(() =>
        {
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(Array.Empty<string>(), hmm), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, " "), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, "not a profile"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, proteinQueries: "ACD"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, dnaQueries: ">q\nAC-GT"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, hmm, hmmMode: "other"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, hmm, hmmMode: "bio", assemblyMode: "sc"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, hmm, assemblyMode: "nope"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, hmm, insertSize: -1), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, hmm, hmmMode: "corona", careful: true), Throws.ArgumentException);
        });
    }
}
