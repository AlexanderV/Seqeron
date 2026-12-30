// ASSEMBLY-DBG-001 F4500- - the SPAdes HMM stage: spades.py --custom-hmms / --corona / --bio.
// Sources (ablab/spades v3.15.5, read as text): projects/spades/{pipeline,domain_matcher,domain_graph_construction,domain_graph,restricted_edges_filling}.cpp,
//   common/hmm/hmmmatcher.cpp, configs/debruijn/hmm_mode.info, spades_pipeline/{options_parser.py,stages/spades_iteration_stage.py}.
// Oracle: the apt spades 3.15.5 (-t 1) with profile HMMs built by the installed hmmbuild from random families: tools/review/oracles/B10/spades_hmm_real.py
//   -> TestData/Assembly/spades_f4500_hmm_real.jsonl.gz. Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F4500); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesHmm_F4500_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f4500_hmm_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealHmm_{n}"));

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static (List<string> Reads, List<SpadesPairedLibrary> Libraries) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        return (reads, new List<SpadesPairedLibrary> { new(300, 25) { Pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList() } });
    }

    // vertex names are "{pathId}_{frame}_{n}[_rc]": path ids are the process-local counters of each program
    private static List<string> DotLines(string dot)
        => Regex.Replace(dot, "\\b\\d+_([012]_\\d+)", "P_$1").Split('\n').OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    [TestCaseSource(nameof(Cases))]
    public void Outputs_EqualRealSpades(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var (reads, libraries) = Dataset(row);
        // one text, or (sweeps with the installed model files) one text per file in the order the reference read the directory
        var models = row.GetProperty("models");
        var matcher = Plan7SpadesDomainMatcher.FromTexts(models.ValueKind == JsonValueKind.Array ? Strings(row, "models") : new List<string> { models.GetString()! });
        var (mode, options) = row.GetProperty("mode").GetString() switch
        {
            "corona" => (SpadesAssemblyMode.RnaViral, SpadesDomainOptions.Default),
            "bio" => (SpadesAssemblyMode.Meta, SpadesDomainOptions.Bio),
            "meta" => (SpadesAssemblyMode.Meta, SpadesDomainOptions.Default),
            "sc" => (SpadesAssemblyMode.SingleCell, SpadesDomainOptions.Default),
            "isolate" => (SpadesAssemblyMode.Isolate, SpadesDomainOptions.Default),
            "plasmid" => (SpadesAssemblyMode.Plasmid, SpadesDomainOptions.Default),
            "metaplasmid" => (SpadesAssemblyMode.MetaPlasmid, SpadesDomainOptions.Default),
            "rna" => (SpadesAssemblyMode.Rna, SpadesDomainOptions.Default),
            _ => (SpadesAssemblyMode.Default, SpadesDomainOptions.Default),
        };
        var result = AssembleDeBruijnSpadesHmm(reads, libraries, matcher, mode: mode, domainOptions: options);
        var real = row.GetProperty("clusters").EnumerateArray().Select(c => (Name: c[0].GetString()!, Sequence: c[1].GetString()!)).ToList();

        Assert.Multiple(() =>
        {
            if (mode is not (SpadesAssemblyMode.Rna or SpadesAssemblyMode.MetaPlasmid))        // other output files in those modes
            {
                Assert.That(Canon(result.Assembly.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "raw_contigs.fasta");
                Assert.That(Canon(result.Assembly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "raw_scaffolds.fasta");
            }

            Assert.That(result.Domains.HmmStatistics, Is.EqualTo(row.GetProperty("statistics").GetString()), "hmm_statistics.txt");
            Assert.That(result.Domains.GeneClusters.Select(c => (c.Name, c.Sequence)).ToList(), Is.EqualTo(real), "gene_clusters.fasta");
            Assert.That(DotLines(result.Domains.DomainGraphDot), Is.EqualTo(DotLines(row.GetProperty("dot").GetString()!)), "domain_graph.dot");
        });
    }

    [Test]
    public void Translate_IsAaTranslate_StopsAreXAndNonAcgtReadsAsA()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SpadesTranslate("ATGGCCTAATGGTAG", 0), Is.EqualTo("MAXWX"));
            Assert.That(SpadesTranslate("ATGGCCTAATGGTAG", 1), Is.EqualTo("WPNG"));
            Assert.That(SpadesTranslate("NTG", 0), Is.EqualTo("M"));
            Assert.That(SpadesTranslate("AT", 2), Is.Empty);
        });
    }

    [Test]
    public void Matcher_ReadsFilesAndDirectoriesAsTheReference_AndRefusesEmptyInput()
    {
        string text = Rows[0].GetProperty("models").GetString()!;
        var fromText = Plan7SpadesDomainMatcher.FromTexts(new[] { text });
        string dir = Directory.CreateTempSubdirectory().FullName;
        try
        {
            using (var gz = new System.IO.Compression.GZipStream(File.Create(Path.Combine(dir, "a.hmm.gz")), System.IO.Compression.CompressionLevel.Fastest))
            using (var writer = new StreamWriter(gz))
                writer.Write(text);
            File.WriteAllText(Path.Combine(dir, "notes.txt"), "ignored");
            Assert.That(Plan7SpadesDomainMatcher.FromPath(dir).Models, Is.EqualTo(fromText.Models));
            Assert.That(() => Plan7SpadesDomainMatcher.FromPath(Path.Combine(dir, "notes.txt")), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Plan7SpadesDomainMatcher.FromPath(Path.Combine(dir, "missing.hmm")), NUnit.Framework.Throws.InstanceOf<FileNotFoundException>());
            Assert.That(() => Plan7SpadesDomainMatcher.FromTexts(new[] { "" }), NUnit.Framework.Throws.ArgumentException);
        }
        finally
        {
            Directory.Delete(dir, true);
        }
    }

    [Test]
    public void NoReads_GivesEmptyOutputs_AndBadOptionsAreRefused()
    {
        var matcher = Plan7SpadesDomainMatcher.FromTexts(new[] { Rows[0].GetProperty("models").GetString()! });
        var empty = AssembleDeBruijnSpadesHmm(Array.Empty<string>(), new List<SpadesPairedLibrary>(), matcher);
        Assert.Multiple(() =>
        {
            Assert.That(empty.Domains.GeneClusters, Is.Empty);
            Assert.That(empty.Domains.GeneClustersFasta(), Is.Empty);
            Assert.That(empty.Domains.HmmStatistics, Is.EqualTo("\n"));
            Assert.That(empty.Domains.DomainGraphDot, Is.EqualTo("digraph domain_graph {\n}"));
            Assert.That(() => AnalyzeSpadesDomains(empty.Assembly, matcher, new SpadesDomainOptions { ComponentSizePart = 0 }), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
