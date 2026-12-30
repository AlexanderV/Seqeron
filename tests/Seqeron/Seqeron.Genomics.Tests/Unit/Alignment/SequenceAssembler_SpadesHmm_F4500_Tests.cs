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

    private static string Lengths(IEnumerable<string> c) => string.Join(",", c.Select(x => x.Length).Take(12));

    [TestCaseSource(nameof(Cases))]
    public void Outputs_EqualRealSpades(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var (reads, libraries) = Dataset(row);
        var matcher = Plan7SpadesDomainMatcher.FromTexts(new[] { row.GetProperty("models").GetString()! });
        var (mode, options) = row.GetProperty("mode").GetString() switch
        {
            "corona" => (SpadesAssemblyMode.RnaViral, SpadesDomainOptions.Default),
            "bio" => (SpadesAssemblyMode.Meta, SpadesDomainOptions.Bio),
            _ => (SpadesAssemblyMode.Default, SpadesDomainOptions.Default),
        };
        var result = AssembleDeBruijnSpadesHmm(reads, libraries, matcher, mode: mode, domainOptions: options);
        var real = row.GetProperty("clusters").EnumerateArray().Select(c => (Name: c[0].GetString()!, Sequence: c[1].GetString()!)).ToList();

        TestContext.Out.WriteLine($"contigs ours {Lengths(result.Assembly.Contigs.Select(c => c.Sequence))} real {Lengths(Strings(row, "contigs"))}");
        Assert.Multiple(() =>
        {
            Assert.That(Canon(result.Assembly.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
            Assert.That(Canon(result.Assembly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "scaffolds.fasta");
            Assert.That(result.Domains.HmmStatistics, Is.EqualTo(row.GetProperty("statistics").GetString()), "hmm_statistics.txt");
            Assert.That(result.Domains.GeneClusters.Select(c => (c.Name, c.Sequence)).ToList(), Is.EqualTo(real), "gene_clusters.fasta");
            Assert.That(DotLines(result.Domains.DomainGraphDot), Is.EqualTo(DotLines(row.GetProperty("dot").GetString()!)), "domain_graph.dot");
        });
    }
}
