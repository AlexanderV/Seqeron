// ASSEMBLY-DBG-001 F5500-F5502 - state carried through spades.py --metaplasmid and --assembly-graph.
// Sources (ablab/spades v3.15.5, read as text): common/paired_info/paired_info.hpp (the index is keyed by EdgeId; edge ids are reused),
//   common/modules/chromosome_remover.{hpp,cpp} (chromosome_coverage_ is initialised with ext_limit_ and read by FilterSmallComponents),
//   common/stages/simplification.cpp and projects/spades/chromosome_removal.cpp (the only writers of ds.average_coverage),
//   common/modules/path_extend/pipeline/launch_support.cpp (EstimateLibCoverage).
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_p26_real.py -> TestData/Assembly/spades_f5500_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F5500); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesGraphState_F5500_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f5500_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases(string kind)
        => Rows.Where(r => r.GetProperty("kind").GetString() == kind).Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealSpades_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static (List<string> Reads, SpadesPairedLibrary[] Libraries) Input(JsonElement row)
    {
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        return (reads, new[] { new SpadesPairedLibrary(250) });
    }

    private static string[] Records(string fasta) => fasta.Split('>', StringSplitOptions.RemoveEmptyEntries);

    private static string Fasta(IEnumerable<SpadesExtrachromosomalContig> records)
    {
        var text = new StringBuilder();
        foreach (var r in records)
        {
            text.Append('>').Append(r.Name).Append('\n');
            for (int i = 0; i < r.Sequence.Length; i += 60) text.Append(r.Sequence, i, Math.Min(60, r.Sequence.Length - i)).Append('\n');
        }

        return text.ToString();
    }

    [TestCaseSource(nameof(Cases), new object[] { "metaplasmid" })]
    public void MetaPlasmid_AfterEdgeRemovalRounds_MatchesSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        Assert.That(row.GetProperty("exit").GetInt32(), Is.Zero);
        var files = row.GetProperty("files");
        string expected = files.TryGetProperty("contigs.fasta", out var contigs) ? contigs.GetString()! : "";

        var result = AssembleDeBruijnSpadesMetaPlasmid(reads, libraries, new[] { row.GetProperty("k").GetInt32() },
            assemblyGraph: row.GetProperty("gfa").GetString());

        // spades.py concatenates the per-cutoff files in file-system order: the records are compared as a set
        Assert.That(Records(Fasta(result.Contigs)), Is.EquivalentTo(Records(expected)));
    }

    [TestCaseSource(nameof(Cases), new object[] { "hmm" })]
    public void AssemblyGraphInput_DefaultMode_LibraryCoverageIsZeroAsInSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        var matcher = new Plan7SpadesDomainMatcher(Plan7SpadesDomainMatcher.BuildQueryProfiles(row.GetProperty("query").GetString()!, nucleotide: true));

        var result = AssembleDeBruijnSpadesHmm(reads, libraries, matcher, new[] { row.GetProperty("k").GetInt32() }, SpadesAssemblyMode.Default,
            outputFiles: true, assemblyGraph: row.GetProperty("gfa").GetString());

        foreach (var file in row.GetProperty("files").EnumerateObject())
            Assert.That(result.Files!.Files.GetValueOrDefault(file.Name), Is.EqualTo(file.Value.GetString()), file.Name);
    }
}
