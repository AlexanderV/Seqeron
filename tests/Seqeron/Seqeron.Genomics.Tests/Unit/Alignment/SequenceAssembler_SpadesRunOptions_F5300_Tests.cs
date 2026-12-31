// ASSEMBLY-DBG-001 F5300- - spades.py --assembly-graph, --read-cov-threshold, --series-analysis.
// Sources (ablab/spades v3.15.5, read as text): assembler/ext/src/gfa1/gfa.c, common/io/graph/gfa_reader.cpp, assembly_graph/core/construction_helper.hpp,
//   projects/spades/{pipeline,load_graph,series_analysis,contig_output_stage}.cpp, common/stages/construction.cpp, common/io/reads/coverage_filtering_read_wrapper.hpp,
//   common/utils/kmer_counting.hpp, projects/mts/{contig_abundance,kmer_multiplicity_counter}.cpp, ext/include/boomphf/BooPHF.h.
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_p24_real.py -> TestData/Assembly/spades_f5300_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F5300); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesRunOptions_F5300_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f5300_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases(string kind)
        => Rows.Where(r => r.GetProperty("kind").GetString() == kind).Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealSpades_{kind}_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static string Text(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    private static (List<string> Reads, SpadesPairedLibrary[] Libraries) Input(JsonElement row)
    {
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        if (row.GetProperty("r2").ValueKind == JsonValueKind.Null) return (r1, Array.Empty<SpadesPairedLibrary>());
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        return (reads, new[] { new SpadesPairedLibrary(300) });
    }

    private static Dictionary<string, string> Expected(JsonElement row)
        => row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!, StringComparer.Ordinal);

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

    private static string[] Records(string fasta) => fasta.Split('>', StringSplitOptions.RemoveEmptyEntries);

    /// <summary>The vertex names of domain_graph.dot carry a process-wide path counter (F5106); the lines are compared without it and without their order.</summary>
    private static string[] Dot(string text) => text.Split('\n').Select(l => Regex.Replace(l, @"\d+_(\d+_\d+)", "$1", RegexOptions.None, TimeSpan.FromSeconds(5))).OrderBy(l => l, StringComparer.Ordinal).ToArray();

    private static void AssertFiles(IReadOnlyDictionary<string, string> expected, IReadOnlyDictionary<string, string> actual)
    {
        foreach (var (name, content) in expected)
        {
            Assert.That(actual.ContainsKey(name), Is.True, name + " is missing");
            if (name == "domain_graph.dot") Assert.That(Dot(actual[name]), Is.EqualTo(Dot(content)), name);
            else Assert.That(actual[name], Is.EqualTo(content), name);
        }
    }

    [TestCaseSource(nameof(Cases), new object[] { "graph" })]
    public void AssemblyGraphInput_MatchesSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        var mode = Enum.Parse<SpadesAssemblyMode>(Text(row, "mode"));
        int[] k = { row.GetProperty("k").GetInt32() };
        var expected = Expected(row);
        Assert.That(row.GetProperty("exit").GetInt32(), Is.Zero);

        if (row.GetProperty("query").ValueKind == JsonValueKind.Null)
        {
            var result = AssembleDeBruijnSpadesMetaPlasmid(reads, libraries, k, mode == SpadesAssemblyMode.MetaViral, assemblyGraph: Text(row, "gfa"));
            // spades.py concatenates the per-cutoff files in file-system order: the records are compared as a set
            Assert.That(Records(Fasta(result.Contigs)), Is.EquivalentTo(Records(expected.GetValueOrDefault("contigs.fasta", ""))), "contigs.fasta");
            Assert.That(result.BeforeRepeatResolution, Is.Empty, "no before_rr.fasta with an assembly graph");
            return;
        }

        var matcher = new Plan7SpadesDomainMatcher(Plan7SpadesDomainMatcher.BuildQueryProfiles(Text(row, "query"), nucleotide: true));
        var hmm = AssembleDeBruijnSpadesHmm(reads, libraries, matcher, k, mode, outputFiles: true, assemblyGraph: Text(row, "gfa"));
        AssertFiles(expected, hmm.Files!.Files);
        Assert.That(hmm.Assembly.Distances.PairInfo.AssemblyGraphInput, Is.True);
    }

    [TestCaseSource(nameof(Cases), new object[] { "refusal" })]
    public void AssemblyGraphInput_RefusesWhatSpadesRefuses(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        var mode = Enum.Parse<SpadesAssemblyMode>(Text(row, "mode"));
        int[] k = { row.GetProperty("k").GetInt32() };
        string gfa = Text(row, "gfa"), message = Text(row, "message");
        if (mode == SpadesAssemblyMode.Default)
        {
            // the general entry has no assembly-graph input: spades-core accepts it only for metaplasmid / metaviral and the HMM modes, which have their own methods
            Assert.That(typeof(SequenceAssembler).GetMethod(nameof(AssembleDeBruijnSpades))!.GetParameters().Select(p => p.Name), Does.Not.Contain("assemblyGraph"));
            return;
        }

        var error = Assert.Catch<ArgumentException>(() => AssembleDeBruijnSpadesMetaPlasmid(reads, libraries, k, viral: true, assemblyGraph: gfa))!;
        Assert.That(error.Message, Does.Contain(message));
    }

    [TestCaseSource(nameof(Cases), new object[] { "coverage" })]
    public void ReadCoverageThreshold_MatchesSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        var mode = Enum.Parse<SpadesAssemblyMode>(Text(row, "mode"));
        var k = Text(row, "k").Split(',').Select(int.Parse).ToArray();
        var options = SpadesSimplificationOptions.ForMode(mode) with { ReadCoverageThreshold = row.GetProperty("threshold").GetInt32() };

        var result = AssembleDeBruijnSpades(reads, k, options: options, pairedLibrary: libraries.FirstOrDefault(), mode: mode, outputFiles: true);

        AssertFiles(Expected(row), result.SpadesFiles!.Files);
    }

    [Test]
    public void ReadCoverageThreshold_ZeroIsOffAndNegativeIsRefused()
    {
        var row = Row(Cases("coverage").First().Arguments[0]!.ToString()!);
        var (reads, _) = Input(row);
        var plain = AssembleDeBruijnSpades(reads, new[] { 21 }, outputFiles: true).SpadesFiles!.Files["contigs.fasta"];
        var zero = AssembleDeBruijnSpades(reads, new[] { 21 }, options: new SpadesSimplificationOptions { ReadCoverageThreshold = 0 }, outputFiles: true).SpadesFiles!.Files["contigs.fasta"];
        Assert.That(zero, Is.EqualTo(plain));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 21 }, options: new SpadesSimplificationOptions { ReadCoverageThreshold = -1 }));
    }

    private static List<IReadOnlyDictionary<string, long>> Samples(JsonElement row)
        => row.GetProperty("samples").EnumerateArray()
            .Select(s => (IReadOnlyDictionary<string, long>)s.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt64(), StringComparer.Ordinal)).ToList();

    [TestCaseSource(nameof(Cases), new object[] { "series" })]
    public void SeriesAnalysis_MatchesSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Input(row);
        int sk = row.GetProperty("sk").GetInt32();
        var built = SpadesKmerProfiles.Combine(Samples(row), sk, minSamples: 1, minMultiplicity: 0);
        var (kmm, bpr) = built.Write();
        var profiles = SpadesKmerProfiles.Read(kmm, bpr, sk, built.SampleCount);
        var graph = AssembleDeBruijnSpadesPairInfo(reads, new[] { row.GetProperty("k").GetInt32() }, libraries, mode: SpadesAssemblyMode.Meta);

        var result = AnalyzeSpadesSeries(graph, profiles, row.GetProperty("min_len").GetInt32(), row.GetProperty("frag").GetInt32());

        var expected = Expected(row);
        Assert.That(result.EdgesFasta, Is.EqualTo(expected["sqn"]), "edges_sqn");
        Assert.That(result.EdgeProfiles, Is.EqualTo(expected["mpl"]), "edges_mpl");
        Assert.That(result.EdgeFragmentProfiles, Is.EqualTo(expected["frag"]), "edge_fragments_mpl");
    }

    [Test]
    public void KmerProfiles_ReadTheIndexWrittenByTheOracleScript()
    {
        var row = Rows.Single(r => r.TryGetProperty("kmm", out _));
        int sk = row.GetProperty("sk").GetInt32();
        var samples = Samples(row);

        var read = SpadesKmerProfiles.Read(Convert.FromBase64String(Text(row, "kmm")), Convert.FromBase64String(Text(row, "bpr")), sk, samples.Count);

        var built = SpadesKmerProfiles.Combine(samples, sk, minSamples: 1, minMultiplicity: 0);
        Assert.That(read.Count, Is.EqualTo(built.Count));
        foreach (string kmer in samples[0].Keys.Take(500))
            Assert.That(read.Profile(kmer), Is.EqualTo(built.Profile(kmer)));
        Assert.Throws<FormatException>(() => SpadesKmerProfiles.Read(new byte[] { 5, 1 }, new byte[2], sk, 1));
    }

    [Test]
    public void KmerProfiles_CombineFollowsTheCounterRules()
    {
        // kmer_multiplicity_counter: at least -s samples, and more than one sample or a total above -m; both strands are one k-mer; uint16 wraps
        var samples = new IReadOnlyDictionary<string, long>[]
        {
            new Dictionary<string, long> { ["AAC"] = 4, ["GTT"] = 1, ["ACG"] = 6, ["AGG"] = 70000 },
            new Dictionary<string, long> { ["CCT"] = 1 },
        };

        var profiles = SpadesKmerProfiles.Combine(samples, 3, minSamples: 1, minMultiplicity: 5);

        Assert.That(profiles.Profile("AAC"), Is.Null, "total 5 in one sample is not above -m 5");
        Assert.That(profiles.Profile("CGT"), Is.EqualTo(new ushort[] { 6, 0 }));
        Assert.That(profiles.Profile("AGG"), Is.EqualTo(new ushort[] { 70000 - 65536, 1 }));
        Assert.That(SpadesKmerProfiles.Combine(samples, 3, minSamples: 2).Count, Is.EqualTo(1));
    }
}
