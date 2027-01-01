// ASSEMBLY-DBG-001 F5900- - the dataset-YAML libraries of spades.py: tslr, path-extend-contigs, "merged reads" in every library type, --mp libraries outside the construction.
// Sources (ablab/spades v3.15.5, read as text): common/pipeline/library.{hpp,cpp}, projects/spades/{hybrid_aligning,pair_info_count,pipeline}.cpp, common/modules/alignment/long_read_mapper.cpp,
//   common/modules/path_extend/pipeline/{launch_support,extenders_logic}.cpp, common/stages/construction.cpp, projects/hammer/hammer_tools.cpp, spades_pipeline/{support,options_parser}.py.
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_p30_yaml_libs_real.py -> TestData/Assembly/spades_p30_yaml_libs_real.jsonl.gz.
// F6200 (common/modules/alignment/gap_info.cpp): tools/review/oracles/B10/spades_p33_tslr_n.py -> TestData/Assembly/spades_p33_tslr_n_real.jsonl.gz.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesYamlLibs_F5900_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_p30_yaml_libs_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases(bool error)
        => Rows.Where(r => r.TryGetProperty("error", out _) == error).Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"Real_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    // F6200: tslr reads with N (tools/review/oracles/B10/spades_p33_tslr_n.py)
    private static readonly JsonElement[] NRows = OracleData.ReadRows("spades_p33_tslr_n_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> NCases()
        => NRows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"Real_{n}"));

    private static List<string> Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var value) ? value.EnumerateArray().Select(x => x.GetString()!).ToList() : new List<string>();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static string[] Qualities(IReadOnlyCollection<string> reads) => reads.Select(r => new string('I', r.Length)).ToArray();

    private static SpadesAssemblyMode Mode(JsonElement row) => Strings(row, "flags") switch
    {
        ["--sc"] => SpadesAssemblyMode.SingleCell,
        ["--meta"] => SpadesAssemblyMode.Meta,
        ["--plasmid"] => SpadesAssemblyMode.Plasmid,
        ["--rna"] => SpadesAssemblyMode.Rna,
        _ => SpadesAssemblyMode.Default,
    };

    private static SpadesContigLibraryType ContigType(string type) => type switch
    {
        "tslr" => SpadesContigLibraryType.Tslr,
        "path-extend-contigs" => SpadesContigLibraryType.PathExtendContigs,
        "pacbio" => SpadesContigLibraryType.PacBio,
        "untrusted-contigs" => SpadesContigLibraryType.Untrusted,
        _ => SpadesContigLibraryType.Trusted,
    };

    /// <summary>The YAML libraries of a row as the port's inputs.</summary>
    private static (List<string> Reads, List<SpadesPairedLibrary> Libraries, List<SpadesContigLibrary> Contigs) Dataset(JsonElement row)
    {
        var reads = new List<string>();
        var libraries = new List<SpadesPairedLibrary>();
        var contigs = new List<SpadesContigLibrary>();
        int[] Add(List<string> more)
        {
            int start = reads.Count;
            reads.AddRange(more);
            return Enumerable.Range(start, more.Count).ToArray();
        }

        foreach (var lib in row.GetProperty("libs").EnumerateArray())
        {
            string type = lib.GetProperty("type").GetString()!;
            if (type is not ("paired-end" or "mate-pairs" or "hq-mate-pairs" or "single"))
            {
                // "merged reads" of a long-read library are not read by spades-core (GetReadsStream: the single reads)
                contigs.Add(new SpadesContigLibrary(Strings(lib, "single"), ContigType(type)));
                continue;
            }

            var left = Add(Strings(lib, "left"));
            var right = Add(Strings(lib, "right"));
            var single = Add(Strings(lib, "single"));
            var merged = Add(Strings(lib, "merged"));
            var orientation = lib.TryGetProperty("orientation", out var o) && o.GetString() == "rf" ? SpadesLibraryOrientation.ReverseForward : SpadesLibraryOrientation.ForwardReverse;
            libraries.Add(type == "single"
                ? SpadesPairedLibrary.Unpaired(single) with { MergedReadIndices = merged.Length > 0 ? merged : null }
                : new SpadesPairedLibrary(300, 25, orientation, left.Zip(right).Select(p => (p.First, p.Second)).ToList(),
                    type switch { "mate-pairs" => SpadesLibraryType.MatePairs, "hq-mate-pairs" => SpadesLibraryType.HighQualityMatePairs, _ => SpadesLibraryType.PairedEnd })
                { SingleReadIndices = single, MergedReadIndices = merged.Length > 0 ? merged : null });
        }

        return (reads, libraries, contigs);
    }

    private static AssemblyResult Assemble(JsonElement row)
    {
        var (reads, libraries, contigs) = Dataset(row);
        var k = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
        var flags = Strings(row, "flags");
        var first = libraries.Count > 0 ? libraries[0] : null;
        var further = libraries.Skip(1).ToList();
        if (!row.GetProperty("hammer").GetBoolean())
            return AssembleDeBruijnSpades(reads, k, pairedLibrary: first, additionalPairedLibraries: further, mode: Mode(row),
                disableRepeatResolution: flags.Contains("--disable-rr"), contigLibraries: contigs);

        var hammer = row.GetProperty("libs").EnumerateArray().Where(l => l.GetProperty("type").GetString() is "paired-end" or "single").Select(l =>
        {
            var (left, right, single, merged) = (Strings(l, "left"), Strings(l, "right"), Strings(l, "single"), Strings(l, "merged"));
            return new SpadesHammerLibrary(new BayesHammerLibrary(left, Qualities(left), right, Qualities(right), single, Qualities(single)) { MergedReads = merged, MergedQualities = Qualities(merged) },
                l.GetProperty("type").GetString() == "single" ? SpadesPairedLibrary.Unpaired(Array.Empty<int>()) : new SpadesPairedLibrary(300, 25));
        }).ToList();
        return AssembleDeBruijnSpadesCorrectedLibraries(hammer, k, new BayesHammerOptions { QualityOffset = 33 }, contigLibraries: contigs.Select(c => c with { Qualities = Qualities(c.Contigs.ToList()) }).ToList());
    }

    [TestCaseSource(nameof(Cases), new object[] { false })]
    public void YamlLibraries_EqualRealSpades(string name)
    {
        var row = Row(name);
        var result = Assemble(row);

        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
    }

    /// <summary><c>Subseq(SingleRead)</c>: a <c>tslr</c> gap whose filling holds N is not recorded; an N outside the filling changes nothing.</summary>
    [TestCaseSource(nameof(NCases))]
    public void TslrReadsWithN_EqualRealSpades(string name)
    {
        var row = NRows.Single(r => r.GetProperty("name").GetString() == name);

        Assert.That(Canon(Assemble(row).Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
    }

    [TestCaseSource(nameof(Cases), new object[] { true })]
    public void Refusals_EqualRealSpades(string name)
        => Assert.That(() => Assemble(Row(name)), NUnit.Framework.Throws.ArgumentException, Row(name).GetProperty("error").GetString());

    /// <summary><c>scaffolds.fasta</c> too, for the libraries that change the repeat resolution or the graph.</summary>
    [TestCase("repeat_tslr")]
    [TestCase("repeat_path")]
    [TestCase("gap_tslr")]
    [TestCase("merged_mp")]
    public void Scaffolds_EqualRealSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries, contigs) = Dataset(row);
        var result = AssembleDeBruijnSpades(reads, new[] { 21, 33, 55 }, pairedLibrary: libraries[0], additionalPairedLibraries: libraries.Skip(1).ToList(), contigLibraries: contigs, outputFiles: true);

        Assert.That(Canon(result.SpadesFiles!.Scaffolds.Select(s => s.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "scaffolds.fasta");
    }

    /// <summary><c>get_primary_max_reads_length</c> reads the paired-end, single and hq-mate-pairs files only: 250-base <c>--mp</c> reads and merged reads do not change <c>-k auto</c>.</summary>
    [TestCase("mp_long_reads_auto_k")]
    [TestCase("merged_single_auto_k")]
    public void AutoKReadLength_EqualsSpadesLog(string name)
    {
        var row = Row(name);
        var (reads, libraries, _) = Dataset(row);

        Assert.That(SpadesEstimatedReadLength(reads, libraries), Is.EqualTo(row.GetProperty("read_length").GetInt32()));
    }
}
