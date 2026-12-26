// ASSEMBLY-DBG-001 R34c (F3450-) - rnaSPAdes (spades.py --rna) as SpadesAssemblyMode.Rna / AssembleDeBruijnSpadesRna.
// Sources (ablab/spades v3.15.5, read as text): configs/debruijn/{mda_mode,rna_mode,pe_params}.info, spades_pipeline/stages/{spades_stage,spades_iteration_stage}.py, options_parser.py,
//   projects/spades/{pipeline,pair_info_count,mismatch_correction,hybrid_aligning}.cpp, common/stages/{construction,simplification,ss_edge_split}.cpp,
//   common/assembly_graph/construction/early_simplification.hpp, common/modules/simplification/{tip_clipper,erroneous_connection_remover}.hpp, common/modules/alignment/{rna,pacbio},
//   common/modules/path_extend/{path_extenders.cpp,path_extender.hpp,extension_chooser.hpp,path_filter.hpp,pipeline/*}, common/assembly_graph/paths/bidirectional_path_io/io_support.{cpp,hpp}.
// Oracle: the apt spades 3.15.5 (`spades.py --rna -t 1`, deterministic): tools/review/oracles/B10/spades_rna_real.py -> TestData/Assembly/spades_r34c_rna_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R34c); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesRna_R34c_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_r34c_rna_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealRna_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<(string Name, string Sequence)> Records(JsonElement row, string name)
        => row.GetProperty(name).EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    private static List<(string Name, string Sequence)> Records(IReadOnlyList<SpadesTranscript> transcripts)
        => transcripts.Select(t => (t.Name, t.Sequence)).ToList();

    private static (List<string> Reads, List<SpadesPairedLibrary> Libraries) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        if (!row.GetProperty("paired").GetBoolean()) return (r1, new List<SpadesPairedLibrary>());
        var r2 = Strings(row, "r2");
        var reads = new List<string>(2 * r1.Count);
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        return (reads, new List<SpadesPairedLibrary> { new(200) });
    }

    private static SpadesStrandSpecificity Strand(JsonElement row)
        => row.GetProperty("ss").GetString() switch
        {
            "fr" => SpadesStrandSpecificity.Forward,
            "rf" => SpadesStrandSpecificity.Reverse,
            _ => SpadesStrandSpecificity.None,
        };

    private static SpadesContigLibrary[]? Extra(JsonElement row)
    {
        if (!row.TryGetProperty("kind", out var kind)) return null;
        var type = kind.GetString() switch
        {
            "pacbio" => SpadesContigLibraryType.PacBio,
            "nanopore" => SpadesContigLibraryType.Nanopore,
            "fl-rna" => SpadesContigLibraryType.FlRna,
            "trusted-contigs" => SpadesContigLibraryType.Trusted,
            _ => SpadesContigLibraryType.Untrusted,
        };
        return new[] { new SpadesContigLibrary(Strings(row, "long"), type) };
    }

    private static SpadesRnaResult Run(JsonElement row)
    {
        var (reads, libraries) = Dataset(row);
        return AssembleDeBruijnSpadesRna(reads, libraries, strandSpecificity: Strand(row), contigLibraries: Extra(row));
    }

    /// <summary>Names (length, coverage, gene, isoform), sequences, orientation and order of all three transcript files and the k list.</summary>
    [TestCaseSource(nameof(Cases))]
    public void Transcripts_EqualRealRnaSpades(string name) => AssertEqualsRealRnaSpades(Row(name));

    /// <summary>The corpus rows with a <c>--fl-rna</c> library.</summary>
    internal static IEnumerable<JsonElement> FullLengthRnaRows() => Rows.Where(r => r.TryGetProperty("kind", out var kind) && kind.GetString() == "fl-rna");

    internal static void AssertEqualsRealRnaSpades(JsonElement row)
    {
        var result = Run(row);
        Assert.Multiple(() =>
        {
            Assert.That(result.KSizes, Is.EqualTo(row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToList()), "K values");
            Assert.That(Records(result.Transcripts), Is.EqualTo(Records(row, "transcripts")), "transcripts.fasta");
            Assert.That(Records(result.SoftFilteredTranscripts), Is.EqualTo(Records(row, "soft")), "soft_filtered_transcripts.fasta");
            Assert.That(Records(result.HardFilteredTranscripts), Is.EqualTo(Records(row, "hard")), "hard_filtered_transcripts.fasta");
        });
    }

    [TestCase("paired")]
    [TestCase("ss_rf")]
    public void BeforeRepeatResolution_EqualsRealRnaSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Dataset(row);
        var k = row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToList();
        var result = AssembleDeBruijnSpadesPathExtend(reads, k, libraries, mode: SpadesAssemblyMode.Rna, disableRepeatResolution: true,
            options: SpadesSimplificationOptions.ForMode(SpadesAssemblyMode.Rna) with { StrandSpecificity = Strand(row) });
        Assert.That(result.Contigs.Select(c => c.Sequence).ToList(), Is.EquivalentTo(Strings(row, "before_rr")));
    }

    [Test]
    public void RnaMode_OfTheAssemblyMethod_ReturnsTheTranscriptSequences()
    {
        var row = Row("paired");
        var (reads, libraries) = Dataset(row);
        var result = AssembleDeBruijnSpades(reads, null, pairedLibrary: libraries[0], mode: SpadesAssemblyMode.Rna);
        var expected = Records(row, "transcripts").Select(t => t.Sequence)
            .Select(s => string.CompareOrdinal(s, DnaSequence.GetReverseComplementString(s)) <= 0 ? s : DnaSequence.GetReverseComplementString(s))
            .OrderBy(s => s, StringComparer.Ordinal).ToList();
        Assert.That(result.Contigs, Is.EqualTo(expected));
    }

    /// <summary><c>spades_stage.rna_k_values</c>.</summary>
    [TestCase(36, new[] { 29 })]
    [TestCase(50, new[] { 29 })]
    [TestCase(76, new[] { 29, 37 })]
    [TestCase(100, new[] { 33, 49 })]
    [TestCase(150, new[] { 49, 73 })]
    [TestCase(250, new[] { 55, 123 })]
    [TestCase(300, new[] { 55, 127 })]
    [TestCase(29, new[] { 13 })]
    public void AutoKSizes_FollowTheReadLength(int readLength, int[] expected)
        => Assert.That(SpadesRnaAutoKSizes(readLength), Is.EqualTo(expected));

    [Test]
    public void ReadLength_IsTheSmallestOfTheFiles()
    {
        var reads = new[] { new string('A', 100), new string('C', 76), new string('A', 90), new string('C', 70), new string('G', 60) };
        var library = new SpadesPairedLibrary(200) { Pairs = new[] { (0, 1), (2, 3) } };
        Assert.Multiple(() =>
        {
            Assert.That(SpadesRnaReadLength(reads[..4], new[] { library }), Is.EqualTo(76), "max of each mate file, then min");
            Assert.That(SpadesRnaReadLength(reads, new[] { library }), Is.EqualTo(60), "the unpaired file counts too");
        });
    }

    [Test]
    public void RnaMode_RefusesWhatSpadesRefuses()
    {
        var reads = new[] { "ACGTACGTTGCAACGGTCAGTTACGGATCCA", "TGGATCCGTAACTGACCGTTGCAACGTACGT" };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, null, careful: true, mode: SpadesAssemblyMode.Rna), "--careful");
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesRna(reads, new[] { new SpadesPairedLibrary(2000) { Type = SpadesLibraryType.MatePairs } }), "mate pairs");
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesRna(reads, contigLibraries: new[] { new SpadesContigLibrary(reads, SpadesContigLibraryType.Sanger) }), "--sanger");
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, Array.Empty<SpadesPairedLibrary>(),
                contigLibraries: new[] { new SpadesContigLibrary(reads, SpadesContigLibraryType.FlRna) }), "--fl-rna outside --rna");
            Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesRna(reads, strandSpecificity: (SpadesStrandSpecificity)7));
            Assert.That(AssembleDeBruijnSpadesRna(Array.Empty<string>()).Transcripts, Is.Empty);
        });
    }

    [Test]
    public void DefaultMode_IsNotChangedByTheRnaOptions()
        => Assert.Multiple(() =>
        {
            Assert.That(SpadesSimplificationOptions.ForMode(SpadesAssemblyMode.Default).StrandSpecificity, Is.EqualTo(SpadesStrandSpecificity.None));
            Assert.That(SpadesPathExtendOptions.ForMode(SpadesAssemblyMode.Default).MultiPathExtend, Is.False);
            Assert.That(SpadesPairInfoOptions.ForMode(SpadesAssemblyMode.Default).LibraryStrandCoverage, Is.False);
            Assert.That(SpadesPairInfoOptions.ForMode(SpadesAssemblyMode.Default).RnaAlignment, Is.False);
            Assert.That(SpadesDistanceEstimationOptions.ForMode(SpadesAssemblyMode.Default).ScaffoldingIndex, Is.True);
        });
}
