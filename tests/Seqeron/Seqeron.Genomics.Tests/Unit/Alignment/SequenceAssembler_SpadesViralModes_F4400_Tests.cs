// ASSEMBLY-DBG-001 F4400- - spades.py --rnaviral as SpadesAssemblyMode.RnaViral.
// Sources (ablab/spades v3.15.5, read as text): configs/debruijn/{mda_mode,meta_mode,rnaviral_mode}.info, spades_pipeline/{options_parser.py,stages/spades_stage.py,stages/spades_iteration_stage.py},
//   projects/spades/{pipeline,pair_info_count,distance_estimation}.cpp, common/stages/simplification.cpp.
// Oracle: the apt spades 3.15.5 (`spades.py --rnaviral -t 1`, deterministic): tools/review/oracles/B10/spades_rnaviral_real.py -> TestData/Assembly/spades_f4400_rnaviral_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F4400); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesViralModes_F4400_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f4400_rnaviral_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealRnaViral_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static List<string> Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var p) ? p.EnumerateArray().Select(x => x.GetString()!).ToList() : new List<string>();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static (List<string> Reads, List<SpadesPairedLibrary> Libraries) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        if (r2.Count == 0) return (r1, new List<SpadesPairedLibrary>());
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        var singles = Strings(row, "singles");
        // spades.py -1 -2 -s: the unpaired reads belong to the paired-end library
        var libraries = new List<SpadesPairedLibrary>
        {
            new(300, 25) { Pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList(), SingleReadIndices = Enumerable.Range(reads.Count, singles.Count).ToList() },
        };
        reads.AddRange(singles);
        return (reads, libraries);
    }

    [TestCaseSource(nameof(Cases))]
    public void KListAndStageOutputs_EqualRealRnaViralSpades(string name)
    {
        var row = Row(name);
        var (reads, libraries) = Dataset(row);
        var expectedK = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        int[]? kSizes = row.TryGetProperty("k", out var k) ? k.EnumerateArray().Select(x => x.GetInt32()).ToArray() : null;
        if (kSizes == null)
            Assert.That(SpadesRnaViralAutoKSizes(SpadesRnaReadLength(reads, libraries)), Is.EqualTo(expectedK), "K values");
        var contigLibraries = row.GetProperty("mode").GetString() == "pacbio"
            ? new[] { new SpadesContigLibrary(Strings(row, "long"), SpadesContigLibraryType.PacBio) }
            : null;
        var result = AssembleDeBruijnSpadesPathExtend(reads, kSizes, libraries, mode: SpadesAssemblyMode.RnaViral, contigLibraries: contigLibraries,
            disableRepeatResolution: row.GetProperty("mode").GetString() == "disable-rr");
        var info = result.Distances.PairInfo;
        Assert.That(Canon(info.Edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence)), Is.EqualTo(Canon(Strings(row, "before_rr"))), "before_rr.fasta");
        Assert.That(Canon(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
        if (row.GetProperty("mode").GetString() == "disable-rr") return;        // spades.py --disable-rr writes no scaffolds.fasta
        Assert.That(Canon(result.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "scaffolds.fasta");
    }

    private static readonly JsonElement[] Truseq = OracleData.ReadRows("spades_f4420_moleculo_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> TruseqCases()
        => Truseq.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealTruseq_{n}"));

    /// <summary>The assembly stages of <c>spades.py --truseq</c> (the stock run then fails in post-processing, which every corpus row records).</summary>
    [TestCaseSource(nameof(TruseqCases))]
    public void KListAndStageOutputs_EqualRealTruseqSpades(string name)
    {
        var row = Truseq.Single(r => r.GetProperty("name").GetString() == name);
        Assert.That(row.GetProperty("postprocessing_failed").GetBoolean(), Is.True);
        var (reads, libraries) = Dataset(row);
        string mode = row.GetProperty("mode").GetString()!;
        var expectedK = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        int[]? kSizes = row.TryGetProperty("k", out var k) ? k.EnumerateArray().Select(x => x.GetInt32()).ToArray() : null;
        if (kSizes == null)
            Assert.That(SpadesMoleculoAutoKSizes(SpadesEstimatedReadLength(reads, libraries)), Is.EqualTo(expectedK), "K values");
        var result = AssembleDeBruijnSpadesPathExtend(reads, kSizes, libraries, careful: mode == "careful", mode: SpadesAssemblyMode.Moleculo,
            disableRepeatResolution: mode == "disable-rr");
        var info = result.Distances.PairInfo;
        Assert.That(Canon(info.Edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence)), Is.EqualTo(Canon(Strings(row, "before_rr"))), "before_rr.fasta");
        Assert.That(Canon(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "final_contigs.fasta");
        if (mode == "disable-rr") return;
        Assert.That(Canon(result.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "scaffolds.fasta");
    }

    private static readonly JsonElement[] Plasmid = OracleData.ReadRows("spades_f4440_metaplasmid_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> PlasmidCases()
        => Plasmid.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealMetaExtrachromosomal_{n}"));

    /// <summary>before_rr.fasta and every record of contigs.fasta (names: number, length, coverage, component, cutoff and type) of <c>--metaplasmid</c> / <c>--metaviral</c>.</summary>
    [TestCaseSource(nameof(PlasmidCases))]
    public void ContigRecords_EqualRealMetaPlasmidAndMetaViralSpades(string name)
    {
        var row = Plasmid.Single(r => r.GetProperty("name").GetString() == name);
        var (reads, libraries) = Dataset(row);
        var expectedK = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        int[]? kSizes = row.TryGetProperty("k", out var k) ? k.EnumerateArray().Select(x => x.GetInt32()).ToArray() : null;
        var result = AssembleDeBruijnSpadesMetaPlasmid(reads, libraries, kSizes, viral: row.GetProperty("mode").GetString() == "metaviral");
        Assert.That(result.KSizes, Is.EqualTo(expectedK), "K values");
        Assert.That(Canon(result.BeforeRepeatResolution), Is.EqualTo(Canon(Strings(row, "before_rr"))), "before_rr.fasta");
        string Record(string recordName, string sequence) => recordName + " " + Canon(new[] { sequence })[0];
        var expected = row.GetProperty("records").EnumerateArray().Select(x => Record(x[0].GetString()!, x[1].GetString()!)).OrderBy(x => x, StringComparer.Ordinal).ToList();
        Assert.That(result.Contigs.Select(c => Record(c.Name, c.Sequence)).OrderBy(x => x, StringComparer.Ordinal).ToList(), Is.EqualTo(expected), "contigs.fasta");
    }

    /// <summary>The truseq rows are not those of the default pipeline: on at least one of them the default settings with the same k list give other contigs.</summary>
    [Test]
    public void TruseqCorpus_SeparatesTheModeFromTheDefaultPipeline()
        => Assert.That(Truseq.Where(r => r.GetProperty("mode").GetString() == "assembler").Any(row =>
        {
            var (reads, libraries) = Dataset(row);
            var k = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            var other = AssembleDeBruijnSpadesPathExtend(reads, k, libraries);
            return !Canon(other.Contigs.Select(c => c.Sequence)).SequenceEqual(Canon(Strings(row, "contigs")));
        }), Is.True);

    [TestCase(100, new[] { 21, 33, 45, 55 })]
    [TestCase(150, new[] { 21, 33, 45, 55, 77 })]
    [TestCase(250, new[] { 21, 33, 45, 55, 77, 99, 127 })]
    [TestCase(50, new[] { 21, 33, 45 })]
    public void TruseqAutoKSizes_AreTheListsOfTruseqMode(int readLength, int[] expected)
        => Assert.That(SpadesMoleculoAutoKSizes(readLength), Is.EqualTo(expected));

    [TestCase(100, new[] { 21, 33, 49 })]
    [TestCase(150, new[] { 21, 49, 73 })]
    [TestCase(250, new[] { 21, 33, 55, 123 })]
    [TestCase(50, new[] { 21, 29 })]
    public void RnaViralAutoKSizes_PrependsTheSmallKs(int readLength, int[] expected)
        => Assert.That(SpadesRnaViralAutoKSizes(readLength), Is.EqualTo(expected));

    [Test]
    public void RnaViral_RefusesCarefulAndCoverageCutoff()
    {
        var reads = Strings(Rows[0], "r1");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, null, careful: true, mode: SpadesAssemblyMode.RnaViral));
            Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, null, mode: SpadesAssemblyMode.RnaViral, coverageCutoff: SpadesCoverageCutoff.Auto));
        });
    }
}
