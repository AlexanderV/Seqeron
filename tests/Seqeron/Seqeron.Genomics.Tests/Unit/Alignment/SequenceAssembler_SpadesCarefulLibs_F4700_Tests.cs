// ASSEMBLY-DBG-001 F4700- - spades.py --careful in the HMM path, and contig / long-read libraries through AssembleDeBruijnSpades.
// Sources (ablab/spades v3.15.5, read as text): spades_pipeline/stages/correction_stage.py (contigs and scaffolds are corrected after spades-core),
//   projects/spades/pipeline.cpp (DomainGraphConstruction inside spades-core; HybridLibrariesAligning also with rr_enable false), projects/corrector/dataset_processor.cpp
//   (only paired-end, HQ mate-pair and single-read libraries are aligned).
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_r39_careful_libs_real.py -> TestData/Assembly/spades_f4700_careful_libs_real.jsonl.gz.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesCarefulLibs_F4700_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f4700_careful_libs_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases(string kind)
        => Rows.Where(r => r.GetProperty("kind").GetString() == kind).Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"Real_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static List<string> Strings(JsonElement row, string name)
        => row.GetProperty(name).ValueKind == JsonValueKind.Null ? new List<string>() : row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static (List<string> Reads, SpadesPairedLibrary Library) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        return (r1.Zip(r2).SelectMany(p => new[] { p.First, p.Second }).ToList(), new SpadesPairedLibrary(300, 25));
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static Plan7SpadesDomainMatcher Matcher(JsonElement row) => Plan7SpadesDomainMatcher.FromTexts(new List<string> { row.GetProperty("models").GetString()! });

    private static SpadesAssemblyMode Mode(JsonElement row) => row.GetProperty("mode").GetString() switch
    {
        "sc" => SpadesAssemblyMode.SingleCell,
        "plasmid" => SpadesAssemblyMode.Plasmid,
        _ => SpadesAssemblyMode.Default,
    };

    [TestCaseSource(nameof(Cases), new object[] { "hmm" })]
    public void HmmCareful_CorrectsContigsAndScaffolds_ClustersFromTheUncorrectedAssembly(string name)
    {
        var row = Row(name);
        var (reads, library) = Dataset(row);
        var careful = AssembleDeBruijnSpadesHmm(reads, new[] { library }, Matcher(row), mode: Mode(row), careful: true);
        var core = AssembleDeBruijnSpadesHmm(reads, new[] { library }, Matcher(row), mode: Mode(row), careful: true, mismatchCorrection: false);
        var clusters = row.GetProperty("clusters").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(Canon(careful.Assembly.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "raw_contigs.fasta");
            Assert.That(Canon(careful.Assembly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "raw_scaffolds.fasta");
            Assert.That(Canon(core.Assembly.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "core_contigs"))), "misc/assembled_contigs.fasta");
            Assert.That(Canon(core.Assembly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "core_scaffolds"))), "misc/assembled_scaffolds.fasta");
            Assert.That(careful.Domains.GeneClusters.Select(c => (c.Name, c.Sequence)).ToList(), Is.EqualTo(clusters), "gene_clusters.fasta");
            Assert.That(careful.Domains.GeneClusters.Select(c => c.Sequence), Is.EqualTo(core.Domains.GeneClusters.Select(c => c.Sequence)));
        });
    }

    [TestCaseSource(nameof(Cases), new object[] { "libs" })]
    public void ContigLibraries_ThroughTheMainPipeline_EqualRealSpades(string name)
    {
        var row = Row(name);
        var (reads, library) = Dataset(row);
        var type = row.GetProperty("library").GetString() switch
        {
            "trusted-contigs" => SpadesContigLibraryType.Trusted,
            "untrusted-contigs" => SpadesContigLibraryType.Untrusted,
            "pacbio" => SpadesContigLibraryType.PacBio,
            "nanopore" => SpadesContigLibraryType.Nanopore,
            _ => SpadesContigLibraryType.Sanger,
        };
        var k = row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
        var result = AssembleDeBruijnSpades(reads, k, careful: row.GetProperty("careful").GetBoolean(), pairedLibrary: library,
            disableRepeatResolution: row.GetProperty("disable_rr").GetBoolean(), contigLibraries: new[] { new SpadesContigLibrary(Strings(row, "lib"), type) });

        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
    }

    [Test]
    public void Refusals_EqualSpadesPy()
    {
        var lib = new[] { new SpadesContigLibrary(new[] { "ACGTACGTAC" }) };
        var row = Rows.First(r => r.GetProperty("kind").GetString() == "hmm");
        var (reads, library) = Dataset(row);
        Assert.Multiple(() =>
        {
            Assert.That(() => AssembleDeBruijnSpades(Array.Empty<string>(), new[] { 21 }, contigLibraries: lib), NUnit.Framework.Throws.ArgumentException);
            foreach (var mode in new[] { SpadesAssemblyMode.Isolate, SpadesAssemblyMode.Meta, SpadesAssemblyMode.RnaViral, SpadesAssemblyMode.Rna })
                Assert.That(() => AssembleDeBruijnSpadesHmm(reads, new[] { library }, Matcher(row), mode: mode, careful: true), NUnit.Framework.Throws.ArgumentException, mode.ToString());
        });
    }
}
