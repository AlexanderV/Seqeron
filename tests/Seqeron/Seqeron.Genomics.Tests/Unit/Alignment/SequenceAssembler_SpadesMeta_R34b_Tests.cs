// ASSEMBLY-DBG-001 R34b (F3300-) - metaSPAdes (spades.py --meta) as SpadesAssemblyMode.Meta.
// Sources (ablab/spades v3.15.5, read as text): configs/debruijn/{mda_mode,meta_mode}.info, projects/spades/{pipeline,second_phase_setup,pair_info_count,repeat_resolving}.cpp,
//   common/stages/{simplification.cpp,simplification_pipeline/graph_simplification.hpp}, common/modules/simplification/{tip_clipper,erroneous_connection_remover}.hpp,
//   common/assembly_graph/graph_support/scaff_supplementary.cpp, common/modules/path_extend/pipeline/{launcher,extenders_logic,launch_support}.
// Oracle: the apt spades 3.15.5 (`spades.py --meta -t 1`): tools/review/oracles/B10/spades_meta_real.py -> TestData/Assembly/spades_r34b_meta_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R34b); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesMeta_R34b_Tests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    // spades_r36_meta_real.jsonl (round 16, spades_r36_sweep.py): communities whose first repeat resolution has no usable library (F4051)
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_r34b_meta_real.jsonl").Concat(OracleData.ReadRows("spades_r36_meta_real.jsonl")).ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealMeta_{n}"));

    private static (List<string> Reads, SpadesPairedLibrary Library) Dataset(JsonElement row)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        var singles = row.TryGetProperty("singles", out _) ? Strings(row, "singles") : new List<string>();
        var library = new SpadesPairedLibrary(300, 25)
        {
            Pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList(),
            SingleReadIndices = Enumerable.Range(reads.Count, singles.Count).ToList(),
        };
        reads.AddRange(singles);
        return (reads, library);
    }

    [TestCaseSource(nameof(Cases))]
    public void EveryStageOutput_EqualsRealSpadesMeta(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        string mode = row.GetProperty("mode").GetString()!;
        var (reads, library) = Dataset(row);
        if (mode == "hammer")
        {
            var corrected = AssembleDeBruijnSpadesCorrectedPaired(Strings(row, "r1"), Strings(row, "q1"), Strings(row, "r2"), Strings(row, "q2"), null,
                new SpadesPairedLibrary(300, 25), hammerOptions: new BayesHammerOptions { QualityOffset = 33 }, mode: SpadesAssemblyMode.Meta);
            Assert.That(Canon(corrected.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
            return;
        }

        var longLibraries = mode == "pacbio" ? new[] { new SpadesContigLibrary(Strings(row, "long"), SpadesContigLibraryType.PacBio) } : null;
        var result = AssembleDeBruijnSpadesPathExtend(reads, null, new[] { library }, mode: SpadesAssemblyMode.Meta, contigLibraries: longLibraries,
            disableRepeatResolution: mode == "disable-rr");
        var info = result.Distances.PairInfo;
        Assert.That(Canon(info.Edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence)), Is.EqualTo(Canon(Strings(row, "before_rr"))), "before_rr.fasta");
        Assert.That(Canon(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "contigs.fasta");
        if (mode == "disable-rr")
        {
            Assert.That(info.FirstPhaseContigs, Is.Empty, "--disable-rr: no two-step repeat resolution");
            return;
        }

        Assert.That(Canon(info.FirstPhaseContigs), Is.EqualTo(Canon(Strings(row, "first_pe"))), "first_pe_contigs.fasta");
        Assert.That(info.ContigLibraries.Count(l => l.FirstPhaseContigs), Is.EqualTo(1), "the PathExtendContigs library of the second phase");
        Assert.That(Canon(result.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "scaffolds.fasta");
    }

    // F3630: distance_estimation.cpp gives the PairInfoImprover of a metagenomic pipeline max size_t instead of max_repeat_length (8000)
    [TestCase("fork900")]
    [TestCase("fork903")]
    public void Meta_RemovesNoContradictionalPairInfo_TheThresholdOfOtherModesIsAnExplicitOption(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var (reads, library) = Dataset(row);
        var meta = SpadesDistanceEstimationOptions.ForMode(SpadesAssemblyMode.Meta);
        var explicitThreshold = AssembleDeBruijnSpadesPathExtend(reads, null, new[] { library }, mode: SpadesAssemblyMode.Meta,
            distanceOptions: meta with { MaxRepeatLength = 8000 });
        Assert.Multiple(() =>
        {
            Assert.That(meta.MaxRepeatLength, Is.EqualTo(int.MaxValue));
            Assert.That(SpadesDistanceEstimationOptions.ForMode(SpadesAssemblyMode.Default).MaxRepeatLength, Is.EqualTo(8000));
            Assert.That(Canon(explicitThreshold.Contigs.Select(c => c.Sequence)), Is.Not.EqualTo(Canon(Strings(row, "contigs"))));
        });
    }

    // F4051: RepeatResolution::run returns before restoring pe_params when the first resolution has no usable library; the second one then runs with prelim_pe
    [TestCase("skipped2031")]
    [TestCase("skipped2038")]
    [TestCase("skipped2042")]
    public void Meta_AfterASkippedFirstResolution_TheSecondKeepsThePreliminarySettings_TheMainPresetIsAnExplicitOption(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var (reads, library) = Dataset(row);
        var result = AssembleDeBruijnSpadesPathExtend(reads, null, new[] { library }, mode: SpadesAssemblyMode.Meta);
        var main = AssembleDeBruijnSpadesPathExtend(reads, null, new[] { library }, mode: SpadesAssemblyMode.Meta,
            pathExtendOptions: SpadesPathExtendOptions.ForMode(SpadesAssemblyMode.Meta) with { KeepPreliminarySettings = false });
        Assert.Multiple(() =>
        {
            Assert.That(result.Distances.PairInfo.PreliminaryRepeatResolutionSkipped, Is.True);
            Assert.That(Canon(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))));
            Assert.That(Canon(main.Contigs.Select(c => c.Sequence)), Is.Not.EqualTo(Canon(Strings(row, "contigs"))));
        });
    }

    // F3120 against the binary (--sc): incoming edges in ascending conjugate-edge id; with ascending edge id the contigs are 158 / 30 / 64 instead of 165 / 30 / 50
    [Test]
    public void SingleCell_IncomingEdgeOrder_SeparatingCase_EqualsRealSpades()
    {
        var row = OracleData.ReadRows("spades_r36_incoming_order_real.jsonl").Single();
        var result = AssembleDeBruijnSpades(Strings(row, "reads"), new[] { row.GetProperty("k").GetInt32() }, mode: SpadesAssemblyMode.SingleCell);
        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))));
    }

    [Test]
    public void Meta_WithAUsableFirstResolution_DoesNotReportASkip()
    {
        var (reads, library) = Dataset(Rows.Single(r => r.GetProperty("name").GetString() == "fork900"));
        Assert.That(AssembleDeBruijnSpadesPairInfo(reads, null, new[] { library }, mode: SpadesAssemblyMode.Meta).PreliminaryRepeatResolutionSkipped, Is.False);
    }

    [Test]
    public void AssembleDeBruijnSpades_Meta_ReturnsTheContigsOfTheMetaPipeline()
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == "small505");
        var (reads, library) = Dataset(row);
        var result = AssembleDeBruijnSpades(reads, null, pairedLibrary: library, mode: SpadesAssemblyMode.Meta);
        Assert.That(Canon(result.Contigs), Is.EqualTo(Canon(Strings(row, "contigs"))));
    }

    [Test]
    public void Meta_KList_IsTheShortList_ForLongReadsToo()
        => Assert.Multiple(() =>
        {
            // options_storage.auto_K_allowed: false with --meta, so 250 bp reads keep -k 21,33,55
            Assert.That(SpadesDriverKSizes(null, 250, singleCell: true), Is.EqualTo(new[] { 21, 33, 55 }));
            var reads = new[] { new string('A', 100) + new string('C', 150), new string('G', 100) + new string('T', 150) };
            var info = AssembleDeBruijnSpadesPairInfo(reads, null, new[] { new SpadesPairedLibrary(300, 25) }, mode: SpadesAssemblyMode.Meta);
            Assert.That(info.Edges.All(e => e.Sequence.Length - e.Length == 55), Is.True, "the last k is 55");
        });

    [Test]
    public void Meta_InputRestrictions_AreThoseOfSpadesPy()
    {
        var reads = new[] { "ACGTACGTTGCAACGTAGGTCAGT", "TTGCAACGTAGGTCAGTACGTACG", "GGCATCAGGATTACAGGCATTACA" };
        var one = new[] { new SpadesPairedLibrary(300, 25) { Pairs = new[] { (0, 1) }, SingleReadIndices = new[] { 2 } } };
        void Refused(Action action) => Assert.That(action, NUnit.Framework.Throws.InstanceOf<ArgumentException>());
        Assert.Multiple(() =>
        {
            Refused(() => AssembleDeBruijnSpades(reads, new[] { 21 }, mode: SpadesAssemblyMode.Meta));                                         // no paired-end library
            Refused(() => AssembleDeBruijnSpades(reads, new[] { 21 }, careful: true, pairedLibrary: one[0], mode: SpadesAssemblyMode.Meta));
            Refused(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: one[0], mode: SpadesAssemblyMode.Meta, mismatchCorrection: true));
            Refused(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: one[0], mode: SpadesAssemblyMode.Meta, coverageCutoff: SpadesCoverageCutoff.Auto));
            Refused(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: one[0], additionalPairedLibraries: one, mode: SpadesAssemblyMode.Meta));
            Refused(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, one, mode: SpadesAssemblyMode.Meta,
                contigLibraries: new[] { new SpadesContigLibrary(new[] { reads[0] }, SpadesContigLibraryType.Trusted), new SpadesContigLibrary(new[] { reads[0] }, SpadesContigLibraryType.Untrusted) }));
            // one further library of another kind is accepted (spades.py --meta with --trusted-contigs exits 0), also on a graph without edges (F5900: it used to fail with an index error)
            Assert.That(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, one, mode: SpadesAssemblyMode.Meta,
                contigLibraries: new[] { new SpadesContigLibrary(new[] { reads[0] }, SpadesContigLibraryType.Trusted) }), NUnit.Framework.Throws.Nothing);
        });
    }

    [Test]
    public void MetaPresets_AreTheValuesOfMetaModeInfo()
    {
        var simp = SpadesSimplificationOptions.ForMode(SpadesAssemblyMode.Meta);
        var pair = SpadesPairInfoOptions.ForMode(SpadesAssemblyMode.Meta);
        var pe = SpadesPathExtendOptions.ForMode(SpadesAssemblyMode.Meta);
        Assert.Multiple(() =>
        {
            Assert.That(simp.FinalTipClipperCondition, Is.EqualTo("{ lb 500, rctc 0.4 } { lb 850, rctc 0.2 }"));
            Assert.That((simp.RelativeEdgeDisconnector, simp.RelativeEdgeDisconnectorDiffMultiplier, simp.RelativeEdgeDisconnectorUnconditionalMultiplier), Is.EqualTo((true, 10.0, 50.0)));
            Assert.That((simp.RelativeCoverageComponentRemover, simp.RelativeCoverageComponentMaxVertexCount, simp.RelativeCoverageComponentMaxCoverageCoefficient), Is.EqualTo((true, 100, -1.0)));
            Assert.That((simp.ComplexTipClipper, simp.ComplexBulgeRemover, simp.FinalBulgeRemover, simp.HiddenEcRemover), Is.EqualTo((true, true, true, false)));
            Assert.That((pair.RawFilterThreshold, pair.MinEdgeLengthForInsertSize, pair.BoundByN50), Is.EqualTo((1, 900, false)));
            Assert.That((pe.SingleThreshold, pe.WeightThreshold, pe.MaxRepeatLength, pe.MaxPathDifference), Is.EqualTo((0.3, 0.6, 1000000, (long?)0)));
            Assert.That((pe.UnevenDepth, pe.UseCoordinatedCoverage, pe.CoordinatedCoverageMinPathLength, pe.OverlapRemovalCutAll), Is.EqualTo((true, true, 10000, true)));
            Assert.That(pe.PacBioLongReads, Is.EqualTo(new SpadesLongReadsOptions(1.9, 20.0, 10.0, 1000)));
            Assert.That(SpadesPairInfoOptions.ForMode(SpadesAssemblyMode.Default).BoundByN50, Is.True, "the default mode is unchanged");
        });
    }
}
