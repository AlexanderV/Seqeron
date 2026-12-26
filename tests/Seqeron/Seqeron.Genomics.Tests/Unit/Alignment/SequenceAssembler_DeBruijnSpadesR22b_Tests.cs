// ASSEMBLY-DBG-001 R22b (F1840-F1869, F2120-F2139) - SPAdes leftovers (real spades 3.15.5 as oracle).
//  F1840: use_coordinated_coverage (MakeCoordCoverageExtender: CoverageAwareIdealInfoProvider, IdealBasedExtensionChooser joined with the CoordinatedCoverageExtensionChooser).
//  F1841: a real row where the SSW (local alignment) gap joiner and the Hamming joiner of CompositeGapAnalyzer differ (closes F1312).
//  F1842: spades.py rejects a dataset whose only libraries are --mp (and the driver options --phred-offset / --only-error-correction / --tmp-dir).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R22b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/path_extend/{pipeline/{launcher.cpp,extenders_logic.cpp},extension_chooser.hpp,weight_counter.hpp,path_extenders.cpp},
//         common/assembly_graph/components/graph_component.hpp, common/assembly_graph/paths/bidirectional_path.hpp), read as text.
// Oracle: the real spades 3.15.5 binary (spades_gapjoin_real.py, spades_hammer_modes_real.py, tools/review/oracles/B10/spades_coord_real.py: `spades.py --only-assembler -t 1`, then `spades-core` again on the patched
//         K*/configs/pe_params.info with use_coordinated_coverage true). Rows: a short repeat (140-290 bases) between long flanks of different coverage, one paired library whose insert does not span the repeat.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR22b_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    private static List<string> Want(System.Text.Json.JsonElement row, string variant, string what)
        => CanonicalSorted(row.GetProperty("variants").GetProperty(variant).GetProperty(what).EnumerateArray().Select(x => x.GetString()!));

    private static List<string> WantTop(System.Text.Json.JsonElement row, string variant, string what)
        => CanonicalSorted(row.GetProperty(variant).GetProperty(what).EnumerateArray().Select(x => x.GetString()!));

    [Test]
    public void CoordinatedCoverage_RealBinaryRows_ContigsAndScaffoldsEqual_AndTheOptionChangesRows()
    {
        int rows = 0, changed = 0, multiRepeat = 0;
        foreach (var row in R11.ResourceRows("spades_r22b_coord_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()}, seed corpus)";
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, KmerIndexOptions);
            var baseRes = ExtendSpadesPaths(dist);
            var coord = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { UseCoordinatedCoverage = true });
            Assert.That(CanonicalSorted(baseRes.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want(row, "base", "contigs")), id + " base contigs");
            Assert.That(CanonicalSorted(baseRes.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want(row, "base", "scaffolds")), id + " base scaffolds");
            Assert.That(CanonicalSorted(coord.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want(row, "coord", "contigs")), id + " coord contigs");
            Assert.That(CanonicalSorted(coord.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want(row, "coord", "scaffolds")), id + " coord scaffolds");
            if (!Want(row, "base", "contigs").SequenceEqual(Want(row, "coord", "contigs")) || !Want(row, "base", "scaffolds").SequenceEqual(Want(row, "coord", "scaffolds"))) changed++;
            if (row.GetProperty("mode").GetString() == "multi") multiRepeat++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(changed, Is.GreaterThanOrEqualTo(40), "corpus guard: rows where the real binary output changes with use_coordinated_coverage");
        Assert.That(multiRepeat, Is.GreaterThanOrEqualTo(10), "corpus guard: two- and three-copy rows");
    }

    [Test]
    public void CoordinatedCoverage_Defaults_AreThoseOfPeParamsInfo()
    {
        var o = new SpadesPathExtendOptions();
        Assert.That(o.UseCoordinatedCoverage, Is.False, "use_coordinated_coverage false");
        Assert.That(o.CoordinatedCoverageMaxEdgeLength, Is.EqualTo(300));
        Assert.That(o.CoordinatedCoverageDelta, Is.EqualTo(0.5));
        Assert.That(o.CoordinatedCoverageMinPathLength, Is.EqualTo(1000));
    }

    // ------------------------------------------------------------------ F1841: SSW against Hamming
    [Test]
    public void GapJoiner_SswAgainstHamming_RealBinaryRows_ScaffoldsEqual_AndTheJoinersDiffer()
    {
        int rows = 0, differ = 0;
        foreach (var row in R11.ResourceRows("spades_r22b_gapjoin_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} (overlap {row.GetProperty("overlap").GetInt32()}, indel {row.GetProperty("indel").GetInt32()})";
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, KmerIndexOptions);
            var withSsw = ExtendSpadesPaths(dist);
            var hammingOnly = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { UseLocalAlignmentGapJoiner = false });
            Assert.That(CanonicalSorted(withSsw.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(WantTop(row, "base", "scaffolds")), id + " SSW scaffolds");
            Assert.That(CanonicalSorted(withSsw.Contigs.Select(c => c.Sequence)), Is.EqualTo(WantTop(row, "base", "contigs")), id + " SSW contigs");
            Assert.That(CanonicalSorted(hammingOnly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(WantTop(row, "nola", "scaffolds")), id + " Hamming scaffolds");
            Assert.That(CanonicalSorted(hammingOnly.Contigs.Select(c => c.Sequence)), Is.EqualTo(WantTop(row, "nola", "contigs")), id + " Hamming contigs");
            if (!WantTop(row, "base", "scaffolds").SequenceEqual(WantTop(row, "nola", "scaffolds"))) differ++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(differ, Is.GreaterThanOrEqualTo(30), "corpus guard: rows where the real scaffolds differ between the two joiners");
    }

    // ------------------------------------------------------------------ F1842: driver options
    private sealed record HammerLib(string Kind, List<(string S, string Q)[]> Recs);

    private static List<HammerLib> HammerLibs(System.Text.Json.JsonElement row)
        => row.GetProperty("libs").EnumerateArray().Select(l => new HammerLib(l.GetProperty("kind").GetString()!,
            l.GetProperty("recs").EnumerateArray().Select(rec => rec.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToArray()).ToList())).ToList();

    private static string Shift(string q, int delta) => new(q.Select(c => (char)(c + delta)).ToArray());

    private static BayesHammerLibrary ToHammerLibrary(HammerLib l, int delta)
        => l.Kind == "pe"
            ? new BayesHammerLibrary(l.Recs.Select(r => r[0].S).ToList(), l.Recs.Select(r => (string?)Shift(r[0].Q, delta)).ToList(), l.Recs.Select(r => r[1].S).ToList(), l.Recs.Select(r => (string?)Shift(r[1].Q, delta)).ToList())
            : new BayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, l.Recs.Select(r => r[0].S).ToList(), l.Recs.Select(r => (string?)Shift(r[0].Q, delta)).ToList());

    private static List<string> CorrectedReads(IReadOnlyList<BayesHammerResult> results)
        => results.SelectMany(r => r.PaddedLeftReads.Concat(r.PaddedRightReads).Concat(r.PaddedSingleReads)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> BaseCorrected(System.Text.Json.JsonElement row)
        => row.GetProperty("base").GetProperty("corrected").EnumerateObject().SelectMany(p => p.Value.EnumerateArray().Select(x => x[1].GetString()!)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static string Sha(IEnumerable<string> sortedReads)
        => Convert.ToHexString(System.Security.Cryptography.SHA256.HashData(System.Text.Encoding.UTF8.GetBytes(string.Join("\n", sortedReads)))).ToLowerInvariant();

    private static string RealSha(System.Text.Json.JsonElement row, string variant) => row.GetProperty(variant).GetProperty("correctedSha").GetString()!;

    [Test]
    public void PhredOffset_OnlyErrorCorrection_TmpDir_RealBinaryRows()
    {
        int rows = 0, changedByOffsetMisuse = 0;
        foreach (var row in R11.ResourceRows("spades_r22b_hammer_modes_real.jsonl").Where(r => !r.TryGetProperty("kind", out _)))
        {
            var libs = HammerLibs(row);
            string id = $"row {row.GetProperty("id").GetInt32()}";
            var wantBase = BaseCorrected(row);
            string baseSha = Sha(wantBase);
            // --phred-offset 33 (the reference), 64 and 40 (spades.py accepts any offset), and the offset determined from the qualities (no --phred-offset)
            Assert.That(Sha(CorrectedReads(CorrectReadsBayesHammerLibraries(libs.Select(l => ToHammerLibrary(l, 0)).ToList(), new BayesHammerOptions { QualityOffset = 33 }))), Is.EqualTo(baseSha), id + " offset 33");
            Assert.That(RealSha(row, "p64"), Is.EqualTo(baseSha), id + " real: offset 64 of the shifted qualities equals offset 33");
            Assert.That(Sha(CorrectedReads(CorrectReadsBayesHammerLibraries(libs.Select(l => ToHammerLibrary(l, 31)).ToList(), new BayesHammerOptions { QualityOffset = 64 }))), Is.EqualTo(RealSha(row, "p64")), id + " offset 64");
            Assert.That(Sha(CorrectedReads(CorrectReadsBayesHammerLibraries(libs.Select(l => ToHammerLibrary(l, 31)).ToList(), new BayesHammerOptions()))), Is.EqualTo(RealSha(row, "p64auto")), id + " offset determined");
            Assert.That(Sha(CorrectedReads(CorrectReadsBayesHammerLibraries(libs.Select(l => ToHammerLibrary(l, 7)).ToList(), new BayesHammerOptions { QualityOffset = 40 }))), Is.EqualTo(RealSha(row, "p40")), id + " offset 40");
            // --only-error-correction: the corrected reads of the same hammer run and no assembly output; --tmp-dir changes nothing
            Assert.That(RealSha(row, "oec"), Is.EqualTo(baseSha), id + " real: only-error-correction corrected reads");
            Assert.That(row.GetProperty("oec").GetProperty("contigs_exist").GetBoolean(), Is.False, id + " real: no contigs");
            Assert.That(row.GetProperty("oec").GetProperty("assembly_dirs").GetArrayLength(), Is.EqualTo(0), id + " real: no K* directory");
            Assert.That(RealSha(row, "tmp"), Is.EqualTo(baseSha), id + " real: tmp-dir corrected reads");
            Assert.That(row.GetProperty("tmp").GetProperty("before_rr").GetRawText(), Is.EqualTo(row.GetProperty("base").GetProperty("before_rr").GetRawText()), id + " real: tmp-dir before_rr");
            // a wrong offset changes the correction (the qualities of the shifted reads read 31 lower): the option is not a no-op
            if (Sha(CorrectedReads(CorrectReadsBayesHammerLibraries(libs.Select(l => ToHammerLibrary(l, 31)).ToList(), new BayesHammerOptions { QualityOffset = 33 }))) != baseSha) changedByOffsetMisuse++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(changedByOffsetMisuse, Is.GreaterThanOrEqualTo(10), "corpus guard: the offset matters");
    }

    [Test]
    public void MatePairsAlone_AreRejectedLikeSpadesPy_AndOtherCombinationsAreNot()
    {
        var reject = R11.ResourceRows("spades_r22b_hammer_modes_real.jsonl").Where(r => r.TryGetProperty("kind", out _)).ToDictionary(r => r.GetProperty("name").GetString()!);
        Assert.That(reject["mp_alone"].GetProperty("rc").GetInt32(), Is.EqualTo(255));
        Assert.That(reject["mp_alone"].GetProperty("error").GetString(), Does.Contain("you should specify at least one unpaired, paired-end, or high-quality mate-pairs library"));
        Assert.That(reject["hqmp_alone"].GetProperty("rc").GetInt32(), Is.EqualTo(0), "real: an hq-mate-pair library alone is accepted");
        Assert.That(reject["mp_and_pe"].GetProperty("rc").GetInt32(), Is.EqualTo(0), "real: --mp with --pe");
        Assert.That(reject["mp_and_single"].GetProperty("rc").GetInt32(), Is.EqualTo(0), "real: --mp with -s");
        Assert.That(reject["oec_with_only_assembler"].GetProperty("error").GetString(), Does.Contain("you cannot specify --only-error-correction and --only-assembler simultaneously"));
        Assert.That(reject["phred40_accepted"].GetProperty("rc").GetInt32(), Is.EqualTo(0), "real: --phred-offset 40 is accepted");

        var rng = new Random(5);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 40).Select(_ => Rand(60)).ToList();
        var mate = new SpadesPairedLibrary(2000, 100, SpadesLibraryOrientation.ReverseForward, null, SpadesLibraryType.MatePairs);
        var ex = Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, new[] { mate }))!;
        Assert.That(ex.Message, Does.Contain("you should specify at least one unpaired, paired-end, or high-quality mate-pairs library"));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, new[] { 21 }, null, null, false, 0, null, mate));
        // (random reads of coverage 1: bounds supplied, the coverage model would abort, F3900)
        // reads outside the --mp library are unpaired reads of the dataset: accepted by spades.py, so not rejected here
        var half = new SpadesPairedLibrary(2000, 100, SpadesLibraryOrientation.ReverseForward, Enumerable.Range(0, 10).Select(i => (2 * i, 2 * i + 1)).ToList(), SpadesLibraryType.MatePairs);
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, new[] { 21 }, 0.0, 0.0, false, 0, null, half));
        var pe = new SpadesPairedLibrary(300, 20);
        var hq = new SpadesPairedLibrary(2000, 100, SpadesLibraryOrientation.ReverseForward, Enumerable.Range(10, 5).Select(i => (2 * i, 2 * i + 1)).ToList(), SpadesLibraryType.HighQualityMatePairs);
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, new[] { 21 }, 0.0, 0.0, false, 0, null, hq));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, new[] { 21 }, 0.0, 0.0, false, 0, null, pe));
    }

    // ------------------------------------------------------------------ F1843: --sc with hq-mate-pair libraries (scaffolding_mode old)
    [Test]
    public void SingleCell_WithHqMatePairs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual()
    {
        SingleCellMateRows();
    }

    private static void SingleCellMateRows()
    {
        int rows = 0, withMate = 0;
        var bad = new List<int>();
        foreach (var row in R11.ResourceRows("spades_r22b_scmp_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()})";
            var libs = R11.Libraries(row).Zip(row.GetProperty("libs").EnumerateArray(), (l, j) =>
                j.GetProperty("type").GetString() == "hqmp" ? l with { Type = SpadesLibraryType.HighQualityMatePairs } : l).ToList();
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), libs, mode: SpadesAssemblyMode.SingleCell);
            bool beforeRr = CanonicalSorted(res.Distances.PairInfo.Assembly.Contigs).SequenceEqual(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!)));
            bool contigs = CanonicalSorted(res.Contigs.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!)));
            bool scaffolds = CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!)));
            Assert.That(beforeRr, Is.True, id + " before_rr");
            if (!(contigs && scaffolds)) bad.Add(row.GetProperty("id").GetInt32());
            Assert.That(res.UniqueEdgeStorages, Is.Empty, id + ": scaffolding_mode old builds no unique-edge storage");
            rows++;
            if (libs.Any(l => l.Type == SpadesLibraryType.HighQualityMatePairs)) withMate++;
        }

        TestContext.Out.WriteLine($"rows {rows} mismatches {bad.Count}: {string.Join(", ", bad)}");
        Assert.That(bad, Is.Empty, "rows whose contigs / scaffolds differ from the real binary");
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(withMate, Is.EqualTo(rows));
    }

    // ------------------------------------------------------------------ F1844: --sc with trusted-contig libraries
    [Test]
    public void SingleCell_WithTrustedContigs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual()
    {
        int rows = 0, joinedByContigs = 0;
        var bad = new List<string>();
        var modes = new Dictionary<string, int>();
        foreach (var row in R11.ResourceRows("spades_r22b_sclong_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()})";
            var libs = new[] { new SpadesContigLibrary(SequenceAssembler_DeBruijnSpadesR19a_Tests.Contigs(row)) };
            var res = AssembleDeBruijnSpadesPathExtend(SequenceAssembler_DeBruijnSpadesR19a_Tests.Reads(row), R11.Ks(row), SequenceAssembler_DeBruijnSpadesR19a_Tests.Libs(row), mode: SpadesAssemblyMode.SingleCell, contigLibraries: libs);
            List<string> Row(string name) => CanonicalSorted(row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!));
            bool beforeRr = CanonicalSorted(res.Distances.PairInfo.Assembly.Contigs).SequenceEqual(Row("beforeRr"));
            bool contigs = CanonicalSorted(res.Contigs.Select(c => c.Sequence)).SequenceEqual(Row("contigs"));
            bool scaffolds = CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)).SequenceEqual(Row("scaffolds"));
            if (!(beforeRr && contigs && scaffolds)) bad.Add($"{id}: before_rr {beforeRr} contigs {contigs} scaffolds {scaffolds}");
            Assert.That(res.UniqueEdgeStorages, Is.Empty, id + ": scaffolding_mode old builds no unique-edge storage (no long-read scaffolding)");
            var withoutContigs = AssembleDeBruijnSpadesPathExtend(SequenceAssembler_DeBruijnSpadesR19a_Tests.Reads(row), R11.Ks(row), SequenceAssembler_DeBruijnSpadesR19a_Tests.Libs(row), mode: SpadesAssemblyMode.SingleCell);
            if (!CanonicalSorted(withoutContigs.Contigs.Select(c => c.Sequence)).SequenceEqual(Row("contigs"))) joinedByContigs++;
            string mode = row.GetProperty("mode").GetString()!;
            modes[mode] = modes.GetValueOrDefault(mode) + 1;
            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows} ({string.Join(", ", modes.Select(kv => $"{kv.Key} {kv.Value}"))}); the contig library changes the contigs of {joinedByContigs}; mismatches {bad.Count}\n" + string.Join("\n", bad));
        Assert.That(bad, Is.Empty);
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(joinedByContigs, Is.GreaterThanOrEqualTo(10), "corpus guard: the trusted contigs change the real --sc result on some rows");
    }

    // ------------------------------------------------------------------ F1846 / F1847: crafted graphs
    [Test]
    public void CoverageLoopEstimator_ZeroFlankingCoverage_ReportsNoLoop_LikeTheCastOfInfinity()
    {
        // path ... I F with the loop F -> B -> F and the exit X; the flanking coverage of I and X is 0 so the average is 0: coverage / 0 = inf (nan for 0 / 0), and (size_t) inf is 0 on x86-64
        // (a compiled copy of std::max(0.0, std::min(fwd - 1.0, back)) cast to size_t prints 0 at -O0 and -O2): the estimator answers 0, so CombinedLoopEstimator keeps the paired-info count
        var g = SequenceAssembler_DeBruijnSpadesR15c_Tests.Build(out var id,
            ("I", SequenceAssembler_DeBruijnSpadesR15c_Tests.V0, SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, 1500, 0.0),
            ("F", SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, 300, 10.0),
            ("B", SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, 300, 5.0),
            ("X", SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, SequenceAssembler_DeBruijnSpadesR15c_Tests.V3, 1500, 0.0));
        var path = new PeCore.PePath(g);
        path.PushBack(id["I"]);
        path.PushBack(id["F"]);
        Assert.That(new PeExtend.CoverageLoopEstimator(g).Estimate(path, id["B"], id["X"]), Is.EqualTo(0));
    }

    [Test]
    public void CoverageLoopEstimator_NonZeroFlankingCoverage_CountsTheCycles()
    {
        var g = SequenceAssembler_DeBruijnSpadesR15c_Tests.Build(out var id,
            ("I", SequenceAssembler_DeBruijnSpadesR15c_Tests.V0, SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, 1500, 10.0),
            ("F", SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, 300, 30.0),
            ("B", SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, SequenceAssembler_DeBruijnSpadesR15c_Tests.V1, 300, 20.0),
            ("X", SequenceAssembler_DeBruijnSpadesR15c_Tests.V2, SequenceAssembler_DeBruijnSpadesR15c_Tests.V3, 1500, 10.0));
        var path = new PeCore.PePath(g);
        path.PushBack(id["I"]);
        path.PushBack(id["F"]);
        // average flanking coverage 10: fwd_count 3, back_count 2 -> round(max(0, min(3 - 1, 2))) = 2 cycles
        Assert.That(new PeExtend.CoverageLoopEstimator(g).Estimate(path, id["B"], id["X"]), Is.EqualTo(2));
    }

    // ------------------------------------------------------------------ F1845: the thread chunks of FillMissing (-t 1 against -t 16)
    [Test]
    public void ThreadChunks_RealBinary_T1AgainstT16_ImproverCountersEqual_AndOnlyTheEdgeIdsDiffer()
    {
        int rows = 0, orderOnly = 0, content = 0, identical = 0;
        var contentRows = new List<System.Text.Json.JsonElement>();
        var orderRows = new List<System.Text.Json.JsonElement>();
        foreach (var row in R11.ResourceRows("spades_r22b_threads_real.jsonl"))
        {
            var t1 = row.GetProperty("t1");
            var t16 = row.GetProperty("t16");
            string id = $"row {row.GetProperty("id").GetInt32()}";
            Assert.That(t16.GetProperty("improver").GetRawText(), Is.EqualTo(t1.GetProperty("improver").GetRawText()), id + ": 'Paired info stats: missing / contradictional' of both PairInfoImprover passes");
            List<string> Set(System.Text.Json.JsonElement run, string name) => CanonicalSorted(run.GetProperty(name).EnumerateArray().Select(x => x.GetString()!));
            bool sameContent = Set(t1, "before_rr").SequenceEqual(Set(t16, "before_rr")) && Set(t1, "contigs").SequenceEqual(Set(t16, "contigs")) && Set(t1, "scaffolds").SequenceEqual(Set(t16, "scaffolds"));
            bool sameText = t1.GetRawText() == t16.GetRawText();
            if (sameText) identical++;
            else if (sameContent) { orderOnly++; orderRows.Add(row); }
            else
            {
                content++;
                contentRows.Add(row);
                Assert.That(t16.GetProperty("index").GetRawText(), Is.Not.EqualTo(t1.GetProperty("index").GetRawText()), id + ": a content difference comes with another clustered-index size (edge ids reach the counting Bloom filter of the raw-pair filter, F1402)");
            }

            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows}: identical {identical}, only the order of the sequences / the edge numbering differs {orderOnly}, content differs {content}");
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(content, Is.LessThanOrEqualTo(2), "-t 16 changes the content of at most the rows where the Bloom filter collides on other ids");
        Assert.That(orderOnly + content, Is.GreaterThanOrEqualTo(30), "corpus guard: rows that differ at all between -t 1 and -t 16");

        // the port (10 k-mer index segments = -t 1) equals the real -t 1 run on the content row and on 8 order-only rows
        var options = new SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };
        foreach (var row in contentRows.Concat(orderRows.Take(8)))
        {
            string id = $"row {row.GetProperty("id").GetInt32()}";
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), options: options);
            var t1 = row.GetProperty("t1");
            Assert.That(CanonicalSorted(res.Distances.PairInfo.Assembly.Contigs), Is.EqualTo(CanonicalSorted(t1.GetProperty("before_rr").EnumerateArray().Select(x => x.GetString()!))), id + " -t 1 before_rr");
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(t1.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))), id + " -t 1 contigs");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(t1.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!))), id + " -t 1 scaffolds");
        }

        // F1845 (open, 1 row of 110): the real -t 16 run keeps 20 points in the clustered index where -t 1 keeps 18 and joins two contigs; the port with the 160 k-mer index segments of -t 16 still gives the -t 1 result,
        // so the thread count reaches the raw-pair filter in a way that is not modelled (the improver counters, i.e. FillMissing, are equal): this assertion flips deliberately when it is found
        var contentRow = contentRows.Single();
        var at16 = AssembleDeBruijnSpadesPathExtend(R11.Reads(contentRow), R11.Ks(contentRow), R11.Libraries(contentRow), options: options with { KmerIndexSegments = 160 });
        Assert.That(CanonicalSorted(at16.Contigs.Select(c => c.Sequence)), Is.Not.EqualTo(CanonicalSorted(contentRow.GetProperty("t16").GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))), "F1845 open: the real -t 16 contigs of this row are not reproduced");
        Assert.That(CanonicalSorted(at16.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(contentRow.GetProperty("t1").GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))));
    }

    // ------------------------------------------------------------------ F1848: RemoveContradictional on crafted graphs (B23)
    [Test]
    public void RemoveContradictional_CraftedGraphs_MatchTranscription()
    {
        // the real log never fires ContradictionalRemover on generated assemblies (every "Paired info stats" line says contradictional = 0 on 500+ rows); random graphs of spades_de_oracle.py `synth`
        // (any topology: loops, gaps, self-conjugate edges, edges of 8000+ bases; raw paired points near true path lengths or random) fire it on 8 % of the rows: those rows, with the whole stage compared
        int rows = 0, contradictionalPoints = 0, bothPasses = 0;
        foreach (var row in R11.ResourceRows("spades_r22b_de_contra_oracle.jsonl"))
        {
            var info = SequenceAssembler_DeBruijnSpadesR13_Tests.BuildRow(row);
            var got = EstimateSpadesDistances(info).Libraries.Single();
            var exp = row.GetProperty("expected");
            string where = $"row {row.GetProperty("id").GetInt32()}";
            var imp = exp.GetProperty("improver").EnumerateArray().Select(x => (x[0].GetInt32(), x[1].GetInt32())).ToArray();
            Assert.That(got.ImproverStats.ToArray(), Is.EqualTo(imp), where + " improver stats (missing, contradictional) of both passes");
            Assert.That(got.ClusteredIndexSize, Is.EqualTo(exp.GetProperty("clusteredSize").GetInt32()), where + " clustered size");
            SequenceAssembler_DeBruijnSpadesR13_Tests.AssertPoints(got.Clustered, exp.GetProperty("clustered"), 1e-6, where + " clustered");
            SequenceAssembler_DeBruijnSpadesR13_Tests.AssertPoints(got.Scaffolding, exp.GetProperty("scaffolding"), 1e-6, where + " scaffolding");
            Assert.That(imp.Any(x => x.Item2 > 0), Is.True, where + ": the corpus keeps rows that fire RemoveContradictional");
            contradictionalPoints += imp.Sum(x => x.Item2);
            if (imp.All(x => x.Item2 > 0)) bothPasses++;
            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows}, contradictional points removed {contradictionalPoints}, rows where both passes remove some {bothPasses}");
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(contradictionalPoints, Is.GreaterThanOrEqualTo(150));
    }
}
