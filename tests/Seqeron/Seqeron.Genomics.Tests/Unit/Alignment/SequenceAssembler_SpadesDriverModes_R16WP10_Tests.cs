// ASSEMBLY-DBG-001 R16-WP10 (F1390-F1399) - the spades.py driver options the port lacked: `-k auto` (the default k list), `--cov-cutoff`, `--sc`, `--isolate`, `--disable-rr`.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R16-WP10 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: spades_pipeline/{options_storage.py,options_parser.py,stages/spades_stage.py,stages/spades_iteration_stage.py,support.py} and configs/debruijn/{isolate_mode,mda_mode,careful_mode,careful_mda_mode,config,simplification,pe_params}.info
//         of the installed spades 3.15.5, read as text.
// Oracle: tools/review/oracles/B10/spades_modes_real.py (the real spades 3.15.5 binary: spades_r16_modes_real.jsonl; rows carry before_rr.fasta, contigs.fasta, scaffolds.fasta and the K* directories of every option set).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesDriverModes_R16WP10_Tests
{
    private const string Corpus = "spades_r16_modes_real.jsonl";

    private static List<JsonElement> Rows(string kind) =>
        OracleData.ReadRows(Corpus).Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static string Rc(string s) => SequenceAssembler_DeBruijnSpadesR11_Tests.Rc(s);

    private static string Canonical(string s) => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s);

    private static string[] CanonicalSorted(IEnumerable<string> contigs) => contigs.Select(Canonical).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    private static string[] Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();

    /// <summary>The paired library of the row (reads 2j, 2j+1 = a pair), null for a single-end row.</summary>
    private static List<SpadesPairedLibrary> Libs(JsonElement row) => row.GetProperty("paired").GetBoolean() ? SequenceAssembler_DeBruijnSpadesR11_Tests.Libraries(row) : new();

    private static AssemblyResult Assemble(JsonElement row, IReadOnlyList<int>? ks, bool careful = false, SpadesAssemblyMode mode = SpadesAssemblyMode.Default,
        SpadesCoverageCutoff? cutoff = null, SpadesSimplificationOptions? options = null)
    {
        var reads = SequenceAssembler_DeBruijnSpadesR11_Tests.Reads(row);
        var libs = Libs(row);
        return AssembleDeBruijnSpades(reads, ks, null, null, careful, 0, options, libs.Count > 0 ? libs[0] : null, libs.Skip(1).ToList(), mode, cutoff, disableRepeatResolution: true, mismatchCorrection: false);
    }

    private static int[]? RowKs(JsonElement row) => row.GetProperty("ks").ValueKind == JsonValueKind.Null ? null : SequenceAssembler_DeBruijnSpadesR11_Tests.Ks(row);

    // ---- -k auto
    [TestCase(21, new int[0])]
    [TestCase(22, new[] { 21 })]
    [TestCase(33, new[] { 21 })]
    [TestCase(34, new[] { 21, 33 })]
    [TestCase(55, new[] { 21, 33 })]
    [TestCase(56, new[] { 21, 33, 55 })]
    [TestCase(100, new[] { 21, 33, 55 })]
    [TestCase(149, new[] { 21, 33, 55 })]
    [TestCase(150, new[] { 21, 33, 55, 77 })]
    [TestCase(249, new[] { 21, 33, 55, 77 })]
    [TestCase(250, new[] { 21, 33, 55, 77, 99, 127 })]
    [TestCase(1000, new[] { 21, 33, 55, 77, 99, 127 })]
    public void AutoKSizes_FollowTheDriverRule(int readLength, int[] expected)
    {
        Assert.That(SpadesAutoKSizes(readLength).ToArray(), Is.EqualTo(expected));
    }

    [TestCase(50, new[] { 21, 33 })]
    [TestCase(150, new[] { 21, 33, 55 })]
    [TestCase(300, new[] { 21, 33, 55 })]
    public void AutoKSizes_SingleCell_KeepsTheShortList(int readLength, int[] expected)
    {
        Assert.That(SpadesAutoKSizes(readLength, singleCell: true).ToArray(), Is.EqualTo(expected));
    }

    [Test]
    public void DriverKSizes_ExplicitList_DropsKNotSmallerThanTheReadLength()
    {
        Assert.That(SpadesDriverKSizes(new[] { 21, 33, 55 }, 50).ToArray(), Is.EqualTo(new[] { 21, 33 }));
        Assert.That(SpadesDriverKSizes(new[] { 55, 21, 33 }, 100).ToArray(), Is.EqualTo(new[] { 21, 33, 55 }), "sorted");
        Assert.That(SpadesDriverKSizes(new[] { 21, 33, 55 }, 55).ToArray(), Is.EqualTo(new[] { 21, 33 }), "k == RL is dropped (RL <= max(K) -> k < RL)");
        Assert.That(SpadesDriverKSizes(new[] { 21, 77 }, 200).ToArray(), Is.EqualTo(new[] { 21, 77 }), "an explicit list is not widened by the 150 / 250 defaults");
        Assert.That(SpadesDriverKSizes(null, 150).ToArray(), Is.EqualTo(new[] { 21, 33, 55, 77 }));
    }

    [Test]
    public void EstimatedReadLength_IsTheMaximumOfTheFirst10000ReadsOfEveryFile()
    {
        var reads = new List<string> { new('A', 30), new('A', 80), new('A', 31), new('A', 60) };
        Assert.That(SpadesEstimatedReadLength(reads), Is.EqualTo(80), "no library: one single-read file");
        var lib = new SpadesPairedLibrary(200, 10);
        Assert.That(SpadesEstimatedReadLength(reads, new[] { lib }), Is.EqualTo(80));
        var many = Enumerable.Repeat(new string('A', 25), 10000).Append(new string('A', 90)).ToList();
        Assert.That(SpadesEstimatedReadLength(many), Is.EqualTo(25), "only the first 10,000 reads of a file are inspected (support.get_max_reads_length)");
        Assert.That(SpadesEstimatedReadLength(new List<string>()), Is.EqualTo(0));
    }

    [Test]
    public void AutoK_RealRows_ChooseTheKDirectoriesOfTheBinary()
    {
        var rows = Rows("autok");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(24));
        var lengths = new HashSet<int>();
        foreach (var row in rows)
        {
            int rl = row.GetProperty("readLength").GetInt32();
            var reads = SequenceAssembler_DeBruijnSpadesR11_Tests.Reads(row);
            var libs = Libs(row);
            int estimated = SpadesEstimatedReadLength(reads, libs);
            Assert.That(estimated, Is.EqualTo(rl), $"row {row.GetProperty("id").GetInt32()}");
            lengths.Add(rl);
            foreach (var (name, singleCell) in new[] { ("auto", false), ("auto_sc", true) })
            {
                var real = row.GetProperty("runs").GetProperty(name).GetProperty("kdirs").EnumerateArray().Select(x => int.Parse(x.GetString()!.Substring(1))).ToArray();
                Assert.That(SpadesAutoKSizes(estimated, singleCell).ToArray(), Is.EqualTo(real), $"row {row.GetProperty("id").GetInt32()} {name} RL {rl}");
            }
        }

        Assert.That(lengths.Count, Is.GreaterThanOrEqualTo(8), "distinct read lengths");
        Assert.That(lengths.Any(l => l >= 250) && lengths.Any(l => l >= 150 && l < 250) && lengths.Any(l => l < 56), Is.True, "all three regimes of the rule");
    }

    [Test]
    public void AutoK_RealRows_AssembleLikeTheBinary()
    {
        int multi = 0;
        foreach (var row in Rows("autok"))
        {
            var run = row.GetProperty("runs").GetProperty("auto");
            var got = Assemble(row, null);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(CanonicalSorted(Strings(run.GetProperty("beforeRr")))), $"row {row.GetProperty("id").GetInt32()} RL {row.GetProperty("readLength").GetInt32()}");
            var explicitKs = run.GetProperty("kdirs").EnumerateArray().Select(x => int.Parse(x.GetString()!.Substring(1))).ToArray();
            Assert.That(Assemble(row, explicitKs).Contigs.ToArray(), Is.EqualTo(got.Contigs.ToArray()), "kSizes = null is the explicit list of the driver");
            if (explicitKs.Length > 3) multi++;
        }

        Assert.That(multi, Is.GreaterThanOrEqualTo(4), "rows with the long k lists");
    }

    [Test]
    public void AutoK_NoReads_AreAnEmptyAssembly_AndTooShortReadsAreRejected()
    {
        Assert.That(AssembleDeBruijnSpades(new List<string>(), null, disableRepeatResolution: true).Contigs, Is.Empty);
        var tooShort = new List<string> { new('A', 20), new('C', 20) };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(tooShort, null, disableRepeatResolution: true));
    }

    // ---- --careful / --isolate / --sc
    private static string[] RealGraph(JsonElement row, string run) => CanonicalSorted(Strings(row.GetProperty("runs").GetProperty(run).GetProperty("beforeRr")));

    [Test]
    public void Careful_RealRows_MatchTheBinary()
    {
        int rows = 0, differsFromBase = 0;
        foreach (var row in Rows("preset"))
        {
            rows++;
            var expected = RealGraph(row, "careful");
            Assert.That(Assemble(row, RowKs(row), careful: true).Contigs.ToArray(), Is.EqualTo(expected), $"careful row {row.GetProperty("id").GetInt32()}");
            if (!expected.SequenceEqual(RealGraph(row, "base"))) differsFromBase++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(20));
        Assert.That(differsFromBase, Is.GreaterThanOrEqualTo(2), "rows where --careful changes the graph");
    }

    [Test]
    public void Careful_RealRows_InitialCleaningHasNoTipClipperOrEcRemover()
    {
        // careful_mode.info: init_clean.tip_condition "" and ec_condition "": the initial tip clipper and EC remover do not run (the real log of a non-final k lists the self-conjugate remover only).
        // Every row of the corpus is one where the binary's --careful result differs from the same run with the two conditions of simplification.info restored (run careful_init, the earlier behaviour of the port).
        int rows = 0;
        foreach (var row in Rows("careful"))
        {
            rows++;
            int id = row.GetProperty("id").GetInt32();
            var real = RealGraph(row, "careful");
            Assert.That(real, Is.Not.EqualTo(RealGraph(row, "careful_init")), $"row {id} separates the two configurations");
            Assert.That(Assemble(row, RowKs(row), careful: true).Contigs.ToArray(), Is.EqualTo(real), $"careful row {id}");
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(8));
    }

    [Test]
    public void Isolate_RealRows_MatchTheBinary_AndEqualCarefulOfTheGraph()
    {
        int rows = 0, differsFromBase = 0;
        foreach (var row in Rows("preset"))
        {
            rows++;
            var ks = RowKs(row);
            var expected = RealGraph(row, "isolate");
            var got = Assemble(row, ks, mode: SpadesAssemblyMode.Isolate);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(expected), $"isolate row {row.GetProperty("id").GetInt32()}");
            Assert.That(expected, Is.EqualTo(RealGraph(row, "careful")), "isolate_mode.info includes careful_mode.info");
            Assert.That(Assemble(row, ks, careful: true).Contigs.ToArray(), Is.EqualTo(got.Contigs.ToArray()));
            if (!expected.SequenceEqual(RealGraph(row, "base"))) differsFromBase++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(20));
        Assert.That(differsFromBase, Is.GreaterThanOrEqualTo(2));
    }

    [Test]
    public void SingleCell_RealRows_MatchTheBinary()
    {
        int rows = 0, differsFromBase = 0, carefulDiffers = 0;
        foreach (var row in Rows("preset"))
        {
            rows++;
            var ks = RowKs(row);
            var sc = Assemble(row, ks, mode: SpadesAssemblyMode.SingleCell);
            Assert.That(sc.Contigs.ToArray(), Is.EqualTo(RealGraph(row, "sc")), $"sc row {row.GetProperty("id").GetInt32()}");
            var scCareful = Assemble(row, ks, careful: true, mode: SpadesAssemblyMode.SingleCell);
            Assert.That(scCareful.Contigs.ToArray(), Is.EqualTo(RealGraph(row, "sc_careful")), $"sc --careful row {row.GetProperty("id").GetInt32()}");
            if (!RealGraph(row, "sc").SequenceEqual(RealGraph(row, "base"))) differsFromBase++;
            if (!RealGraph(row, "sc_careful").SequenceEqual(RealGraph(row, "sc"))) carefulDiffers++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(20));
        Assert.That(differsFromBase, Is.GreaterThanOrEqualTo(12), "rows where --sc changes the graph");
        Assert.That(carefulDiffers, Is.GreaterThanOrEqualTo(3), "rows where --sc --careful differs from --sc");
    }

    [Test]
    public void Isolate_RejectsCareful_LikeSpadesPy()
    {
        var row = Rows("preset")[0];
        Assert.Throws<ArgumentException>(() => Assemble(row, RowKs(row), careful: true, mode: SpadesAssemblyMode.Isolate));
    }

    // ---- --cov-cutoff
    [Test]
    public void CoverageCutoff_ParsesLikeTheDriver()
    {
        Assert.That(SpadesCoverageCutoff.Parse("off"), Is.EqualTo(SpadesCoverageCutoff.Off));
        Assert.That(SpadesCoverageCutoff.Parse("auto"), Is.EqualTo(SpadesCoverageCutoff.Auto));
        Assert.That(SpadesCoverageCutoff.Parse("4.5").Value, Is.EqualTo(4.5));
        Assert.That(SpadesCoverageCutoff.Parse("4.5").Enabled, Is.True);
        Assert.That(SpadesCoverageCutoff.Off.Enabled, Is.False);
        foreach (string bad in new[] { "0", "-1", "abc", "", "nan", "inf", "Auto" })
            Assert.Throws<ArgumentException>(() => SpadesCoverageCutoff.Parse(bad), bad);
        Assert.Throws<ArgumentOutOfRangeException>(() => SpadesCoverageCutoff.Of(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SpadesCoverageCutoff.Of(double.NaN));
        var applied = SpadesCoverageCutoff.Auto.ApplyTo(new SpadesSimplificationOptions());
        Assert.That((applied.UseCoverageThreshold, applied.CoverageThreshold), Is.EqualTo((true, 0.0)), "coverage_threshold 0.0 for auto");
        var off = SpadesCoverageCutoff.Off.ApplyTo(new SpadesSimplificationOptions { UseCoverageThreshold = true });
        Assert.That(off.UseCoverageThreshold, Is.False);
    }

    [Test]
    public void CoverageCutoff_RealRows_MatchTheBinary()
    {
        int rows = 0, autoDiffers = 0, valueDiffers = 0;
        foreach (var row in Rows("cov"))
        {
            rows++;
            var ks = RowKs(row);
            int id = row.GetProperty("id").GetInt32();
            var value = row.GetProperty("runs").GetProperty("cov_value").GetProperty("args").EnumerateArray().Select(x => x.GetString()!).Last();
            Assert.That(Assemble(row, ks).Contigs.ToArray(), Is.EqualTo(RealGraph(row, "base")), $"base row {id}");
            Assert.That(Assemble(row, ks, cutoff: SpadesCoverageCutoff.Off).Contigs.ToArray(), Is.EqualTo(RealGraph(row, "cov_off")), $"off row {id}");
            Assert.That(Assemble(row, ks, cutoff: SpadesCoverageCutoff.Auto).Contigs.ToArray(), Is.EqualTo(RealGraph(row, "cov_auto")), $"auto row {id}");
            Assert.That(Assemble(row, ks, cutoff: SpadesCoverageCutoff.Parse(value)).Contigs.ToArray(), Is.EqualTo(RealGraph(row, "cov_value")), $"{value} row {id}");
            if (!RealGraph(row, "cov_auto").SequenceEqual(RealGraph(row, "base"))) autoDiffers++;
            if (!RealGraph(row, "cov_value").SequenceEqual(RealGraph(row, "base"))) valueDiffers++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(16));
        Assert.That(autoDiffers, Is.GreaterThanOrEqualTo(6), "rows where --cov-cutoff auto changes the graph");
        Assert.That(valueDiffers, Is.GreaterThanOrEqualTo(6), "rows where --cov-cutoff <value> changes the graph");
    }

    // ---- --disable-rr
    [Test]
    public void DisableRr_RealRows_ContigsAreBeforeRr_AndThereAreNoScaffolds()
    {
        int rows = 0;
        foreach (var row in Rows("norr"))
        {
            rows++;
            var ks = RowKs(row);
            var reads = SequenceAssembler_DeBruijnSpadesR11_Tests.Reads(row);
            var libs = Libs(row);
            var run = row.GetProperty("runs").GetProperty("disable_rr");
            var got = AssembleDeBruijnSpadesPathExtend(reads, ks, libs, disableRepeatResolution: true);
            var real = Strings(run.GetProperty("contigs"));
            // contigs.fasta is before_rr.fasta of the binary; the strand and the order of its records follow the edge ids of spades-core, which differ from the ids of the port for the edges created by the
            // simplification (declared deviation of the edge numbering, R14), so the records are compared as strand-independent sequences
            Assert.That(CanonicalSorted(got.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(real)), $"row {row.GetProperty("id").GetInt32()} contigs.fasta == before_rr.fasta");
            Assert.That(real, Is.EqualTo(Strings(run.GetProperty("beforeRr"))), "the binary writes the same records to contigs.fasta and before_rr.fasta");
            Assert.That(got.Contigs.All(c => c.Edges.Count == 1 && c.Gaps.Count == 1 && c.Gaps[0] == 0), Is.True);
            Assert.That(got.Scaffolds, Is.Empty);
            Assert.That(Strings(run.GetProperty("scaffolds")), Is.Empty, "no scaffolds.fasta");
            var withRr = AssembleDeBruijnSpadesPathExtend(reads, ks, libs);
            Assert.That(CanonicalSorted(withRr.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(Strings(row.GetProperty("runs").GetProperty("base").GetProperty("contigs")))), "the default keeps the repeat resolution");
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(10));
    }
}
