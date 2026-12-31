// EPIGEN-CHROM-001 — ChromHMM BinarizeBed / BinarizeBam, MergeBinary, ConvertGeneTable, StatePruning, EvalSubset
// Evidence: docs/Evidence/EPIGEN-CHROM-001-Evidence.md (B15 R2-A4, F77-F81 in docs/Validation/review-2026-09/B15.md)
// Oracle: ChromHMM.jar v1.28 (Ernst & Kellis, unmodified, github.com/jernst98/ChromHMM) run on the synthetic inputs of
//         TestData/Epigenetics/ChromHmmPrep (generator chromhmm_prep_simulate.py, commands jar_commands.txt); jar_oracle.txt holds
//         the jar's output files verbatim, one block "##### scenario/kind/file" each. Every comparison is byte-for-byte.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Analyzer = EpigeneticsAnalyzer;
using ChromHmmModel = EpigeneticsAnalyzer.ChromHmmModel;
using Length = EpigeneticsAnalyzer.ChromHmmChromosomeLength;
using ReadOptions = EpigeneticsAnalyzer.ChromHmmBinarizeReadsOptions;

[TestFixture]
public class EpigeneticsAnalyzer_ChromHmmPrep_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Epigenetics.ChromHmmPrep.";

    private static string Input(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_ChromHmmPrep_Tests).Assembly.GetManifestResourceStream(Resource + name)
            ?? throw new FileNotFoundException(name);
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Replace("\r", "");
    }

    private static readonly Lazy<Dictionary<string, string>> Oracle = new(() =>
    {
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (string block in Input("jar_oracle.txt").Split("##### ", StringSplitOptions.RemoveEmptyEntries))
        {
            int eol = block.IndexOf('\n');
            map[block[..eol]] = block[(eol + 1)..];
        }

        return map;
    });

    /// <summary>The oracle files under <c>prefix/</c>: relative name → text.</summary>
    private static Dictionary<string, string> Under(string prefix) => Oracle.Value
        .Where(kv => kv.Key.StartsWith(prefix + "/", StringComparison.Ordinal))
        .ToDictionary(kv => kv.Key[(prefix.Length + 1)..], kv => kv.Value, StringComparer.Ordinal);

    private static List<Length> Lengths() => Input("chromlengths.txt").Split('\n', StringSplitOptions.RemoveEmptyEntries)
        .Select(l => l.Split('\t')).Select(t => new Length(t[0], int.Parse(t[1], CultureInfo.InvariantCulture))).ToList();

    private static Dictionary<string, string> ReadFiles(string table) => Input(table).Split('\n', StringSplitOptions.RemoveEmptyEntries)
        .SelectMany(l => l.Split('\t').Skip(2)).Distinct()
        .ToDictionary(f => f, Input, StringComparer.Ordinal);

    // ---------------------------------------------------------------------------------------------------------------
    // BinarizeBed / BinarizeBam: byte-equal to the jar (binary, -t signal and -o control files)
    // ---------------------------------------------------------------------------------------------------------------

    private static TestCaseData Case(string name, string table, ReadOptions options, bool sam = false, int rows = 0)
        => new TestCaseData(name, table, options, sam, rows).SetName(name);

    private static IEnumerable<TestCaseData> BinarizeCases()
    {
        yield return Case("s1_nocontrol", "table_nocontrol.txt", new());
        yield return Case("s2_single_control", "table_single_control.txt", new());
        yield return Case("s3_matched_control", "table_matched_control.txt", new());
        yield return Case("s4_opts", "table_nocontrol.txt", new()
        {
            BinSize = 100, Shift = 50, OffsetStart = 1, OffsetEnd = 2, PoissonThreshold = 0.001, FoldThreshold = 2.5,
            SignalThreshold = 4, StrictThreshold = true
        });
        yield return Case("s5_ctl_opts", "table_matched_control.txt",
            new() { ControlFlankWidth = 3, ControlPseudocount = 2, PoissonThreshold = 0.01, FoldThreshold = 1.5 });
        yield return Case("s5b_ctl_single_opts", "table_single_control.txt", new()
        {
            ControlFlankWidth = 2, ControlPseudocount = 0, PoissonThreshold = 0.05, SignalThreshold = 3, StrictThreshold = true
        });
        yield return Case("s6_colfields", "table_colfields.txt", new() { ColumnFields = "0,1,2,3" });
        yield return Case("s7_center", "table_nocontrol.txt", new() { Center = true });
        yield return Case("s8_peaks", "table_peaks.txt", new() { Peaks = true });
        yield return Case("s8b_peaks_off", "table_peaks.txt", new() { Peaks = true, BinSize = 150, OffsetStart = 3, OffsetEnd = 5 });
        yield return Case("s9_addchr", "table_addchr.txt", new() { AddChr = true });
        yield return Case("s10_multi", "table_multi.txt", new());
        yield return Case("s11_stacked", "table_nocontrol.txt", new() { Stacked = true });
        yield return Case("s12_splitcols", "table_nocontrol.txt", new() { SplitColumnsIndex = 1, SplitColumnsSize = 2 });
        yield return Case("s13_center_colfields", "table_colfields.txt", new() { Center = true, ColumnFields = "0,1,2" });
        yield return Case("t1_partial_control", "table_partial_control.txt", new());
        yield return Case("t2_mixcells", "table_mixcells.txt", new());
        yield return Case("t3_ctl_chr1", "table_ctl_chr1.txt", new());
        yield return Case("t4_ctl_first_missing", "table_ctl_first_missing.txt", new());
        yield return Case("t5_splitrows", "table_nocontrol.txt", new(), rows: 7);
        yield return Case("t6_peaks_split0", "table_peaks.txt", new() { Peaks = true, PeaksRowSplitIndex = 0, SplitRowsBins = 20 });
        yield return Case("t7_peaks_split1", "table_peaks.txt", new() { Peaks = true, PeaksRowSplitIndex = 1, SplitRowsBins = 20 });
        yield return Case("t8_peaks_split_big", "table_peaks.txt", new() { Peaks = true, PeaksRowSplitIndex = 2, SplitRowsBins = 20 });
        yield return Case("m1_single", "tsam_single.txt", new(), sam: true);
        yield return Case("m2_single_ctl", "tsam_single_ctl.txt", new(), sam: true);
        yield return Case("m3_single_center", "tsam_single.txt", new() { Center = true, OffsetStart = 1, OffsetEnd = 2 }, sam: true);
        yield return Case("m4_single_peaks", "tsam_single.txt", new() { Peaks = true }, sam: true);
        yield return Case("m5_single_shift", "tsam_single.txt", new() { Shift = 40, BinSize = 150, PoissonThreshold = 0.001 }, sam: true);
        yield return Case("m6_addchr", "tsam_noprefix.txt", new() { AddChr = true }, sam: true);
        yield return Case("m7_paired", "tsam_paired.txt", new() { Paired = true }, sam: true);
        yield return Case("m8_paired_ctl", "tsam_paired_ctl.txt", new() { Paired = true, ControlFlankWidth = 2, ControlPseudocount = 3 }, sam: true);
        yield return Case("m9_mixed", "tsam_mixed.txt", new() { Mixed = true }, sam: true);
        yield return Case("m10_mixed_center", "tsam_mixed.txt", new() { Mixed = true, Center = true }, sam: true);
        yield return Case("m11_mixed_peaks", "tsam_mixed.txt", new() { Mixed = true, Peaks = true }, sam: true);
        yield return Case("m12_paired_offsets", "tsam_paired.txt", new() { Paired = true, OffsetStart = 2, OffsetEnd = 3 }, sam: true);
    }

    [TestCaseSource(nameof(BinarizeCases))]
    public void BinarizeReads_IsByteEqualToTheJar(string name, string table, ReadOptions options, bool sam, int rows)
    {
        var chromosomes = Analyzer.BinarizeReads(sam ? Analyzer.ChromHmmReadFormat.Sam : Analyzer.ChromHmmReadFormat.Bed,
            Lengths(), Input(table), ReadFiles(table), options);

        AssertFiles(chromosomes.SelectMany(c => c.ToBinaryFiles(rows)), Under($"binarize/{name}/bin"), name + " binary");
        var signal = Under($"binarize/{name}/sig");
        if (signal.Count > 0)
            AssertFiles(chromosomes.SelectMany(c => c.ToSignalFiles(rows)), signal, name + " signal");
        var control = Under($"binarize/{name}/ctl");
        if (control.Count > 0)
            AssertFiles(chromosomes.SelectMany(c => c.ToControlFiles(rows)), control, name + " control");
    }

    // R6-A1: the same jar scenarios with every SAM input file written as a binary BAM (BamWriter, whose bytes equal samtools') and read back by BinarizeBam.
    public static IEnumerable<TestCaseData> BamCases() => BinarizeCases().Where(c => (bool)c.Arguments[3]! && (string)c.Arguments[0]! != "m6_addchr");  // m6_addchr: the jar reads reads of a chromosome without @SQ line, which BAM (and samtools) cannot encode

    [TestCaseSource(nameof(BamCases))]
    public void BinarizeBam_FromBinaryBamFiles_IsByteEqualToTheJar(string name, string table, ReadOptions options, bool sam, int rows)
    {
        var bam = ReadFiles(table).ToDictionary(f => f.Key, f => Seqeron.Genomics.IO.BamWriter.FromSamText(f.Value), StringComparer.Ordinal);
        var chromosomes = Analyzer.BinarizeBam(Lengths(), Input(table), bam, options);

        AssertFiles(chromosomes.SelectMany(c => c.ToBinaryFiles(rows)), Under($"binarize/{name}/bin"), name + " binary");
        var signal = Under($"binarize/{name}/sig");
        if (signal.Count > 0)
            AssertFiles(chromosomes.SelectMany(c => c.ToSignalFiles(rows)), signal, name + " signal");
        var control = Under($"binarize/{name}/ctl");
        if (control.Count > 0)
            AssertFiles(chromosomes.SelectMany(c => c.ToControlFiles(rows)), control, name + " control");
    }

    private static void AssertFiles(IEnumerable<Analyzer.ChromHmmTextFile> actual, Dictionary<string, string> expected, string what)
    {
        // ChromHMM writes the column sets of -splitcols into SET<k>/.
        var jar = expected.ToDictionary(kv => kv.Key.Contains('/') ? kv.Key[(kv.Key.IndexOf('/') + 1)..] : kv.Key, kv => kv.Value);
        var mine = actual.ToDictionary(f => f.Name, f => f.Text);
        Assert.That(mine.Keys.OrderBy(k => k, StringComparer.Ordinal), Is.EqualTo(jar.Keys.OrderBy(k => k, StringComparer.Ordinal)), what + " file names");
        foreach (var (file, text) in jar)
            Assert.That(mine[file], Is.EqualTo(text), $"{what}: {file}");
    }

    [Test]
    public void BinarizeBed_HandComputed_PoissonThresholdAndStrandShift()
    {
        // One chromosome of 1000 bp = 5 bins of 200. Ten + reads of 36 bp start at 10 (bin (10+100)/200 = 0), two - reads end at
        // 999 (bin (999-1-100)/200 = 4), one + read starts at 450 (bin (450+100)/200 = 2). Counts [10,0,1,0,2], mean 13/5 = 2.6.
        // Poisson(2.6): P(X>=10) = 0.00039 >= 1e-4 > P(X>=11) = 0.00009 => threshold 10 => only bin 0 is present (scipy.stats.poisson).
        string bed = string.Concat(Enumerable.Repeat("c\t10\t46\t+\n", 10)) + "c\t963\t999\t-\nc\t960\t999\t-\nc\t450\t486\t+\n";
        var result = Analyzer.BinarizeBed([new Length("c", 1000)], "x\tK\tr.bed\n", new Dictionary<string, string> { ["r.bed"] = bed });

        Assert.That(result, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result[0].Signal!.Select(r => r[0]), Is.EqualTo(new[] { 10, 0, 1, 0, 2 }));
            Assert.That(result[0].Binary!.Select(r => r[0]), Is.EqualTo(new[] { 1, 0, 0, 0, 0 }));
            Assert.That(result[0].ToBinaryFiles().Single().Text, Is.EqualTo("x\tc\nK\n1\n0\n0\n0\n0\n"));
        });
    }

    [Test]
    public void BinarizeBed_NegativeCoordinatesTruncateTowardsZero_AsJavaDoes()
    {
        // (begin - offsetStart + shift) / bin with begin = -250, shift 0: -250/200 = -1 in Java and C# (towards zero) -> dropped,
        // while -150/200 = 0 (towards zero, not floor) -> counted in bin 0.
        var files = new Dictionary<string, string> { ["r.bed"] = "c\t-250\t-200\t+\nc\t-150\t-100\t+\n" };
        var result = Analyzer.BinarizeBed([new Length("c", 400)], "x\tK\tr.bed\n", files, new ReadOptions { Shift = 0 });

        Assert.That(result.Single().Signal!.Select(r => r[0]), Is.EqualTo(new[] { 1, 0 }));
    }

    [Test]
    public void BinarizeReads_LastPartialBinIsDropped_AndChromosomeWithoutReadsIsAbsent()
    {
        var files = new Dictionary<string, string> { ["r.bed"] = "a\t10\t20\t+\n" };
        var result = Analyzer.BinarizeBed([new Length("a", 599), new Length("b", 1000)], "x\tK\tr.bed\n", files);

        Assert.That(result.Select(r => (r.Chromosome, r.Signal!.Length)), Is.EqualTo(new[] { ("a", 2) }));
    }

    [Test]
    public void BinarizeReads_InvalidInput_Throws()
    {
        var length = new[] { new Length("c", 1000) };
        var bed = new Dictionary<string, string> { ["r.bed"] = "c\t1\t2\t?\n" };
        Assert.Throws<FormatException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\n", bed));
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBed(length, "x\tK\tmissing.bed\n", bed));
        Assert.Throws<FormatException>(() => Analyzer.BinarizeBed(length, "x\tK\n", bed));
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\n", bed, new ReadOptions { Paired = true }));
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBam(length, "x\tK\tr.bed\n", bed, new ReadOptions { ColumnFields = "0,1,2,3" }));
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBam(length, "x\tK\tr.bed\n", bed, new ReadOptions { Paired = true, Center = true }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\n", bed, new ReadOptions { BinSize = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\n", bed, new ReadOptions { PoissonThreshold = 1 }));
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\n", bed, new ReadOptions { PeaksRowSplitIndex = 0 }));
        Assert.Throws<FormatException>(() => Analyzer.BinarizeBed(length, "x\tK\tr.bed\nx\tK\tr2.bed\n", bed,
            new ReadOptions { SplitColumnsIndex = 0 }));
    }

    [Test]
    public void BinarizeBam_PairedRequiresPairedReads()
    {
        var sam = new Dictionary<string, string> { ["r.sam"] = "q\t0\tc\t5\t60\t36M\t*\t0\t0\tA\tI\n" };
        Assert.Throws<ArgumentException>(() => Analyzer.BinarizeBam([new Length("c", 1000)], "x\tK\tr.sam\n", sam, new ReadOptions { Paired = true }));
    }

    // Audit R3-A9 D1: the reference length comes from the canonical Core.Cigar, so a CIGAR outside the SAMv1 grammar is an error.
    [TestCase("10M2Q26M")]
    [TestCase("36")]
    [TestCase("M36")]
    public void BinarizeBam_InvalidCigar_Throws(string cigar)
    {
        var sam = new Dictionary<string, string> { ["r.sam"] = $"q\t16\tc\t5\t60\t{cigar}\t*\t0\t0\tA\tI\n" };
        Assert.Throws<FormatException>(() => Analyzer.BinarizeBam([new Length("c", 1000)], "x\tK\tr.sam\n", sam));
    }

    [Test]
    public void BinarizeBam_CigarReferenceLengthDecidesTheEndOfAReverseRead()
    {
        // Reverse read at POS 101, CIGAR 10M2D26M: reference length 38, 1-based end 138 = 0-based exclusive end 138;
        // bin = (138 - 1 - shift 100) / 200 = 0. A forward read at POS 301 (0-based 300) -> (300 + 100) / 200 = 2.
        var sam = new Dictionary<string, string>
        {
            ["r.sam"] = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:1000\nq1\t16\tc\t101\t60\t10M2D26M\t*\t0\t0\tA\tI\nq2\t0\tc\t301\t60\t36M\t*\t0\t0\tA\tI\n"
                + "q3\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"
        };
        var result = Analyzer.BinarizeBam([new Length("c", 1000)], "x\tK\tr.sam\n", sam);

        Assert.That(result.Single().Signal!.Select(r => r[0]), Is.EqualTo(new[] { 1, 0, 1, 0, 0 }));
    }

    // ---------------------------------------------------------------------------------------------------------------
    // MergeBinary
    // ---------------------------------------------------------------------------------------------------------------

    private static List<Analyzer.ChromHmmFileSet> Sets(string root) => Under(root)
        .GroupBy(kv => kv.Key[..kv.Key.IndexOf('/')])
        .Select(g => new Analyzer.ChromHmmFileSet(g.Key, g.ToDictionary(kv => kv.Key[(g.Key.Length + 1)..], kv => kv.Value)))
        .OrderByDescending(s => s.Name).ToList();   // the order of the input must not matter

    [Test]
    public void MergeBinary_IsByteEqualToTheJar_AndTreatsAMissingFileAsNotPresent()
    {
        AssertFiles(Analyzer.MergeBinary(Sets("merge/in")), Under("merge/def"), "merge binary");
        AssertFiles(Analyzer.MergeBinary(Sets("merge/sigin"), "signal"), Under("merge/sig"), "merge signal");
    }

    [Test]
    public void MergeBinary_RowSplit_MatchesTheJarGzipBranch()
    {
        AssertFiles(Analyzer.MergeBinary(Sets("merge/in"), rowsPerFile: 9), Under("merge/gz9"), "merge split");
    }

    [Test]
    public void MergeBinary_HandComputed_ColumnsOfTheSetsInNameOrder_AndZeroForAMissingSet()
    {
        var a = new Analyzer.ChromHmmFileSet("a", new Dictionary<string, string> { ["x_c_binary.txt"] = "x\tc\nM1\n1\n0\n1\n" });
        var b = new Analyzer.ChromHmmFileSet("b", new Dictionary<string, string> { ["y_binary.txt"] = "z\tc\nM2\tM3\n0\t1\n" });
        var merged = Analyzer.MergeBinary([b, a]);

        // header x/c exists only in a: b contributes "0 0"; z/c only in b: a contributes "0"; the merge stops at the shortest file.
        Assert.That(merged.Select(f => (f.Name, f.Text)), Is.EqualTo(new[]
        {
            ("x_c_binary.txt", "x\tc\nM1\tM2\tM3\n1\t0\t0\n0\t0\t0\n1\t0\t0\n"),
            ("z_c_binary.txt", "z\tc\nM1\tM2\tM3\n0\t0\t1\n")
        }));
    }

    [Test]
    public void MergeBinary_InvalidInput_Throws()
    {
        var one = new Analyzer.ChromHmmFileSet("a", new Dictionary<string, string> { ["x_binary.txt"] = "x\tc\nM1\n1\n" });
        var dup = new Analyzer.ChromHmmFileSet("b", new Dictionary<string, string> { ["x_binary.txt"] = "x\tc\nM1\n0\n" });
        var other = new Analyzer.ChromHmmFileSet("c", new Dictionary<string, string> { ["x_signal.txt"] = "x\tc\nM9\n0\n" });
        var badHeader = new Analyzer.ChromHmmFileSet("d", new Dictionary<string, string> { ["x_binary.txt"] = "x\tc\td\nM9\n0\n" });
        Assert.Throws<FormatException>(() => Analyzer.MergeBinary([one, dup]));       // mark M1 in two sets
        Assert.Throws<FormatException>(() => Analyzer.MergeBinary([one, other]));     // no _binary file in the second set
        Assert.Throws<FormatException>(() => Analyzer.MergeBinary([badHeader]));
        Assert.Throws<ArgumentException>(() => Analyzer.MergeBinary([]));
    }

    // ---------------------------------------------------------------------------------------------------------------
    // ConvertGeneTable
    // ---------------------------------------------------------------------------------------------------------------

    [TestCase("default", "genes_refgene.txt", 2000, false, false, false)]
    [TestCase("w500", "genes_refgene.txt", 500, false, false, false)]
    [TestCase("w3000", "genes_refgene.txt", 3000, false, false, false)]
    [TestCase("nobin", "genes_nobin_noheader.txt", 2000, true, true, false)]
    [TestCase("big", "genes_biggenepred.txt", 2000, false, true, true)]
    [TestCase("bigh", "genes_biggenepred_header.txt", 2000, false, false, true)]
    public void ConvertGeneTable_IsByteEqualToTheJar(string variant, string table, int window, bool noBin, bool noHeader, bool big)
    {
        var annotations = Analyzer.ConvertGeneTable(Input(table), Lengths(),
            new Analyzer.ChromHmmGeneTableOptions { PromoterWindow = window, NoBin = noBin, NoHeader = noHeader, BigGenePred = big });

        AssertFiles(annotations.ToFiles("pre", "asm", window), Under($"gene/{variant}"), "gene " + variant);
    }

    [Test]
    public void ConvertGeneTable_HandComputed_StrandsClippingAndDuplicates()
    {
        // + gene [100, 900): TSS 100, TES 899. - gene [100, 900): TSS 899, TES 100. Window 150: [max(100-150,0), min(100+151,1000)).
        const string table = "0\tg1\tc\t+\t100\t900\t110\t890\t2\t100,500,\t300,900,\n0\tg2\tc\t-\t100\t900\t110\t890\t1\t100,\t900,\n"
            + "0\tg1b\tc\t+\t100\t900\t110\t890\t2\t100,500,\t300,900,\n";
        var a = Analyzer.ConvertGeneTable("h\n" + table, [new Length("c", 1000)], new Analyzer.ChromHmmGeneTableOptions { PromoterWindow = 150 });

        Assert.Multiple(() =>
        {
            Assert.That(a.Tss, Is.EqualTo(new[] { "c\t100\t101", "c\t899\t900" }));
            Assert.That(a.Tes, Is.EqualTo(new[] { "c\t899\t900", "c\t100\t101" }));
            Assert.That(a.AnchorTss, Is.EqualTo(new[] { "c\t100\t+", "c\t899\t-" }));
            Assert.That(a.TssWindow, Is.EqualTo(new[] { "c\t0\t251", "c\t749\t1000" }));
            Assert.That(a.Gene, Is.EqualTo(new[] { "c\t100\t900" }));
            Assert.That(a.Exon, Is.EqualTo(new[] { "c\t100\t300", "c\t500\t900", "c\t100\t900" }));
            Assert.That(a.ToFiles("p", "hg", 150).Select(f => f.Name), Does.Contain("pTSS150bp.hg.bed").And.Contain("pTSS.hg.txt"));
        });
    }

    [Test]
    public void ConvertGeneTable_InvalidInput_Throws()
    {
        var length = new[] { new Length("c", 1000) };
        const string row = "0\tg\tc\t{0}\t100\t900\t110\t890\t1\t100,\t900,\n";
        Assert.Throws<FormatException>(() => Analyzer.ConvertGeneTable("h\n" + string.Format(row, "?"), length));
        Assert.Throws<FormatException>(() => Analyzer.ConvertGeneTable("h\n" + string.Format(row, "+").Replace("\tc\t", "\tother\t"), length));
        Assert.Throws<FormatException>(() => Analyzer.ConvertGeneTable("h\n0\tg\tc\n", length));
        Assert.Throws<ArgumentException>(() => Analyzer.ConvertGeneTable("", length, new Analyzer.ChromHmmGeneTableOptions { BigGenePred = true, NoBin = true }));
    }

    // ---------------------------------------------------------------------------------------------------------------
    // StatePruning
    // ---------------------------------------------------------------------------------------------------------------

    private static List<Analyzer.ChromHmmModelFile> Models(params int[] states)
        => states.Select(n => new Analyzer.ChromHmmModelFile($"model_{n}.txt", Input($"model_{n}.txt"))).ToList();

    [TestCase(true, "eu")]
    [TestCase(false, "corr")]
    public void StatePruning_IsByteEqualToTheJar(bool euclidean, string variant)
    {
        var steps = Analyzer.StatePruning(Models(3, 4, 5, 6, 7), euclidean);

        AssertFiles(steps.Select(s => new Analyzer.ChromHmmTextFile(s.FileName, s.Text)), Under($"prune/{variant}"), "prune " + variant);
        Assert.That(steps.Select(s => s.StateCount), Is.EqualTo(new[] { 6, 5, 4, 3, 2 }));
    }

    [Test]
    public void StatePruning_SingleModel_ComparesItsOwnStates_AndTheEuclideanAndCorrelationPathsDiffer()
    {
        var one = Analyzer.StatePruning(Models(7));
        AssertFiles(one.Select(s => new Analyzer.ChromHmmTextFile(s.FileName, s.Text)), Under("prune/one"), "prune one");

        var euclid = Analyzer.StatePruning(Models(3, 4, 5, 6, 7), true);
        var correlation = Analyzer.StatePruning(Models(3, 4, 5, 6, 7), false);
        Assert.That(euclid.Select(s => s.Text), Is.Not.EqualTo(correlation.Select(s => s.Text)));
        Assert.That(euclid.Select(s => s.EliminatedState).Distinct().Count(), Is.EqualTo(euclid.Count), "a state is removed once");
    }

    [Test]
    public void StatePruning_PrunedModelIsAValidInitialization_ProbabilitiesStaySumToOne()
    {
        foreach (var step in Analyzer.StatePruning(Models(3, 4, 5, 6, 7)))
        {
            var lines = step.Text.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            double Sum(string label, Func<string[], bool> pick) => lines.Where(l => l.StartsWith(label, StringComparison.Ordinal))
                .Select(l => l.Split('\t')).Where(pick).Sum(t => double.Parse(t[^1], CultureInfo.InvariantCulture));
            Assert.That(Sum("probinit", _ => true), Is.EqualTo(1).Within(1e-9), step.FileName);
            for (int s = 1; s <= step.StateCount; s++)
                Assert.That(Sum("transitionprobs", t => t[1] == s.ToString(CultureInfo.InvariantCulture)), Is.EqualTo(1).Within(1e-9), step.FileName);
            Assert.That(step.RetainedStates, Has.Count.EqualTo(step.StateCount));
        }
    }

    [Test]
    public void StatePruning_HandComputed_RemovesOneOfTheTwoNearlyIdenticalStates()
    {
        // Three states, one model: A=(0.9,0.9), B=(0.9,0.8), C=(0.1,0.1). Removing C leaves A,B,C->A (distance 1.13) : total -1.13;
        // removing A leaves A->B (0.1); removing B leaves B->A (0.1): the removed state is A or B (first strict maximum: A).
        static string Model(string emission) => "3\t2\tE\t-1.0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.3\nprobinit\t3\t0.2\n"
            + string.Concat(Enumerable.Range(1, 3).SelectMany(i => Enumerable.Range(1, 3).Select(j =>
                $"transitionprobs\t{i}\t{j}\t{(i == j ? "0.8" : "0.1")}\n"))) + emission;
        string emissions = "emissionprobs\t1\t0\tm1\t0\t0.1\nemissionprobs\t1\t0\tm1\t1\t0.9\nemissionprobs\t1\t1\tm2\t0\t0.1\nemissionprobs\t1\t1\tm2\t1\t0.9\n"
            + "emissionprobs\t2\t0\tm1\t0\t0.1\nemissionprobs\t2\t0\tm1\t1\t0.9\nemissionprobs\t2\t1\tm2\t0\t0.2\nemissionprobs\t2\t1\tm2\t1\t0.8\n"
            + "emissionprobs\t3\t0\tm1\t0\t0.9\nemissionprobs\t3\t0\tm1\t1\t0.1\nemissionprobs\t3\t1\tm2\t0\t0.9\nemissionprobs\t3\t1\tm2\t1\t0.1\n";
        var step = Analyzer.StatePruning([new Analyzer.ChromHmmModelFile("model_3.txt", Model(emissions))]).Single();

        Assert.Multiple(() =>
        {
            Assert.That(step.EliminatedState, Is.EqualTo(1));
            Assert.That(step.RetainedStates, Is.EqualTo(new[] { 2, 3 }));
            Assert.That(step.TotalAgreement, Is.EqualTo(-0.1).Within(1e-12));   // A -> B, distance sqrt(0.01)
            Assert.That(step.FileName, Is.EqualTo("elim_2_model_3.txt"));
            // the removed state's initial probability 0.5 is shared: 0.3 + 0.25, 0.2 + 0.25
            Assert.That(step.Text, Does.StartWith("2\t2\tE\nprobinit\t1\t0.55\nprobinit\t2\t0.45\n"));
        });
    }

    [Test]
    public void StatePruning_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => Analyzer.StatePruning([new Analyzer.ChromHmmModelFile("other.txt", "x")]));
        Assert.Throws<FormatException>(() => Analyzer.StatePruning([new Analyzer.ChromHmmModelFile("model_1.txt", "")]));
        var a = Models(3).Single();
        var mismatch = new Analyzer.ChromHmmModelFile("model_9.txt", Input("model_4.txt").Replace("H3K4me3", "XYZ"));
        Assert.Throws<FormatException>(() => Analyzer.StatePruning([a, mismatch]));
    }

    [Test]
    public void JavaDoubleString_FollowsDoubleToString()
    {
        // values cross-checked with java.lang.Double.toString (JDK 21)
        Assert.Multiple(() =>
        {
            Assert.That(Analyzer.JavaDoubleString(0.0001), Is.EqualTo("1.0E-4"));
            Assert.That(Analyzer.JavaDoubleString(0.001), Is.EqualTo("0.001"));
            Assert.That(Analyzer.JavaDoubleString(0.00099999), Is.EqualTo("9.9999E-4"));
            Assert.That(Analyzer.JavaDoubleString(1e7), Is.EqualTo("1.0E7"));
            Assert.That(Analyzer.JavaDoubleString(9999999.0), Is.EqualTo("9999999.0"));
            Assert.That(Analyzer.JavaDoubleString(12345678.9), Is.EqualTo("1.23456789E7"));
            Assert.That(Analyzer.JavaDoubleString(123456.789), Is.EqualTo("123456.789"));
            Assert.That(Analyzer.JavaDoubleString(2.1402065071513896E-19), Is.EqualTo("2.1402065071513896E-19"));
            Assert.That(Analyzer.JavaDoubleString(1.1831506015184158E-305), Is.EqualTo("1.1831506015184158E-305"));
            Assert.That(Analyzer.JavaDoubleString(100.0), Is.EqualTo("100.0"));
            Assert.That(Analyzer.JavaDoubleString(0.5), Is.EqualTo("0.5"));
            Assert.That(Analyzer.JavaDoubleString(1.0 / 3), Is.EqualTo("0.3333333333333333"));
            Assert.That(Analyzer.JavaDoubleString(0.1 + 0.2), Is.EqualTo("0.30000000000000004"));
            Assert.That(Analyzer.JavaDoubleString(1e21), Is.EqualTo("1.0E21"));
            Assert.That(Analyzer.JavaDoubleString(123456789012.0), Is.EqualTo("1.23456789012E11"));
            Assert.That(Analyzer.JavaDoubleString(0.0), Is.EqualTo("0.0"));
            Assert.That(Analyzer.JavaDoubleString(-2.5e-10), Is.EqualTo("-2.5E-10"));
        });
    }

    // ---------------------------------------------------------------------------------------------------------------
    // EvalSubset
    // ---------------------------------------------------------------------------------------------------------------

    private static List<Analyzer.ChromHmmSubsetSequence> EvalSequences(ChromHmmModel model, string mode)
        => EvalSequences(model, mode, Under("eval/data"), Under("eval/seg"));

    private static List<Analyzer.ChromHmmSubsetSequence> EvalSequences(
        ChromHmmModel model, string mode, Dictionary<string, string> data, Dictionary<string, string> seg)
    {
        var sequences = new List<Analyzer.ChromHmmSubsetSequence>();
        foreach (string file in data.Keys.OrderBy(k => k, StringComparer.Ordinal))
        {
            string[] parts = file.Split('_');   // cellA_chr1_binary.txt
            string[] lines = data[file].Split('\n', StringSplitOptions.RemoveEmptyEntries);
            string[] header = lines[1].Split('\t');
            int[] map = model.MarkNames.Select(m => Array.IndexOf(header, m)).ToArray();   // columns in the model's mark order
            var bins = lines.Skip(2).Select(l => l.Split('\t').Select(int.Parse).ToArray())
                .Select(t => (IReadOnlyList<int>)map.Select(i => t[i]).ToArray()).ToList();
            string prefix = $"{parts[0]}_{model.StateCount}";
            switch (mode)
            {
                case "":
                    var segments = seg[$"{prefix}_segments.bed"].Split('\n', StringSplitOptions.RemoveEmptyEntries)
                        .Select(l => l.Split('\t')).Where(t => t[0] == parts[1])
                        .Select(t => new Analyzer.ChromatinSegment(int.Parse(t[1]), int.Parse(t[2]), int.Parse(t[3][1..]) - 1, t[3]));
                    sequences.Add(new Analyzer.ChromHmmSubsetSequence
                    {
                        Bins = bins, States = Analyzer.ChromHmmSubsetSequence.StatesFromSegments(segments, 200, bins.Count)
                    });
                    break;
                case "readstatesbyline":
                    sequences.Add(new Analyzer.ChromHmmSubsetSequence
                    {
                        Bins = bins,
                        States = seg[$"STATEBYLINE/{prefix}_{parts[1]}_statebyline.txt"].Split('\n', StringSplitOptions.RemoveEmptyEntries)
                            .Skip(2).Select(l => int.Parse(l) - 1).ToArray()
                    });
                    break;
                default:
                    sequences.Add(new Analyzer.ChromHmmSubsetSequence
                    {
                        Bins = bins,
                        Posterior = seg[$"POSTERIOR/{prefix}_{parts[1]}_posterior.txt"].Split('\n', StringSplitOptions.RemoveEmptyEntries)
                            .Skip(2).Select(l => (IReadOnlyList<double>)l.Replace('\t', ' ').Split(' ')
                                .Select(x => double.Parse(x, CultureInfo.InvariantCulture)).ToArray()).ToArray()
                    });
                    break;
            }
        }

        return sequences;
    }

    [Test]
    public void EvalSubset_IsByteEqualToTheJar_InAllThreeInputModes(
        [Values("", "readstatesbyline", "readposterior")] string mode,
        [Values("11110000", "10101010", "00000001", "01100110")] string include)
    {
        var model = ChromHmmModel.Parse(new StringReader(Input("model_6.txt")));

        var result = Analyzer.EvalSubset(model, EvalSequences(model, mode), include);

        Assert.That(result.ToText(), Is.EqualTo(Under("eval/out")[$"c_{include}_{mode}.txt"]));
    }

    // R3-A4: the jar's numerical switches. Oracle: ChromHMM v1.28 built from its Java source, 5 states x 300 marks (the emission
    // products of the full mark set underflow double precision, so -many / -scalebeta take different numerical paths than the
    // default), 3 input modes x 4 masks x the 8 flag combinations (evalsubset_flags_oracle.txt).
    private static readonly Lazy<Dictionary<string, string>> FlagOracle = new(() =>
    {
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (string block in Input("evalsubset_flags_oracle.txt").Split("##### ", StringSplitOptions.RemoveEmptyEntries))
        {
            int eol = block.IndexOf('\n');
            map[block[..eol]] = block[(eol + 1)..];
        }

        return map;
    });

    private static Dictionary<string, string> FlagUnder(string prefix) => FlagOracle.Value
        .Where(kv => kv.Key.StartsWith(prefix + "/", StringComparison.Ordinal))
        .ToDictionary(kv => kv.Key[(prefix.Length + 1)..], kv => kv.Value, StringComparer.Ordinal);

    private static string FlagMask(string name) => FlagOracle.Value["masks.txt"]
        .Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')).Single(t => t[0] == name)[1];

    private static string FlagTag(bool many, bool scaleBeta, bool lowMemory)
    {
        string tag = (many ? "many" : "") + (scaleBeta ? "scalebeta" : "") + (lowMemory ? "lowmem" : "");
        return tag.Length == 0 ? "default" : tag;
    }

    private static Analyzer.ChromHmmEvalSubsetResult EvalFlags(string mode, string maskName, bool many, bool scaleBeta, bool lowMemory)
    {
        var model = ChromHmmModel.Parse(new StringReader(FlagOracle.Value["model.txt"].Replace("\r", "")));
        var sequences = EvalSequences(model, mode, FlagUnder("data"), FlagUnder("seg"));
        return Analyzer.EvalSubset(model, sequences, FlagMask(maskName),
            new Analyzer.ChromHmmEvalSubsetOptions { Many = many, ScaleBeta = scaleBeta, LowMemory = lowMemory });
    }

    [Test]
    public void EvalSubset_NumericalSwitches_AreByteEqualToTheJar(
        [Values("", "readstatesbyline", "readposterior")] string mode,
        [Values("all", "half", "alt", "five")] string mask,
        [Values(false, true)] bool many,
        [Values(false, true)] bool scaleBeta,
        [Values(false, true)] bool lowMemory)
    {
        var result = EvalFlags(mode, mask, many, scaleBeta, lowMemory);

        Assert.That(result.ToText(), Is.EqualTo(FlagOracle.Value[$"out/{FlagTag(many, scaleBeta, lowMemory)}_{mask}_{mode}.txt"]));
    }

    [TestCase("")]
    [TestCase("readstatesbyline")]
    public void EvalSubset_Many_And_ScaleBeta_SelectDifferentNumericalPaths_LowMemoryDoesNot(string mode)
    {
        // With all 300 marks the default, -many and -scalebeta runs of the jar give three different confusion matrices (the
        // products underflow); -lowmem only changes how much data is held, never the numbers.
        string defaults = EvalFlags(mode, "all", false, false, false).ToText();
        string many = EvalFlags(mode, "all", true, false, false).ToText();
        string scaleBeta = EvalFlags(mode, "all", false, true, false).ToText();

        Assert.Multiple(() =>
        {
            Assert.That(new[] { defaults, many, scaleBeta }.Distinct().Count(), Is.EqualTo(3));
            Assert.That(EvalFlags(mode, "all", false, false, true).ToText(), Is.EqualTo(defaults));
            Assert.That(EvalFlags(mode, "all", true, false, true).ToText(), Is.EqualTo(many));
            Assert.That(EvalFlags(mode, "all", false, true, true).ToText(), Is.EqualTo(scaleBeta));
        });
    }

    [Test]
    public void EvalSubset_NumericalSwitches_LeaveWellConditionedDataUnchanged(
        [Values("", "readstatesbyline", "readposterior")] string mode,
        [Values("11110000", "01100110")] string include,
        [Values(false, true)] bool many,
        [Values(false, true)] bool scaleBeta,
        [Values(false, true)] bool lowMemory)
    {
        // The jar gives the same file for all eight flag combinations on the 6-state x 8-mark corpus (checked for all 96 runs).
        var model = ChromHmmModel.Parse(new StringReader(Input("model_6.txt")));

        var result = Analyzer.EvalSubset(model, EvalSequences(model, mode), include,
            new Analyzer.ChromHmmEvalSubsetOptions { Many = many, ScaleBeta = scaleBeta, LowMemory = lowMemory });

        Assert.That(result.ToText(), Is.EqualTo(Under("eval/out")[$"c_{include}_{mode}.txt"]));
    }

    [Test]
    public void MakeSegmentation_NumericalSwitches_AreIdenticalToTheJar(
        [Values("default", "many", "scalebeta", "manyscalebeta")] string tag)
    {
        // jar: MakeSegmentation [-many] [-scalebeta] -printstatebyline on the 300-mark corpus; the default and -scalebeta paths
        // underflow and give other states than the -many path.
        bool many = tag.Contains("many"), scaleBeta = tag.Contains("scalebeta");
        var model = ChromHmmModel.Parse(new StringReader(FlagOracle.Value["model.txt"].Replace("\r", "")));
        var jarSegments = FlagOracle.Value[$"makeseg/{tag}/cellA_5_segments.bed"].Split('\n', StringSplitOptions.RemoveEmptyEntries);

        foreach ((string file, string text) in FlagUnder("data").OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => (kv.Key, kv.Value)))
        {
            string chromosome = file.Split('_')[1];
            var bins = text.Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(2)
                .Select(l => (IReadOnlyList<int>)l.Split('\t').Select(int.Parse).ToArray()).ToList();
            int[] jarStates = FlagOracle.Value[$"makeseg/{tag}/STATEBYLINE/cellA_5_{chromosome}_statebyline.txt"]
                .Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(2).Select(l => int.Parse(l) - 1).ToArray();

            var segments = Analyzer.SegmentChromatinStates(model, bins, 200, many, scaleBeta)
                .Select(g => $"{chromosome}\t{g.Start}\t{g.End}\tE{g.StateIndex + 1}");

            Assert.Multiple(() =>
            {
                Assert.That(model.DecodeStates(bins, many, scaleBeta), Is.EqualTo(jarStates), tag + " " + chromosome);
                Assert.That(segments, Is.EqualTo(jarSegments.Where(l => l.StartsWith(chromosome + "\t", StringComparison.Ordinal))),
                    tag + " " + chromosome + " segments");
            });
        }
    }

    [Test]
    public void EvalSubset_Options_AreRequired_AndPosteriorSwitchesAreConsistent()
    {
        var model = ChromHmmModel.Parse(new StringReader(Input("model_6.txt")));
        var sequence = EvalSequences(model, "readstatesbyline")[0];

        Assert.Throws<ArgumentNullException>(() => Analyzer.EvalSubset(model, [sequence], "11111111", null!));
        var viaOverload = model.Posterior(sequence.Bins, scaleEmissions: false, scaleBeta: false);
        Assert.That(model.Posterior(sequence.Bins), Is.EqualTo(viaOverload));   // the jar's default path is the default
        Assert.Throws<ArgumentOutOfRangeException>(() => model.Posterior([new[] { 3, 0, 0, 0, 0, 0, 0, 0 }], false, false));
    }

    [Test]
    public void EvalSubset_HandComputed_IndependentBins()
    {
        // Two states with uniform initial/transition probabilities: bins are independent and the posterior is the normalised
        // emission product. S1: P(m1)=0.9, P(m2)=0.6; S2: 0.1 / 0.4. Bins (1,1),(1,0),(0,1),(0,0) -> S1,S1,S2,S2 with both marks.
        const string text = "2\t2\tE\t0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.5\n"
            + "transitionprobs\t1\t1\t0.5\ntransitionprobs\t1\t2\t0.5\ntransitionprobs\t2\t1\t0.5\ntransitionprobs\t2\t2\t0.5\n"
            + "emissionprobs\t1\t0\tm1\t0\t0.1\nemissionprobs\t1\t0\tm1\t1\t0.9\nemissionprobs\t1\t1\tm2\t0\t0.4\nemissionprobs\t1\t1\tm2\t1\t0.6\n"
            + "emissionprobs\t2\t0\tm1\t0\t0.9\nemissionprobs\t2\t0\tm1\t1\t0.1\nemissionprobs\t2\t1\tm2\t0\t0.6\nemissionprobs\t2\t1\tm2\t1\t0.4\n";
        var model = ChromHmmModel.Parse(new StringReader(text));
        int[][] bins = [[1, 1], [1, 0], [0, 1], [0, 0]];
        var sequence = new Analyzer.ChromHmmSubsetSequence
        {
            Bins = bins.Select(b => (IReadOnlyList<int>)b).ToArray(), States = new[] { 0, 0, 1, 1 }
        };

        var onlyMark1 = Analyzer.EvalSubset(model, [sequence], "10");   // m1=1 -> S1, m1=0 -> S2 : agrees with the full model
        var onlyMark2 = Analyzer.EvalSubset(model, [sequence], "01");   // m2=1 -> S1 (0.6>0.4), m2=0 -> S2: bins 2 and 3 disagree

        Assert.Multiple(() =>
        {
            Assert.That(onlyMark1.Confusion, Is.EqualTo(new[] { new[] { 2.0, 0 }, new[] { 0, 2.0 } }));
            Assert.That(onlyMark1.MarkNames, Is.EqualTo(new[] { "m1" }));
            Assert.That(onlyMark2.Confusion, Is.EqualTo(new[] { new[] { 1.0, 1 }, new[] { 1, 1.0 } }));
            Assert.That(onlyMark2.Normalized[0], Is.EqualTo(new[] { 0.5, 0.5 }));
            Assert.That(onlyMark2.ToText(), Is.EqualTo("EvalSubset\t01\tm2\n\tE1\tE2\nE1\t0.5\t0.5\nE2\t0.5\t0.5\n"));
        });
    }

    [Test]
    public void EvalSubset_InvalidInput_Throws()
    {
        var model = ChromHmmModel.Parse(new StringReader(Input("model_3.txt")));
        var sequence = new Analyzer.ChromHmmSubsetSequence { Bins = [new[] { 0, 1, 0, 1, 0, 1, 0, 1 }], States = new[] { 0 } };
        Assert.Throws<ArgumentException>(() => Analyzer.EvalSubset(model, [sequence], "111"));
        Assert.Throws<ArgumentException>(() => Analyzer.EvalSubset(model, [sequence], "1111111x"));
        Assert.Throws<ArgumentException>(() => Analyzer.EvalSubset(model, [sequence with { States = null }], "11111111"));
        Assert.Throws<ArgumentException>(() => Analyzer.EvalSubset(model,
            [sequence with { Posterior = new[] { new[] { 1.0, 0, 0 } } }], "11111111"));
    }

    [TestCase(0.03125, "0.0312")]
    [TestCase(0.09375, "0.0938")]
    [TestCase(0.00005, "0")]
    [TestCase(0.00015, "0.0001")]
    [TestCase(0.12345, "0.1235")]
    [TestCase(0.99995, "1")]
    [TestCase(0.5, "0.5")]
    [TestCase(1.0, "1")]
    [TestCase(0.0, "0")]
    [TestCase(1.0 / 3, "0.3333")]
    [TestCase(0.84375, "0.8438")]
    [TestCase(0.00625, "0.0063")]
    public void EvalSubset_ConfusionText_RoundsLikeJavaNumberFormat(double value, string expected)
    {
        // expected strings produced by java.text.NumberFormat.getInstance() with setMaximumFractionDigits(4) (HALF_EVEN on the exact
        // binary value: 0.03125 is an exact tie -> 0.0312, 0.00625 lies above the tie -> 0.0063)
        var result = new Analyzer.ChromHmmEvalSubsetResult("1", ["m"], [[value]], [[value]]);
        Assert.That(result.ToText(), Is.EqualTo($"EvalSubset\t1\tm\n\tE1\nE1\t{expected}\n"));
    }
}
