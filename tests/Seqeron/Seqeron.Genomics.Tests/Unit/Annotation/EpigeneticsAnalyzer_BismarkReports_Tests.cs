// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R3-A5) — the Bismark stages after the aligner: deduplicate_bismark, filter_non_conversion,
// bismark2bedGraph and coverage2cytosine (also --nome-seq, --gc, --merge_CpG / --discordance, --ff, --zero_based, --drach).
// Oracles (TestData/Epigenetics; built by tools/review/oracles/B15/bismark_postalign_oracle.py from the real Perl scripts of Bismark v0.24.2, bowtie2 2.5.2):
//   bismark_postalign_dedup_oracle.tsv      deduplicate_bismark -s/-p [--barcode] on the SAM files of 256 duplicate-rich reads / 201 pairs (directional and non-directional)
//   bismark_postalign_xm_oracle.tsv         the XM:Z tags of those SAM files
//   bismark_postalign_filter_oracle.tsv     filter_non_conversion -s/-p, 11 option sets (threshold, consecutive, percentage cutoff / minimum count)
//   bismark_postalign_bedgraph_oracle.tsv.gz  bismark_methylation_extractor + bismark2bedGraph (default, --cutoff, --CX with two file orders, --zero_based) and a hand-written case
//   bismark_postalign_cytosine_oracle.tsv.gz  coverage2cytosine on the bedGraph coverage of the pipeline corpus and on an edge-case genome (chromosome starts / ends, N, lower case, uncovered
//                                           and unknown chromosomes, a chromosome in two coverage blocks, a 1/512 tie of %.6f)
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); Bismark v0.24.2 scripts (https://github.com/FelixKrueger/Bismark).

using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BismarkAlignedRead = EpigeneticsAnalyzer.BismarkAlignedRead;
using BismarkCoverageRecord = EpigeneticsAnalyzer.BismarkCoverageRecord;
using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteAlignmentStatus = EpigeneticsAnalyzer.BisulfiteAlignmentStatus;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfitePairAlignment = EpigeneticsAnalyzer.BisulfitePairAlignment;
using BisulfitePairInput = EpigeneticsAnalyzer.BisulfitePairInput;
using BisulfiteReadAlignment = EpigeneticsAnalyzer.BisulfiteReadAlignment;
using BisulfiteReadInput = EpigeneticsAnalyzer.BisulfiteReadInput;
using BisulfiteStrand = EpigeneticsAnalyzer.BisulfiteStrand;
using CytosineReportOptions = EpigeneticsAnalyzer.CytosineReportOptions;
using NonConversionFilterOptions = EpigeneticsAnalyzer.NonConversionFilterOptions;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkReports_Tests
{
    // ---- resources ---------------------------------------------------------------------------------------------------------------

    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BismarkReports_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(name.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(stream, CompressionMode.Decompress) : stream);
        return reader.ReadToEnd();
    }

    private static List<string[]> Rows(string name, int columns = 4) =>
        Resource(name).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t', columns)).ToList();

    private static List<string[]> Directives(string name, string tag, int columns = int.MaxValue) =>
        Resource(name).Split('\n').Where(l => l.StartsWith("#" + tag + "\t", StringComparison.Ordinal)).Select(l => l.Split('\t', columns)).ToList();

    private static List<KeyValuePair<string, string>> ReadFasta(string name)
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? current = null;
        var sb = new StringBuilder();
        foreach (var line in Resource(name).Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (current is not null) chromosomes.Add(new(current, sb.ToString()));
                current = new string(line[1..].TakeWhile(ch => ch != ' ' && ch != '\t').ToArray());
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }
        chromosomes.Add(new(current!, sb.ToString()));
        return chromosomes;
    }

    private static readonly Lazy<BisulfiteGenome> _genomeLazy = new(() => new BisulfiteGenome(ReadFasta("bismark_aligner_genome.fa")), System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static BisulfiteGenome Genome() => _genomeLazy.Value;

    private static BisulfiteLibrary Library(string mode) => mode.EndsWith("nd", StringComparison.Ordinal) ? BisulfiteLibrary.NonDirectional : BisulfiteLibrary.Directional;

    private static readonly Dictionary<string, IReadOnlyList<BisulfiteReadAlignment>> SingleCache = [];
    private static readonly Dictionary<string, IReadOnlyList<BisulfitePairAlignment>> PairCache = [];

    private static IReadOnlyList<BisulfiteReadAlignment> AlignSingle(string mode)
    {
        lock (SingleCache)
        {
            if (!SingleCache.TryGetValue(mode, out var result))
            {
                var lines = Resource("bismark_postalign_reads.fq").Split('\n');
                var reads = new List<BisulfiteReadInput>();
                for (int i = 0; i + 3 < lines.Length; i += 4)
                    reads.Add(new BisulfiteReadInput(lines[i][1..], lines[i + 1], lines[i + 3]));
                SingleCache[mode] = result = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), reads, new BisulfiteAlignmentOptions { Library = Library(mode) });
            }
            return result;
        }
    }

    private static IReadOnlyList<BisulfitePairAlignment> AlignPairs(string mode)
    {
        lock (PairCache)
        {
            if (!PairCache.TryGetValue(mode, out var result))
            {
                var l1 = Resource("bismark_postalign_reads_1.fq").Split('\n');
                var l2 = Resource("bismark_postalign_reads_2.fq").Split('\n');
                var pairs = new List<BisulfitePairInput>();
                for (int i = 0; i + 3 < l1.Length; i += 4)
                    pairs.Add(new BisulfitePairInput(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
                PairCache[mode] = result = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), pairs, new BisulfiteAlignmentOptions { Library = Library(mode) });
            }
            return result;
        }
    }

    private static bool IsPaired(string mode) => mode.StartsWith("pe", StringComparison.Ordinal);

    // ---- deduplicate_bismark -----------------------------------------------------------------------------------------------------

    [TestCase("se_d", 0)]
    [TestCase("se_d", 1)]
    [TestCase("se_nd", 0)]
    [TestCase("se_nd", 1)]
    [TestCase("pe_d", 0)]
    [TestCase("pe_d", 1)]
    [TestCase("pe_nd", 0)]
    [TestCase("pe_nd", 1)]
    public void Deduplicate_EqualsBismarkDeduplicate(string mode, int barcode)
    {
        var oracle = Rows("bismark_postalign_dedup_oracle.tsv").Where(r => r[0] == mode && r[1] == barcode.ToString(CultureInfo.InvariantCulture)).ToList();
        var counts = Directives("bismark_postalign_dedup_oracle.tsv", "counts").Single(r => r[1] == mode && r[2] == barcode.ToString(CultureInfo.InvariantCulture));

        EpigeneticsAnalyzer.BismarkDeduplication result;
        List<string> uniqueNames;
        if (IsPaired(mode))
        {
            var alignments = AlignPairs(mode);
            result = EpigeneticsAnalyzer.DeduplicateBismarkPairAlignments(alignments, barcode == 1);
            uniqueNames = alignments.Where(a => a.Status == BisulfiteAlignmentStatus.Unique).Select(a => a.PairName).ToList();
        }
        else
        {
            var alignments = AlignSingle(mode);
            result = EpigeneticsAnalyzer.DeduplicateBismarkAlignments(alignments, barcode == 1);
            uniqueNames = alignments.Where(a => a.Status == BisulfiteAlignmentStatus.Unique).Select(a => a.ReadName).ToList();
        }

        Assert.That(uniqueNames, Is.EqualTo(oracle.Select(r => r[2]).ToList()), "the library aligns the same alignments as the SAM file the script reads");
        // the kept flags are parallel to the input alignments; project onto the unique ones, in the order of the SAM file
        var flags = IsPaired(mode)
            ? AlignPairs(mode).Select((a, i) => (a.Status, Kept: result.Kept[i])).Where(x => x.Status == BisulfiteAlignmentStatus.Unique).Select(x => x.Kept).ToList()
            : AlignSingle(mode).Select((a, i) => (a.Status, Kept: result.Kept[i])).Where(x => x.Status == BisulfiteAlignmentStatus.Unique).Select(x => x.Kept).ToList();
        Assert.That(flags, Is.EqualTo(oracle.Select(r => r[3] == "1").ToList()));

        Assert.That(result.Analysed, Is.EqualTo(int.Parse(counts[3], CultureInfo.InvariantCulture)));
        Assert.That(result.Removed, Is.EqualTo(int.Parse(counts[4], CultureInfo.InvariantCulture)));
        Assert.That(result.DuplicatePositions, Is.EqualTo(int.Parse(counts[5], CultureInfo.InvariantCulture)));
        Assert.That(result.Leftover, Is.EqualTo(int.Parse(counts[6], CultureInfo.InvariantCulture)));
    }

    [Test]
    public void Deduplicate_CorpusIsInformative()
    {
        // Guards the corpus: duplicates of every Bismark strand, barcodes that separate duplicates, trimmed reads that stay duplicates only on one side.
        foreach (var mode in new[] { "se_nd", "pe_nd" })
        {
            var plain = Directives("bismark_postalign_dedup_oracle.tsv", "counts").Single(r => r[1] == mode && r[2] == "0");
            var umi = Directives("bismark_postalign_dedup_oracle.tsv", "counts").Single(r => r[1] == mode && r[2] == "1");
            Assert.That(int.Parse(plain[4], CultureInfo.InvariantCulture), Is.GreaterThanOrEqualTo(40), mode);
            Assert.That(int.Parse(umi[4], CultureInfo.InvariantCulture), Is.LessThan(int.Parse(plain[4], CultureInfo.InvariantCulture)), mode + ": the barcode keeps reads that the plain mode removes");
        }

        var strands = AlignSingle("se_nd").Where(a => a.Status == BisulfiteAlignmentStatus.Unique).Select(a => a.Strand!.Value).Distinct().ToList();
        Assert.That(strands, Has.Count.EqualTo(4));
        var removedStrands = EpigeneticsAnalyzer.DeduplicateBismarkAlignments(AlignSingle("se_nd")).Kept.Select((k, i) => (k, i))
            .Where(x => !x.k && AlignSingle("se_nd")[x.i].Status == BisulfiteAlignmentStatus.Unique).Select(x => AlignSingle("se_nd")[x.i].Strand!.Value).Distinct().ToList();
        Assert.That(removedStrands, Has.Count.EqualTo(4), "duplicates on every strand are removed");
    }

    [Test]
    public void Deduplicate_Key_ForwardUsesStartAndReverseUsesEnd()
    {
        // OT/CTOB (forward): start; OB/CTOT (reverse): start - 1 + M + D + N (I and S do not count): deduplicate_bismark, single-end branch
        var reads = new[]
        {
            new BismarkAlignedRead("a", "chr1", BisulfiteStrand.OT, 99, "50M"),      // key OT:chr1:100
            new BismarkAlignedRead("b", "chr1", BisulfiteStrand.OT, 99, "30M"),      // same start, shorter (3' trimmed): duplicate
            new BismarkAlignedRead("c", "chr1", BisulfiteStrand.OB, 99, "50M"),      // OB:chr1:149
            new BismarkAlignedRead("d", "chr1", BisulfiteStrand.OB, 119, "30M"),     // same end 149, other start: duplicate
            new BismarkAlignedRead("e", "chr1", BisulfiteStrand.OB, 99, "20M5I10M3D20M2S"),   // end 99 + 20 + 10 + 3 + 20 = 152: not a duplicate
            new BismarkAlignedRead("f", "chr1", BisulfiteStrand.OB, 99, "20M1000N30M"),       // N counts: 99 + 1050 = 1149
            new BismarkAlignedRead("g", "chr1", BisulfiteStrand.CTOB, 99, "50M"),    // CTOB:chr1:100 differs from OT:chr1:100 (strand is part of the key)
            new BismarkAlignedRead("h", "chr2", BisulfiteStrand.OT, 99, "50M"),      // other chromosome
        };
        var result = EpigeneticsAnalyzer.DeduplicateBismark(reads);
        Assert.That(result.Kept, Is.EqualTo(new[] { true, false, true, false, true, true, true, true }));
        Assert.That((result.Analysed, result.Removed, result.DuplicatePositions, result.Leftover), Is.EqualTo((8, 2, 2, 6)));
    }

    [Test]
    public void Deduplicate_Pairs_KeyIsFragmentStartAndEnd()
    {
        // OT/CTOB: start of mate 1, end of mate 2; OB/CTOT: end of mate 1, start of mate 2
        var pairs = new[]
        {
            new EpigeneticsAnalyzer.BismarkAlignedPair("a", "chr1", BisulfiteStrand.OT, 99, "50M", 199, "50M"),    // OT:chr1:100:249
            new EpigeneticsAnalyzer.BismarkAlignedPair("b", "chr1", BisulfiteStrand.OT, 99, "75M", 199, "50M"),    // mate 1 longer: same key
            new EpigeneticsAnalyzer.BismarkAlignedPair("c", "chr1", BisulfiteStrand.OT, 99, "50M", 199, "49M"),    // other end
            new EpigeneticsAnalyzer.BismarkAlignedPair("d", "chr1", BisulfiteStrand.OB, 199, "50M", 99, "50M"),    // OB:chr1:100:249 (end of mate 1 = 199 + 50, start of mate 2 = 100)
            new EpigeneticsAnalyzer.BismarkAlignedPair("e", "chr1", BisulfiteStrand.OB, 199, "50M", 99, "10M"),    // same key as d
            new EpigeneticsAnalyzer.BismarkAlignedPair("f", "chr1", BisulfiteStrand.OB, 199, "5M2I43M", 99, "50M"), // I does not move the end: 199 + 48 = 247, not a duplicate
        };
        var result = EpigeneticsAnalyzer.DeduplicateBismarkPairs(pairs);
        Assert.That(result.Kept, Is.EqualTo(new[] { true, false, true, true, false, true }));
        Assert.That((result.Analysed, result.Removed, result.DuplicatePositions), Is.EqualTo((6, 2, 2)));
    }

    [Test]
    public void Deduplicate_Barcode_IsLastWordAfterColon()
    {
        var reads = new[]
        {
            new BismarkAlignedRead("r1_x:AAAA", "chr1", BisulfiteStrand.OT, 9, "10M"),
            new BismarkAlignedRead("r2_y:AAAA", "chr1", BisulfiteStrand.OT, 9, "10M"),
            new BismarkAlignedRead("r3:MISEQ:14:000000000-A55D0:1:1101:18024:2858_1:N:0:CTCCT", "chr1", BisulfiteStrand.OT, 9, "10M"),
            new BismarkAlignedRead("r4:CTCCT", "chr1", BisulfiteStrand.OT, 9, "10M"),
        };
        Assert.That(EpigeneticsAnalyzer.DeduplicateBismark(reads, barcode: true).Kept, Is.EqualTo(new[] { true, false, true, false }));
        Assert.That(EpigeneticsAnalyzer.DeduplicateBismark(reads).Kept, Is.EqualTo(new[] { true, false, false, false }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.DeduplicateBismark([new BismarkAlignedRead("nobarcode", "chr1", BisulfiteStrand.OT, 9, "10M")], barcode: true));
    }

    [TestCase("10M5=")]
    [TestCase("10M5X")]
    [TestCase("10H10M")]
    [TestCase("")]
    [TestCase("garbage")]
    public void Deduplicate_RejectsCigarOperationsTheScriptDiesOn(string cigar) =>
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.DeduplicateBismark([new BismarkAlignedRead("r", "chr1", BisulfiteStrand.OB, 9, cigar)]));

    [Test]
    public void Deduplicate_Report_FormatsLikeTheScript()
    {
        var result = new EpigeneticsAnalyzer.BismarkDeduplication([true, false, true], 3, 1, 1);
        Assert.That(result.FormatReport("in.sam"), Is.EqualTo(
            "\nTotal number of alignments analysed in in.sam:\t3\nTotal number duplicated alignments removed:\t1 (33.33%)\nDuplicated alignments were found at:\t1 different position(s)\n\n"
            + "Total count of deduplicated leftover sequences: 2 (66.67% of total)\n\n"));
        Assert.That(new EpigeneticsAnalyzer.BismarkDeduplication([], 0, 0, 0).FormatReport("e.sam", barcode: true), Does.Contain("(N/A%)").And.Contain("(UMI mode)"));
        Assert.That(EpigeneticsAnalyzer.DeduplicateBismark([]).Analysed, Is.EqualTo(0));
    }

    // ---- XM:Z --------------------------------------------------------------------------------------------------------------------

    [TestCase("se_d")]
    [TestCase("se_nd")]
    public void MethylationCallString_SingleEnd_EqualsBismarkXmTag(string mode)
    {
        var alignments = AlignSingle(mode);
        var xm = EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), alignments);
        var oracle = Rows("bismark_postalign_xm_oracle.tsv").Where(r => r[0] == mode).ToList();
        var actual = alignments.Select((a, i) => (a.ReadName, Xm: xm[i])).Where(x => x.Xm is not null).ToList();
        Assert.That(actual.Select(x => x.ReadName), Is.EqualTo(oracle.Select(r => r[1])));
        for (int i = 0; i < oracle.Count; i++)
            Assert.That(actual[i].Xm, Is.EqualTo(oracle[i][2]), oracle[i][1]);
        Assert.That(oracle.Count(r => r[2].Contains('H') || r[2].Contains('X')), Is.GreaterThanOrEqualTo(10), "reads with methylated non-CG calls");
    }

    [TestCase("pe_d")]
    [TestCase("pe_nd")]
    public void MethylationCallString_Paired_EqualsBismarkXmTags(string mode)
    {
        var alignments = AlignPairs(mode);
        var xm = EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), alignments);
        var oracle = Rows("bismark_postalign_xm_oracle.tsv").Where(r => r[0] == mode).ToList();
        var actual = alignments.Select((a, i) => (a.PairName, Xm: xm[i])).Where(x => x.Xm is not null).ToList();
        Assert.That(actual.Select(x => x.PairName), Is.EqualTo(oracle.Select(r => r[1])));
        for (int i = 0; i < oracle.Count; i++)
        {
            Assert.That(actual[i].Xm!.Value.Mate1, Is.EqualTo(oracle[i][2]), oracle[i][1] + " mate 1");
            Assert.That(actual[i].Xm!.Value.Mate2, Is.EqualTo(oracle[i][3]), oracle[i][1] + " mate 2");
        }
    }

    // ---- filter_non_conversion -------------------------------------------------------------------------------------------------

    private static NonConversionFilterOptions OptionsOf(string text)
    {
        var parts = text.Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var options = new NonConversionFilterOptions();
        int i = 0;
        while (i < parts.Length)
        {
            switch (parts[i++])
            {
                case "--threshold": options = options with { Threshold = int.Parse(parts[i++], CultureInfo.InvariantCulture) }; break;
                case "--consecutive": options = options with { Consecutive = true }; break;
                case "--percentage_cutoff": options = options with { PercentageCutoff = int.Parse(parts[i++], CultureInfo.InvariantCulture) }; break;
                case "--minimum_count": options = options with { MinimumCount = int.Parse(parts[i++], CultureInfo.InvariantCulture) }; break;
                default: throw new InvalidOperationException(parts[i - 1]);
            }
        }
        return options;
    }

    private static IEnumerable<string[]> FilterSettings() => Directives("bismark_postalign_filter_oracle.tsv", "opts").GroupBy(r => r[1]).Select(g => g.First());

    [Test]
    public void FilterNonConversion_SingleEnd_EqualsBismarkFilter()
    {
        var alignments = AlignSingle("se_nd");
        var xm = EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), alignments);
        var uniqueNames = alignments.Where((_, i) => xm[i] is not null).Select(a => a.ReadName).ToList();
        var calls = xm.Where(x => x is not null).Select(x => x!).ToList();

        var settings = FilterSettings().ToList();
        Assert.That(settings, Has.Count.EqualTo(11));
        var removedCounts = new HashSet<int>();
        foreach (var setting in settings)
        {
            var oracle = Rows("bismark_postalign_filter_oracle.tsv").Where(r => r[0] == "se_nd" && r[1] == setting[1]).ToList();
            Assert.That(oracle.Select(r => r[2]), Is.EqualTo(uniqueNames), setting[1]);
            var result = EpigeneticsAnalyzer.FilterNonConversion(calls, OptionsOf(setting[2]));
            Assert.That(result.Removed, Is.EqualTo(oracle.Select(r => r[3] == "1").ToList()), setting[1] + " " + setting[2]);
            removedCounts.Add(result.RemovedCount);
        }

        Assert.That(removedCounts.Count, Is.GreaterThanOrEqualTo(6), "the option sets give clearly different filters");
    }

    [Test]
    public void FilterNonConversion_Paired_EqualsBismarkFilter()
    {
        var alignments = AlignPairs("pe_nd");
        var xm = EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), alignments);
        var uniqueNames = alignments.Where((_, i) => xm[i] is not null).Select(a => a.PairName).ToList();
        var calls = xm.Where(x => x is not null).Select(x => x!.Value).ToList();

        var removedCounts = new HashSet<int>();
        foreach (var setting in FilterSettings())
        {
            var oracle = Rows("bismark_postalign_filter_oracle.tsv").Where(r => r[0] == "pe_nd" && r[1] == setting[1]).ToList();
            Assert.That(oracle.Select(r => r[2]), Is.EqualTo(uniqueNames), setting[1]);
            var result = EpigeneticsAnalyzer.FilterNonConversionPairs(calls, OptionsOf(setting[2]));
            Assert.That(result.Removed, Is.EqualTo(oracle.Select(r => r[3] == "1").ToList()), setting[1] + " " + setting[2]);
            removedCounts.Add(result.RemovedCount);
        }

        Assert.That(removedCounts.Count, Is.GreaterThanOrEqualTo(5));
    }

    [TestCase("se_nd", false)]
    [TestCase("pe_nd", true)]
    public void FilterNonConversion_Report_EqualsBismarkReport(string mode, bool paired)
    {
        // the report text of the script (the last line, the elapsed time, is not part of the algorithm)
        var removed = Directives("bismark_postalign_filter_oracle.tsv", "report", 4).Where(r => r[1] == mode).ToList();
        Assert.That(removed, Has.Count.EqualTo(11));
        IReadOnlyList<bool> flagsOf(NonConversionFilterOptions o) => paired
            ? EpigeneticsAnalyzer.FilterNonConversionPairs(EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), AlignPairs(mode)).Where(x => x is not null).Select(x => x!.Value).ToList(), o).Removed
            : EpigeneticsAnalyzer.FilterNonConversion(EpigeneticsAnalyzer.BismarkMethylationCalls(Genome(), AlignSingle(mode)).Where(x => x is not null).Select(x => x!).ToList(), o).Removed;
        foreach (var report in removed)
        {
            var options = OptionsOf(FilterSettings().Single(s => s[1] == report[2])[2]);
            var flags = flagsOf(options);
            var result = new EpigeneticsAnalyzer.NonConversionFilterResult(flags, flags.Count);
            string expected = report[3].Split(" || ")[0].Replace(" | ", "\n") + "\n\n";
            Assert.That(result.FormatReport("in.bam", options, paired), Is.EqualTo(expected), report[2]);
        }
    }

    [Test]
    public void FilterNonConversion_HandCases()
    {
        // threshold: >= 3 methylated non-CG calls anywhere; CG calls (Z/z) do not count
        var result = EpigeneticsAnalyzer.FilterNonConversion(["HHH", "HHZZ", "HhH.X", "..Z.z.Z", "XxHhXx", ""]);
        Assert.That(result.Removed, Is.EqualTo(new[] { true, false, true, false, true, false }));

        // consecutive: an unmethylated call of any context (z, h, x) restarts the count
        var consecutive = EpigeneticsAnalyzer.FilterNonConversion(["HHhHH", "HHzH", "HHH", "HXxHX", "HHXh"], new NonConversionFilterOptions { Consecutive = true });
        Assert.That(consecutive.Removed, Is.EqualTo(new[] { false, false, true, false, true }));

        // percentage: needs the minimum count of non-CG calls; the percentage is rounded to one decimal before the comparison with the cut-off
        var pct = new NonConversionFilterOptions { PercentageCutoff = 20, MinimumCount = 5 };
        Assert.That(EpigeneticsAnalyzer.FilterNonConversion(["Hhhhh", "HHhhh", "Hhhh", "HHHHH", "HHhhhhhhhh"], pct).Removed, Is.EqualTo(new[] { true, true, false, true, true }));
        // the percentage is printed with one decimal before it is compared: 399/2000*100 = 19.950000000000003 prints "20.0" (removed), 797/4000*100 = 19.925 prints "19.9" (kept)
        string toTwenty = new string('H', 399) + new string('h', 1601);
        string belowTwenty = new string('H', 797) + new string('h', 3203);
        Assert.That(EpigeneticsAnalyzer.FilterNonConversion([toTwenty, belowTwenty], new NonConversionFilterOptions { PercentageCutoff = 20 }).Removed, Is.EqualTo(new[] { true, false }));
    }

    [Test]
    public void FilterNonConversion_Pairs_OneMateFailsThePair_AndEmptyCallsDie()
    {
        var result = EpigeneticsAnalyzer.FilterNonConversionPairs([("...", "HHH"), ("HHH", "..."), ("HH", "HH"), ("...", "...")]);
        Assert.That(result.Removed, Is.EqualTo(new[] { true, true, false, false }));
        Assert.That(result.Analysed, Is.EqualTo(4));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversionPairs([("", "HHH")]));
    }

    [Test]
    public void FilterNonConversion_ValidatesLikeTheScript()
    {
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversion(["H"], new NonConversionFilterOptions { Threshold = 0 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversion(["H"], new NonConversionFilterOptions { PercentageCutoff = 101 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversion(["H"], new NonConversionFilterOptions { PercentageCutoff = -1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversion(["H"], new NonConversionFilterOptions { PercentageCutoff = 10, MinimumCount = 0 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNonConversion(["H"], new NonConversionFilterOptions { PercentageCutoff = 10, Consecutive = true }));
        Assert.That(new EpigeneticsAnalyzer.NonConversionFilterResult([], 0).FormatReport("e.bam"), Does.Contain("(N/A%)"));
    }

    // ---- bismark2bedGraph ----------------------------------------------------------------------------------------------------------

    private static IReadOnlyList<EpigeneticsAnalyzer.BismarkCallFile> Reorder(IReadOnlyList<EpigeneticsAnalyzer.BismarkCallFile> files, params string[] prefixes) =>
        prefixes.Select(p => files.Single(f => f.Name.StartsWith(p, StringComparison.Ordinal))).ToList();

    private static IReadOnlyDictionary<string, IReadOnlyList<EpigeneticsAnalyzer.MethylationSite>> Sites(string mode) =>
        IsPaired(mode)
            ? EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairAlignments(Genome(), AlignPairs(mode))
            : EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(Genome(), AlignSingle(mode));

    private static List<string> OracleLines(string[][] rows, string mode, string setting, string kind) =>
        rows.Where(r => r[0] == mode && r[1] == setting && r[2] == kind).Select(r => r[3]).ToList();

    private static readonly Lazy<string[][]> _bedGraphRowsLazy = new(() => Rows("bismark_postalign_bedgraph_oracle.tsv.gz").ToArray(), System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static string[][] BedGraphRows() => _bedGraphRowsLazy.Value;

    private static List<string> Lines(string text) => text.Split('\n').Where(l => l.Length > 0).ToList();

    [TestCase("se_d", "cpg", 1, false, "CpG")]
    [TestCase("se_d", "cut3", 3, false, "CpG")]
    [TestCase("se_d", "cx", 1, true, "CHG,CHH,CpG")]
    [TestCase("se_nd", "cpg", 1, false, "CpG")]
    [TestCase("se_nd", "cut3", 3, false, "CpG")]
    [TestCase("se_nd", "cpg_zero", 1, false, "CpG")]
    [TestCase("se_nd", "cx", 1, true, "CHG,CHH,CpG")]
    [TestCase("se_nd", "cx_cpgfirst", 2, true, "CpG,CHG,CHH")]
    [TestCase("pe_nd", "cpg", 1, false, "CpG")]
    [TestCase("pe_nd", "cut3", 3, false, "CpG")]
    [TestCase("pe_nd", "cx", 1, true, "CHG,CHH,CpG")]
    [TestCase("pe_nd", "cpg_zero", 1, false, "CpG")]
    [TestCase("pe_nd", "cx_cpgfirst", 2, true, "CpG,CHG,CHH")]
    public void BedGraph_EqualsBismark2BedGraph(string mode, string setting, int cutoff, bool cx, string fileOrder)
    {
        var files = Reorder(EpigeneticsAnalyzer.ToBismarkCallFiles("x", Sites(mode)), fileOrder.Split(','));
        var result = EpigeneticsAnalyzer.ConvertBismarkToBedGraph(files, cutoff, cx);
        var rows = BedGraphRows();
        Assert.That(Lines(result.FormatBedGraph()), Is.EqualTo(OracleLines(rows, mode, setting, "bedGraph")));
        Assert.That(Lines(result.FormatCoverage()), Is.EqualTo(OracleLines(rows, mode, setting, "cov")));
        if (setting.EndsWith("zero", StringComparison.Ordinal))
            Assert.That(Lines(result.FormatZeroBasedCoverage()), Is.EqualTo(OracleLines(rows, mode, setting, "zero.cov")));
    }

    [Test]
    public void BedGraph_CorpusIsInformative()
    {
        var rows = BedGraphRows();
        Assert.That(OracleLines(rows, "se_nd", "cpg", "cov").Count, Is.GreaterThan(200));
        Assert.That(OracleLines(rows, "se_nd", "cx", "cov").Count, Is.GreaterThan(OracleLines(rows, "se_nd", "cpg", "cov").Count * 3), "CX adds the CHG/CHH positions");
        Assert.That(OracleLines(rows, "se_nd", "cut3", "cov").Count, Is.LessThan(OracleLines(rows, "se_nd", "cpg", "cov").Count));
        // percentages that need the 15-significant-digit format
        Assert.That(OracleLines(rows, "se_nd", "cpg", "bedGraph").Skip(1).Any(l => l.Split('\t')[3].Length > 12), Is.True);
    }

    [TestCase("cpg", 1, false, "CpG")]
    [TestCase("cx_chg_chh_cpg", 1, true, "CHG,CHH,CpG")]
    [TestCase("cx_cpg_chg_chh", 1, true, "CpG,CHG,CHH")]
    [TestCase("cx_chh_chg", 2, true, "CHH,CHG,CpG")]
    public void BedGraph_HandWrittenFiles_OrderOfChromosomesFollowsTemporaryFileNames(string setting, int cutoff, bool cx, string fileOrder)
    {
        var rows = BedGraphRows();
        var files = fileOrder.Split(',').Select(p =>
        {
            string name = p + "_context_hand.txt";
            var lines = new List<string> { "Bismark methylation extractor version v0.24.2" };
            lines.AddRange(rows.Where(r => r[0] == "hand" && r[1] == "input" && r[2] == name).Select(r => r[3]));
            return EpigeneticsAnalyzer.ParseMethylationExtractorOutput(name, lines);
        }).ToList();
        var result = EpigeneticsAnalyzer.ConvertBismarkToBedGraph(files, cutoff, cx);
        Assert.That(Lines(result.FormatBedGraph()), Is.EqualTo(OracleLines(rows, "hand", setting, "bedGraph")));
        Assert.That(Lines(result.FormatCoverage()), Is.EqualTo(OracleLines(rows, "hand", setting, "cov")));
    }

    [Test]
    public void BedGraph_ParserDropsInconsistentCallsAndHeaders()
    {
        var file = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_t.txt",
        [
            "Bismark methylation extractor version v0.24.2",
            "a\t+\tchr1\t10\tZ", "b\t-\tchr1\t10\tz", "c\t+\tchr1\t10\tz",      // + with z: inconsistent, dropped
            "d\t-\tchr1\t11\tZ",                                                 // - with Z: dropped
            "Bismark methylation extractor version v9",                          // a stray version line is skipped
            "e\t+\tchr2\t4\tZ",
        ]);
        Assert.That(file.Calls, Is.EqualTo(new[]
        {
            new EpigeneticsAnalyzer.BismarkCytosineCalls("chr1", 10, 1, 1),
            new EpigeneticsAnalyzer.BismarkCytosineCalls("chr2", 4, 1, 0),
        }));
        var noHeader = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CHH_context_t.txt", ["a\t+\tchr1\t10\tH", "b\t-\tchr1\t10\th"], noHeader: true);
        Assert.That(noHeader.Calls, Is.EqualTo(new[] { new EpigeneticsAnalyzer.BismarkCytosineCalls("chr1", 10, 1, 1) }));
    }

    [Test]
    public void BedGraph_RealExtractorHead_ParsesAndConvertsLikeTheCoverageOracle()
    {
        // the first 40 calls of the CpG context file of the single-end run: aggregated positions equal the first positions of the oracle's cov
        var lines = Resource("bismark_postalign_extractor_cpg_head.txt").Split('\n').Where(l => l.Length > 0).ToList();
        var file = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_reads_bismark_bt2.txt", lines);
        Assert.That(file.Calls.Sum(c => c.Methylated + c.Unmethylated), Is.EqualTo(lines.Count - 1));
        var result = EpigeneticsAnalyzer.ConvertBismarkToBedGraph([file]);
        var oracle = OracleLines(BedGraphRows(), "se_nd", "cpg", "cov");
        foreach (var line in Lines(result.FormatCoverage()))
        {
            var f = line.Split('\t');
            // positions of the head that the whole file covers with the same counts (reads of the head are the first reads of the file: later reads can add counts)
            Assert.That(oracle.Any(o => o.StartsWith(f[0] + "\t" + f[1] + "\t", StringComparison.Ordinal)), Is.True, line);
        }
    }

    [Test]
    public void BedGraph_Validation()
    {
        var calls = new EpigeneticsAnalyzer.BismarkCallFile("CHH_context_x.txt", [new EpigeneticsAnalyzer.BismarkCytosineCalls("chr1", 5, 1, 0)]);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([calls]), "no file starts with CpG");
        Assert.DoesNotThrow(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([calls], cxContext: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([calls], 0, true));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph(
            [new EpigeneticsAnalyzer.BismarkCallFile("CpG_a", [new EpigeneticsAnalyzer.BismarkCytosineCalls("a|b", 1, 1, 0), new EpigeneticsAnalyzer.BismarkCytosineCalls("a_b", 1, 1, 0)])]));
        // 1/3 and 2/3 as Perl prints them (15 significant digits)
        var r = EpigeneticsAnalyzer.ConvertBismarkToBedGraph([new EpigeneticsAnalyzer.BismarkCallFile("CpG_a", [
            new EpigeneticsAnalyzer.BismarkCytosineCalls("c", 1, 1, 2), new EpigeneticsAnalyzer.BismarkCytosineCalls("c", 2, 2, 1),
            new EpigeneticsAnalyzer.BismarkCytosineCalls("c", 3, 0, 4), new EpigeneticsAnalyzer.BismarkCytosineCalls("c", 4, 4, 0), new EpigeneticsAnalyzer.BismarkCytosineCalls("c", 5, 1, 99999)])]);
        Assert.That(Lines(r.FormatBedGraph()), Is.EqualTo(new[] { "track type=bedGraph", "c\t0\t1\t33.3333333333333", "c\t1\t2\t66.6666666666667", "c\t2\t3\t0", "c\t3\t4\t100", "c\t4\t5\t0.001" }));
    }

    // ---- coverage2cytosine ---------------------------------------------------------------------------------------------------------

    private static readonly Lazy<string[][]> _cytosineRowsLazy = new(() => Rows("bismark_postalign_cytosine_oracle.tsv.gz", 6).ToArray(), System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static string[][] CytosineRows() => _cytosineRowsLazy.Value;

    private static CytosineReportOptions OptionsOf(string text, out bool drach, out int drachThreshold)
    {
        var parts = text == "-" ? [] : text.Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var options = new CytosineReportOptions();
        drach = false;
        drachThreshold = 0;
        int threshold = 0;
        int i = 0;
        while (i < parts.Length)
        {
            switch (parts[i++])
            {
                case "--CX": options = options with { CxContext = true }; break;
                case "--zero_based": options = options with { ZeroBased = true }; break;
                case "--ff": options = options with { TetraContext = true }; break;
                case "--coverage_threshold": threshold = int.Parse(parts[i++], CultureInfo.InvariantCulture); options = options with { Threshold = threshold }; break;
                case "--nome-seq": options = options with { NomeSeq = true }; break;
                case "--gc": options = options with { GcContext = true }; break;
                case "--merge_CpG": options = options with { MergeCpG = true }; break;
                case "--discordance": options = options with { Discordance = int.Parse(parts[i++], CultureInfo.InvariantCulture) }; break;
                case "--drach": drach = true; break;
                default: throw new InvalidOperationException(parts[i - 1]);
            }
        }
        drachThreshold = threshold;
        return options;
    }

    private static IReadOnlyList<BismarkCoverageRecord> CoverageInput(string corpus, string cov)
    {
        if (corpus == "pipeline")
            return EpigeneticsAnalyzer.ParseBismarkCoverage(OracleLines(BedGraphRows(), "se_nd", cov, "cov"));
        string file = cov == "edge" ? "bismark_postalign_edge.cov" : "bismark_postalign_edge_clean.cov";
        return EpigeneticsAnalyzer.ParseBismarkCoverage(Resource(file).Split('\n'));
    }

    private static IEnumerable<TestCaseData> CytosineCases()
    {
        var rows = CytosineRows();
        foreach (var g in rows.GroupBy(r => (Corpus: r[0], Setting: r[1], Options: r[2], Cov: r[3])))
            yield return new TestCaseData(g.Key.Corpus, g.Key.Setting, g.Key.Options, g.Key.Cov).SetName($"Cytosine_{g.Key.Corpus}_{g.Key.Setting}_EqualsCoverage2Cytosine");
    }

    [TestCaseSource(nameof(CytosineCases))]
    public void CytosineReport_EqualsCoverage2Cytosine(string corpus, string setting, string optionText, string cov)
    {
        var oracle = CytosineRows().Where(r => r[0] == corpus && r[1] == setting).GroupBy(r => r[4]).ToDictionary(g => g.Key, g => g.Select(r => r[5]).ToList());
        var genome = corpus == "pipeline" ? ReadFasta("bismark_aligner_genome.fa") : ReadFasta("bismark_postalign_edge_genome.fa");
        var coverage = CoverageInput(corpus, cov);
        var options = OptionsOf(optionText, out bool drach, out int threshold);

        var actual = new Dictionary<string, List<string>>();
        if (drach)
        {
            var d = EpigeneticsAnalyzer.GenerateDrachReport(genome, coverage, threshold);
            actual["x_DRACH_report.txt"] = Lines(d.FormatReport());
            actual["x_DRACH.cov"] = Lines(d.FormatCoverage());
        }
        else
        {
            var r = EpigeneticsAnalyzer.GenerateCytosineReport(genome, coverage, options);
            string prefix = options.NomeSeq ? "NOMe.CpG_report.txt" : options.CxContext ? "CX_report.txt" : "CpG_report.txt";
            actual[prefix] = Lines(r.FormatReport());
            actual["cytosine_context_summary.txt"] = Lines(r.FormatContextSummary());
            if (options.NomeSeq) actual["NOMe.CpG.cov"] = Lines(EpigeneticsAnalyzer.FormatSixDecimalCoverage(r.NomeCoverage));
            if (options.NomeSeq || options.GcContext)
            {
                string gc = options.NomeSeq ? "NOMe." : string.Empty;
                actual[gc + "GpC_report.txt"] = Lines(EpigeneticsAnalyzer.FormatCytosineRows(r.GpCRows));
                actual[gc + "GpC.cov"] = Lines(EpigeneticsAnalyzer.FormatSixDecimalCoverage(r.GpCCoverage));
            }
            if (options.MergeCpG)
            {
                actual["CpG_report.merged_CpG_evidence.cov"] = Lines(EpigeneticsAnalyzer.FormatSixDecimalCoverage(r.MergedCpG));
                if (options.Discordance is not null)
                    actual["CpG_report.discordant_CpG_evidence.cov"] = Lines(EpigeneticsAnalyzer.FormatSixDecimalCoverage(r.DiscordantCpG));
            }
        }

        Assert.That(actual.Keys.OrderBy(k => k, StringComparer.Ordinal), Is.EqualTo(oracle.Keys.OrderBy(k => k, StringComparer.Ordinal)), "the same files");
        foreach (var (file, lines) in oracle)
            Assert.That(actual[file], Is.EqualTo(lines), file);
    }

    [Test]
    public void CytosineReport_CorpusIsInformative()
    {
        var rows = CytosineRows();
        int Count(string corpus, string setting, string file) => rows.Count(r => r[0] == corpus && r[1] == setting && r[4] == file);
        Assert.That(Count("pipeline", "cx", "CX_report.txt"), Is.GreaterThan(8000));
        Assert.That(Count("pipeline", "cpg", "CpG_report.txt"), Is.GreaterThan(500));
        Assert.That(Count("pipeline", "merge_disc20", "CpG_report.discordant_CpG_evidence.cov"), Is.GreaterThanOrEqualTo(2));
        Assert.That(Count("pipeline", "nome", "NOMe.GpC_report.txt"), Is.GreaterThan(20));
        Assert.That(Count("pipeline", "drach", "x_DRACH_report.txt"), Is.GreaterThan(5));
        Assert.That(Count("edge", "merge_disc30", "CpG_report.discordant_CpG_evidence.cov"), Is.GreaterThanOrEqualTo(2));
        Assert.That(Count("edge", "cx_zero_ff", "CX_report.txt"), Is.GreaterThan(200));
        Assert.That(rows.Any(r => r[0] == "edge" && r[4] == "CpG_report.txt" && r[5].Split('\t').Length == 7 && r[5].Contains("\t0\t0\tCG")), Is.True, "zero-coverage rows are reported");
    }

    [Test]
    public void CytosineReport_HandCases()
    {
        // chromosome ACGTCG: top-strand C at 2 and 5, bottom-strand (G) at 3 and 6; the last base (6) and a top C that has no full trinucleotide are skipped
        var genome = new[] { new KeyValuePair<string, string>("c", "aacgtcgcgaaa") };
        var report = EpigeneticsAnalyzer.GenerateCytosineReport(genome, [new BismarkCoverageRecord("c", 3, 3, 100, 2, 0), new BismarkCoverageRecord("c", 4, 4, 0, 0, 1)]);
        Assert.That(report.Rows.Select(r => $"{r.Position}{r.Strand}{r.Methylated}/{r.Unmethylated}{r.Context}{r.Trinucleotide}"),
            Is.EqualTo(new[] { "3+2/0CGCGT", "4-0/1CGCGT", "6+0/0CGCGC", "7-0/0CGCGA", "8+0/0CGCGA", "9-0/0CGCGC" }));
        // threshold and CX
        var cx = EpigeneticsAnalyzer.GenerateCytosineReport(genome, [new BismarkCoverageRecord("c", 3, 3, 100, 2, 0)], new CytosineReportOptions { CxContext = true, Threshold = 1 });
        Assert.That(cx.Rows, Has.Count.EqualTo(1));
        Assert.That(cx.Rows[0].Trinucleotide, Is.EqualTo("CGT"));
    }

    [Test]
    public void CytosineReport_OptionsValidateLikeTheScript()
    {
        var genome = new[] { new KeyValuePair<string, string>("c", "ACGTACGT") };
        BismarkCoverageRecord[] none = [];
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { MergeCpG = true, CxContext = true }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { NomeSeq = true, CxContext = true }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { NomeSeq = true, MergeCpG = true }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { Discordance = 10 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { MergeCpG = true, Discordance = 0 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { MergeCpG = true, Discordance = 101 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { MergeCpG = true, Threshold = 2 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { Threshold = -1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport([new("a", "ACG"), new("a", "ACG")], none));
        // NOMe-seq sets the threshold to 1: nothing without coverage
        Assert.That(EpigeneticsAnalyzer.GenerateCytosineReport(genome, none, new CytosineReportOptions { NomeSeq = true }).Rows, Is.Empty);
    }

    // ---- exact number formatting -----------------------------------------------------------------------------------------------------

    [Test]
    public void SixDecimalPercentage_BreaksExactTiesToEven_LikeC()
    {
        // 1/512 * 100 = 0.1953125 exactly: sprintf("%.6f") gives 0.195312 (round half to even), .NET "F6" gives 0.195313
        var line = EpigeneticsAnalyzer.FormatSixDecimalCoverage([new BismarkCoverageRecord("c", 5, 5, 1.0 / 512 * 100, 1, 511)]);
        Assert.That(line, Is.EqualTo("c\t5\t5\t0.195312\t1\t511\n"));
        // the edge oracle contains the same pair of counts
        Assert.That(CytosineRows().Any(r => r[0] == "edge" && r[5].EndsWith("\t1\t511", StringComparison.Ordinal) && r[5].Contains("0.195312")), Is.True);
        Assert.That(EpigeneticsAnalyzer.FormatSixDecimalCoverage([new BismarkCoverageRecord("c", 5, 5, 2.5, 1, 39)]), Is.EqualTo("c\t5\t5\t2.500000\t1\t39\n"));
        Assert.That(EpigeneticsAnalyzer.FormatSixDecimalCoverage([new BismarkCoverageRecord("c", 5, 5, 100, 7, 0)]), Is.EqualTo("c\t5\t5\t100.000000\t7\t0\n"));
    }
}
