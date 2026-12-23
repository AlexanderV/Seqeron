using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.IO;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Hostile but small inputs that used to crash, hang or exhaust memory (B20 audit round 2, A2-1, A2-3 to A2-6).
/// Each work item is bounded: the sizes are chosen so that the former super-linear walks could not finish.
/// </summary>
[TestFixture]
[Category("IO")]
public class IoRobustnessTests
{
    private static readonly TimeSpan Bound = TimeSpan.FromSeconds(30);

    private static T Timed<T>(Func<T> action)
    {
        var watch = Stopwatch.StartNew();
        T result = action();
        Assert.That(watch.Elapsed, Is.LessThan(Bound));
        return result;
    }

    private static string[] Gtf(string gff3) => Timed(() =>
    {
        using var writer = new StringWriter { NewLine = "\n" };
        GffParser.WriteToStream(writer, GffParser.Parse(gff3), GffParser.GffFormat.GTF);
        return writer.ToString().Split('\n', StringSplitOptions.RemoveEmptyEntries);
    });

    private static string Line(string type, string attributes) =>
        $"chr1\tt\t{type}\t1\t10\t.\t+\t{(type == "CDS" ? "0" : ".")}\t{attributes}\n";

    private static (string Gene, string Transcript) Ids(string gtfLine)
    {
        string Value(string tag) => Regex.Match(gtfLine, tag + " \"([^\"]*)\"").Groups[1].Value;
        return (Value("gene_id"), Value("transcript_id"));
    }

    // ── A2-1: GTF identifiers over Parent graphs ──────────────────────────────────────────

    [TestCase("exon", TestName = "Gtf_PartChain_100000Levels_NoStackOverflow")]
    [TestCase("mRNA", TestName = "Gtf_TranscriptChain_100000Levels_Linear")]
    public void Gtf_DeepParentChain_TakesTheRootGene(string type)
    {
        const int depth = 100_000;
        var gff = new StringBuilder("##gff-version 3\n")
            .Append(Line("gene", "ID=g"))
            .Append(Line("mRNA", "ID=n0;Parent=g"));
        for (int i = 1; i <= depth; i++)
            gff.Append(Line(type, $"ID=n{i};Parent=n{i - 1}"));

        var lines = Gtf(gff.ToString());

        Assert.That(lines, Has.Length.EqualTo(depth + 2));
        Assert.That(Ids(lines[^1]), Is.EqualTo(("g", type == "exon" ? "n0" : $"n{depth}")));
    }

    [Test]
    public void Gtf_DiamondParentGraph_VisitsEachFeatureOnce()
    {
        // 100 levels of two parts, each naming both parts of the level above: 2^100 Parent paths.
        const int levels = 100;
        var gff = new StringBuilder("##gff-version 3\n")
            .Append(Line("gene", "ID=g"))
            .Append(Line("mRNA", "ID=t1;Parent=g"))
            .Append(Line("mRNA", "ID=t2;Parent=g"))
            .Append(Line("exon", "ID=a0;Parent=t1"))
            .Append(Line("exon", "ID=b0;Parent=t2"));
        for (int i = 1; i <= levels; i++)
        {
            gff.Append(Line("exon", $"ID=a{i};Parent=a{i - 1},b{i - 1}"));
            gff.Append(Line("exon", $"ID=b{i};Parent=a{i - 1},b{i - 1}"));
        }

        var lines = Gtf(gff.ToString());

        // gene + 2 transcripts + the two first exons + one line per transcript for every deeper exon.
        Assert.That(lines, Has.Length.EqualTo(3 + 2 + 2 * levels * 2));
        Assert.That(lines[^2..].Select(Ids), Is.EqualTo(new[] { ("g", "t1"), ("g", "t2") }));
    }

    [Test]
    public void Gtf_ParentCycle_UsesWhatReachesTheCycleFromOutside()
    {
        var closed = Gtf("##gff-version 3\n" + Line("exon", "ID=a;Parent=b") + Line("exon", "ID=b;Parent=a"));
        Assert.That(closed.Select(Ids), Is.EqualTo(new[] { ("b", "b"), ("a", "a") }));

        // a <-> b, and a also belongs to transcript t: both members of the cycle belong to t, in either order.
        var open = Gtf("##gff-version 3\n" + Line("gene", "ID=g") + Line("mRNA", "ID=t;Parent=g") +
            Line("exon", "ID=a;Parent=b,t") + Line("exon", "ID=b;Parent=a") + Line("exon", "ID=c;Parent=b"));
        Assert.That(open.Skip(2).Select(Ids), Is.All.EqualTo(("g", "t")));
    }

    [Test]
    public void BuildGeneModels_DeepAndDiamondParentGraphs_ListEachPartOncePerParent()
    {
        const int depth = 100_000, levels = 100;
        var gff = new StringBuilder("##gff-version 3\n").Append(Line("gene", "ID=g")).Append(Line("mRNA", "ID=n0;Parent=g"));
        for (int i = 1; i <= depth; i++)
            gff.Append(Line("exon", $"ID=n{i};Parent=n{i - 1}"));
        gff.Append(Line("gene", "ID=h")).Append(Line("exon", "ID=a0;Parent=h")).Append(Line("exon", "ID=b0;Parent=h"));
        for (int i = 1; i <= levels; i++)
        {
            gff.Append(Line("exon", $"ID=a{i};Parent=a{i - 1},b{i - 1}"));
            gff.Append(Line("exon", $"ID=b{i};Parent=a{i - 1},b{i - 1}"));
        }

        var models = Timed(() => GffParser.BuildGeneModels(GffParser.Parse(gff.ToString())).ToList());

        Assert.That(models[0].Exons, Has.Count.EqualTo(depth));
        Assert.That(models[0].Exons[^1].Attributes["ID"], Is.EqualTo($"n{depth}"));
        Assert.That(models[1].Exons, Has.Count.EqualTo(2 + 2 * levels * 2));
    }

    // ── A2-3: CONTIG / CO gap lengths ─────────────────────────────────────────────────────

    [TestCase("join(gap(2000000000),gap(2000000000))")]
    [TestCase("join(gap(2147483647),A.1:1..5)")]
    [TestCase("join(A.1:1..2147483647,gap(5))")]
    public void AssembleContig_LongerThanAString_Throws(string contig)
    {
        Assert.That(() => FeatureLocationHelper.AssembleContig(contig, (_, _) => "ACGTA"),
            Throws.TypeOf<InvalidOperationException>().With.Message.Contains("1073741791"));
    }

    [Test]
    public void AssembleContig_HugeUnknownGapLength_Throws()
    {
        Assert.That(() => FeatureLocationHelper.AssembleContig("join(gap(),gap())", (_, _) => "A", int.MaxValue),
            Throws.TypeOf<InvalidOperationException>());
    }

    // ── A2-4: absolute error counts beyond the adapter length ─────────────────────────────

    // cutadaptLength: cutadapt 5.2 BackAdapter(max_errors=1000).match_to(read).rstart.
    [TestCase("AGATCGGAAGAGC", "ACGTACGTAGATCGGAAGAGCACAC", 3, true, 0)]
    [TestCase("AGATCGGAAGAGC", "TTTTTTTTTT", 3, true, 6)]
    [TestCase("ACGT", "GGGGGGGG", 4, false, 0)]
    [TestCase("ACGNNNTT", "CCCCACGAAATTCC", 3, true, 4)]
    public void TrimAdapter_HugeErrorCount_EqualsTheAdapterLength(
        string adapter, string read, int overlap, bool indels, int cutadaptLength)
    {
        var record = new FastqRecord("r", "", read, new string('I', read.Length), Enumerable.Repeat(40, read.Length).ToArray());
        string expected = FastqParser.TrimAdapter(record, adapter, overlap, adapter.Length, indels).Sequence;

        foreach (double errorRate in new[] { 1000, 2e9, int.MaxValue, 1e18, double.MaxValue, double.PositiveInfinity })
        {
            var trimmed = Timed(() => FastqParser.TrimAdapter(record, adapter, overlap, errorRate, indels));
            Assert.That(trimmed.Sequence, Is.EqualTo(expected), $"errorRate {errorRate}");
        }

        Assert.That(expected, Has.Length.EqualTo(cutadaptLength));
    }

    // ── A2-5: 64-bit BED lengths ──────────────────────────────────────────────────────────

    [Test]
    public void CalculateStatistics_SumBeyondInt64_SaturatesAndKeepsTheExactMean()
    {
        var records = BedParser.Parse(
            $"chr1\t0\t{long.MaxValue}\nchr1\t0\t{long.MaxValue}\n", BedParser.BedFormat.BED3).ToList();

        var stats = BedParser.CalculateStatistics(records);

        Assert.That(stats.TotalBases, Is.EqualTo(long.MaxValue));
        Assert.That(stats.AverageLength, Is.EqualTo((double)long.MaxValue));
        Assert.That(stats.MinLength, Is.EqualTo(long.MaxValue));
    }

    [Test]
    public void GetTotalBlockLength_SumBeyondInt64_Saturates()
    {
        var record = new BedParser.BedRecord("chr1", 0, long.MaxValue, BlockCount: 2,
            BlockSizes: new[] { long.MaxValue, long.MaxValue }, BlockStarts: new long[] { 0, 0 });

        Assert.That(BedParser.GetTotalBlockLength(record), Is.EqualTo(long.MaxValue));
    }

    // ── A2-6: quadratic work on long input ────────────────────────────────────────────────

    [Test]
    public void ParseClustal_ManyBlocksWithResidueCounts_IsLinear()
    {
        const int blocks = 100_000;
        var text = new StringBuilder("CLUSTAL W\n\n");
        for (int i = 1; i <= blocks; i++)
            text.Append(CultureInfo.InvariantCulture, $"s ACGTACGT-A {9 * i}\n\n");

        var rows = Timed(() => SequenceIO.ParseClustal(new StringReader(text.ToString())).ToList());

        Assert.That(rows.Single().Sequence, Has.Length.EqualTo(10 * blocks));
    }

    private static string LongMalformedNumber => new string('1', 200_000) + "x";

    [Test]
    public void VcfValidation_LongMalformedFloat_IsRejectedQuickly()
    {
        string vcf = "##fileformat=VCFv4.3\n##INFO=<ID=F,Number=1,Type=Float,Description=\"f\">\n" +
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
            $"1\t1\t.\tA\tC\t{LongMalformedNumber}\t.\tF={LongMalformedNumber}\n";

        var diagnostics = Timed(() => VcfParser.Validate(vcf).ToList());

        Assert.That(diagnostics, Is.Not.Empty);
    }

    [TestCase("XX:f:")]
    [TestCase("XX:B:f,")]
    public void Sam_LongMalformedFloatTag_IsRejectedQuickly(string tag)
    {
        string sam = $"r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\t{tag}{LongMalformedNumber}\n";

        var watch = Stopwatch.StartNew();
        Assert.That(() => SequenceIO.ParseSam(new StringReader(sam)).ToList(), Throws.TypeOf<FormatException>());
        Assert.That(watch.Elapsed, Is.LessThan(Bound));
    }

    // The rewritten patterns against the specification's own ([0-9]*\.?[0-9]+), over every short string.
    [Test]
    public void FloatPatterns_AcceptTheSameStringsAsTheSpecificationPatterns()
    {
        var vcfOld = new Regex(@"^([-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?|[-+]?([Ii][Nn][Ff]([Ii][Nn][Ii][Tt][Yy])?|[Nn][Aa][Nn]))$");
        var samOld = new Regex(@"^[-+]?([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?|inf|infinity|nan)\z", RegexOptions.IgnoreCase);
        const string alphabet = "07.eE+-x\n";

        var strings = new List<string> { "" };
        for (int from = 0, length = 1; length <= 5; length++)
        {
            int to = strings.Count;
            for (int i = from; i < to; i++)
                foreach (char c in alphabet)
                    strings.Add(strings[i] + c);
            from = to;
        }

        strings.AddRange(new[] { "inf", "-Infinity", "+NaN", "infinit", "1.5e+10", "12.34E-5" });

        var differing = strings.Where(s => s.Length > 0).Where(s =>
            vcfOld.IsMatch(s) != VcfFloat(s) || samOld.IsMatch(s) != SamFloat(s)).Take(5).ToList();

        Assert.That(differing, Is.Empty);

        static Regex Current(Type type, string name) => (Regex)type
            .GetMethod(name, System.Reflection.BindingFlags.NonPublic | System.Reflection.BindingFlags.Static)!
            .Invoke(null, null)!;
        bool VcfFloat(string s) => Current(typeof(VcfParser), "FloatRegex").IsMatch(s);
        bool SamFloat(string s) => Current(typeof(SequenceIO), "SamFloatRegex").IsMatch(s);
    }
}
