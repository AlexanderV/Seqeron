// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R4-A9) — the file layout of coverage2cytosine: --split_by_chromosome, --gzip and the -o suffix drop.
// Oracle: TestData/Epigenetics/bismark_c2c_layout_oracle.tsv.gz, built by tools/review/oracles/B15/bismark_c2c_layout_oracle.py from the real Perl script of Bismark v0.24.2
// (https://github.com/FelixKrueger/Bismark, tag v0.24.2) run on the edge-case corpus (six chromosomes, one returning in a later coverage block, one absent from the genome, one uncovered).
// Every file name and every line of every file is compared; gzip files are compared after decompression.

using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BismarkCoverageRecord = EpigeneticsAnalyzer.BismarkCoverageRecord;
using CytosineReportOptions = EpigeneticsAnalyzer.CytosineReportOptions;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkLayout_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BismarkLayout_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(name.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(stream, CompressionMode.Decompress) : stream);
        return reader.ReadToEnd();
    }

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

    private static readonly Lazy<string[][]> _rowsLazy = new(() => Resource("bismark_c2c_layout_oracle.tsv.gz").Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t', 6)).ToArray(), System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static string[][] OracleRows() => _rowsLazy.Value;

    private static List<string> Lines(string text) => text.Split('\n').Where(l => l.Length > 0).ToList();

    private static byte[] Decompress(byte[] bytes)
    {
        using var input = new MemoryStream(bytes);
        using var gz = new GZipStream(input, CompressionMode.Decompress);
        using var output = new MemoryStream();
        gz.CopyTo(output);
        return output.ToArray();
    }

    private static CytosineReportOptions OptionsOf(string text, out bool drach, out int threshold)
    {
        var parts = text == "-" ? [] : text.Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var options = new CytosineReportOptions();
        drach = false;
        threshold = 0;
        for (int i = 0; i < parts.Length;)
        {
            switch (parts[i++])
            {
                case "--CX": options = options with { CxContext = true }; break;
                case "--zero_based": options = options with { ZeroBased = true }; break;
                case "--ff": options = options with { TetraContext = true }; break;
                case "--coverage_threshold": threshold = int.Parse(parts[i++]); options = options with { Threshold = threshold }; break;
                case "--nome-seq": options = options with { NomeSeq = true }; break;
                case "--gc": options = options with { GcContext = true }; break;
                case "--merge_CpG": options = options with { MergeCpG = true }; break;
                case "--discordance": options = options with { Discordance = int.Parse(parts[i++]) }; break;
                case "--split_by_chromosome": options = options with { SplitByChromosome = true }; break;
                case "--gzip": options = options with { Gzip = true }; break;
                case "--drach": drach = true; break;
                default: throw new InvalidOperationException(parts[i - 1]);
            }
        }

        return options;
    }

    private static bool IsBedGraphSetting(string setting) => setting.StartsWith("bg_", StringComparison.Ordinal);

    private static IEnumerable<TestCaseData> Cases() =>
        OracleRows().Where(r => !IsBedGraphSetting(r[0])).GroupBy(r => (Setting: r[0], Options: r[1], Name: r[2], Cov: r[3])).Select(g => new TestCaseData(g.Key.Setting, g.Key.Options, g.Key.Name, g.Key.Cov).SetName($"Layout_{g.Key.Setting}_EqualsCoverage2Cytosine"));

    [TestCaseSource(nameof(Cases))]
    public void Files_EqualCoverage2Cytosine(string setting, string optionText, string name, string cov)
    {
        var oracle = OracleRows().Where(r => r[0] == setting).GroupBy(r => r[4]).ToDictionary(g => g.Key, g => g.Select(r => r[5]).Where(l => l != "#file").ToList());
        var genome = ReadFasta("bismark_postalign_edge_genome.fa");
        var coverage = EpigeneticsAnalyzer.ParseBismarkCoverage(Resource(cov == "edge" ? "bismark_postalign_edge.cov" : "bismark_postalign_edge_clean.cov").Split('\n'));
        var options = OptionsOf(optionText, out bool drach, out int threshold);

        var files = drach
            ? EpigeneticsAnalyzer.GenerateDrachReportFiles(genome, coverage, threshold, options.SplitByChromosome, options.Gzip, name)
            : EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, coverage, options, name);

        Assert.That(files.Select(f => f.Name).OrderBy(n => n, StringComparer.Ordinal), Is.EqualTo(oracle.Keys.OrderBy(n => n, StringComparer.Ordinal)), "the same files");
        foreach (var file in files)
        {
            Assert.That(file.IsGzip, Is.EqualTo(file.Name.EndsWith(".gz", StringComparison.Ordinal)));
            string text = file.IsGzip ? Encoding.UTF8.GetString(Decompress(file.ToBytes())) : Encoding.UTF8.GetString(file.ToBytes());
            Assert.That(text, Is.EqualTo(file.Text), file.Name + " (bytes round trip)");
            Assert.That(Lines(file.Text), Is.EqualTo(oracle[file.Name]), file.Name);
        }
    }

    private static IEnumerable<TestCaseData> BedGraphCases() =>
        OracleRows().Where(r => IsBedGraphSetting(r[0]) && r[0] != "bg_input").GroupBy(r => (Setting: r[0], Options: r[1], Name: r[2]))
            .Select(g => new TestCaseData(g.Key.Setting, g.Key.Options, g.Key.Name).SetName($"Layout_{g.Key.Setting}_EqualsBismark2BedGraph"));

    [TestCaseSource(nameof(BedGraphCases))]
    public void BedGraphFiles_EqualBismark2BedGraph(string setting, string optionText, string name)
    {
        var oracle = OracleRows().Where(r => r[0] == setting).GroupBy(r => r[4]).ToDictionary(g => g.Key, g => g.Select(r => r[5]).Where(l => l != "#file").ToList());
        var input = OracleRows().Where(r => r[0] == "bg_input").Select(r => r[5]).ToList();
        var file = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_hand.txt", input, noHeader: true);
        var files = EpigeneticsAnalyzer.ConvertBismarkToBedGraph([file]).ToFiles(name, optionText == "--zero_based");

        Assert.That(files.Select(f => f.Name).OrderBy(n => n, StringComparer.Ordinal), Is.EqualTo(oracle.Keys.OrderBy(n => n, StringComparer.Ordinal)));
        foreach (var f in files)
            Assert.That(Lines(f.Text), Is.EqualTo(oracle[f.Name]), f.Name);
        Assert.That(files.Count(f => f.IsGzip), Is.EqualTo(2), "bedGraph and coverage are gzip, the zero-based coverage is plain text");
    }

    [Test]
    public void BedGraphFiles_NameWithPath_IsRejected() =>
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_a.txt", ["r\t+\tc\t1\tZ"], noHeader: true)]).ToFiles("dir/x"));

    [Test]
    public void Corpus_IsInformative()
    {
        var rows = OracleRows();
        // split files of a chromosome that returns in a later block, of a chromosome absent from the genome (empty) and of an uncovered chromosome
        Assert.That(rows.Any(r => r[0] == "split_cpg" && r[4] == "x.chrchrZ.CpG_report.txt" && r[5] == "#file"), Is.True);
        Assert.That(rows.Count(r => r[0] == "split_cpg" && r[4] == "x.chrchrZ.CpG_report.txt"), Is.EqualTo(1), "empty");
        Assert.That(rows.Any(r => r[0] == "split_cpg" && r[4] == "x.chrchrD.cytosine_context_summary.txt" && r[5] != "#file"), Is.True, "summary in the last file");
        Assert.That(rows.Count(r => r[0] == "split_cpg" && r[4] == "x.chrchrA.cytosine_context_summary.txt"), Is.EqualTo(1), "other summaries empty");
        Assert.That(rows.Any(r => r[0] == "split_gzip_nome" && r[4].EndsWith(".NOMe.GpC.cov.gz", StringComparison.Ordinal)), Is.True);
        Assert.That(rows.Any(r => r[0] == "gzip_merge_disc30" && r[4] == "x.CpG_report.discordant_CpG_evidence.cov.gz"), Is.True);
        Assert.That(rows.Any(r => r[0] == "split_drach_thr2" && r[4].EndsWith("_DRACH.cov", StringComparison.Ordinal)), Is.True);
    }

    [Test]
    public void SplitRows_ArePartitionOfTheGenomeReport()
    {
        var genome = ReadFasta("bismark_postalign_edge_genome.fa");
        var coverage = EpigeneticsAnalyzer.ParseBismarkCoverage(Resource("bismark_postalign_edge_clean.cov").Split('\n'));
        var single = EpigeneticsAnalyzer.GenerateCytosineReport(genome, coverage, new CytosineReportOptions { CxContext = true });
        var split = EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, coverage, new CytosineReportOptions { CxContext = true, SplitByChromosome = true });
        string joined = string.Concat(split.Where(f => f.Name.EndsWith(".CX_report.txt", StringComparison.Ordinal)).Select(f => f.Text));
        Assert.That(joined, Is.EqualTo(single.FormatReport()));
    }

    [Test]
    public void Gzip_IsAValidGzipStreamAndTheSummaryStaysPlain()
    {
        var genome = ReadFasta("bismark_postalign_edge_genome.fa");
        var coverage = EpigeneticsAnalyzer.ParseBismarkCoverage(Resource("bismark_postalign_edge.cov").Split('\n'));
        var files = EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, coverage, new CytosineReportOptions { Gzip = true });
        var report = files.Single(f => f.Name == "x.CpG_report.txt.gz");
        var bytes = report.ToBytes();
        Assert.That(bytes[0], Is.EqualTo(0x1f));
        Assert.That(bytes[1], Is.EqualTo(0x8b));
        Assert.That(Encoding.UTF8.GetString(Decompress(bytes)), Is.EqualTo(report.Text));
        Assert.That(report.ToBytes(), Is.EqualTo(bytes), "reproducible bytes");
        Assert.That(files.Single(f => f.Name == "x.cytosine_context_summary.txt").ToBytes()[0], Is.Not.EqualTo(0x1f));
    }

    [Test]
    public void Validation_LikeTheScript()
    {
        var genome = ReadFasta("bismark_postalign_edge_genome.fa");
        var coverage = EpigeneticsAnalyzer.ParseBismarkCoverage(Resource("bismark_postalign_edge_clean.cov").Split('\n'));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, coverage, new CytosineReportOptions { MergeCpG = true, SplitByChromosome = true }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReport(genome, coverage, new CytosineReportOptions { MergeCpG = true, SplitByChromosome = true }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, [], null));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateDrachReportFiles(genome, []));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, coverage, null, ""));
    }
}
