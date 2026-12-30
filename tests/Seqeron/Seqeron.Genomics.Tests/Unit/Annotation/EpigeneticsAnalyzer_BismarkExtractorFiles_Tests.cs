// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R5-A2.1/A2.2) — the raw output files of bismark_methylation_extractor: per-read strand-specific / --comprehensive / --merge_non_CpG context
// files (header line, --no_header, --gzip), *_splitting_report.txt and *.M-bias.txt.
// Oracle (TestData/Epigenetics/bismark_extractor_files_oracle.tsv.gz, tools/review/oracles/B15/bismark_extractor_files_oracle.py): the unmodified perl `bismark_methylation_extractor` v0.24.2 run on the SAM
// files of the bismark v0.24.2 runs of bismark_main_oracle.tsv.gz (single-end -s and paired-end -p; directional, non-directional, PBAT, --local) with seven (eight for pairs) option sets. Every file the script
// leaves (empty ones are deleted by the script) must exist here with the same lines, and no other.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark).

using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BismarkExtractorOptions = EpigeneticsAnalyzer.BismarkExtractorOptions;
using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkExtractorFiles_Tests
{
    private static Dictionary<(string Run, string Set), SortedDictionary<string, List<string>>>? _oracle;
    private static readonly Dictionary<string, object> Alignments = [];

    private static Dictionary<(string Run, string Set), SortedDictionary<string, List<string>>> Oracle()
    {
        if (_oracle is not null) return _oracle;
        var map = new Dictionary<(string, string), SortedDictionary<string, List<string>>>();
        foreach (var line in Main.GzipResource("bismark_extractor_files_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 5);
            if (!map.TryGetValue((f[0], f[1]), out var files)) map[(f[0], f[1])] = files = new(StringComparer.Ordinal);
            if (!files.TryGetValue(f[2], out var lines)) files[f[2]] = lines = [];
            lines.Add(f[4]);
        }
        return _oracle = map;
    }

    private static BisulfiteAlignmentOptions Options(string run) => new()
    {
        Library = run.EndsWith("_d") ? BisulfiteLibrary.Directional : run.EndsWith("_pb") ? BisulfiteLibrary.Pbat : BisulfiteLibrary.NonDirectional,
        Local = run.EndsWith("_local"),
    };

    internal static object AlignmentsOf(string run)
    {
        lock (Alignments)
        {
            if (Alignments.TryGetValue(run, out var cached)) return cached;
            object result = run.StartsWith("pe_")
                ? EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Main.Genome(), Main.Pairs(), Options(run))
                : EpigeneticsAnalyzer.AlignBisulfiteReads(Main.Genome(), Main.Reads(), Options(run));
            return Alignments[run] = result;
        }
    }

    private static BismarkExtractorOptions ExtractorOptions(string run, string set)
    {
        bool paired = run.StartsWith("pe_");
        var o = new BismarkExtractorOptions { InputFile = paired ? "reads_1_bismark_bt2_pe.sam" : "reads_bismark_bt2.sam" };
        return set switch
        {
            "default" => o,
            "comp" => o with { Comprehensive = true },
            "merge" => o with { MergeNonCpG = true },
            "compmerge" => o with { Comprehensive = true, MergeNonCpG = true },
            "nohd" => o with { NoHeader = true },
            "gz" => o with { Gzip = true },
            "ovl" => o with { Calling = new BisulfiteCallingOptions { IncludeOverlap = true } },
            "ign" => o with
            {
                Calling = paired
                    ? new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2, IgnoreFivePrimeRead2 = 4, IgnoreThreePrimeRead2 = 1 }
                    : new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2 },
            },
            _ => throw new ArgumentOutOfRangeException(nameof(set)),
        };
    }

    private static IReadOnlyList<EpigeneticsAnalyzer.BismarkOutputFile> Generate(string run, string set)
    {
        var options = ExtractorOptions(run, set);
        return AlignmentsOf(run) is IReadOnlyList<EpigeneticsAnalyzer.BisulfitePairAlignment> pairs
            ? EpigeneticsAnalyzer.GenerateExtractorFiles(Main.Genome(), pairs, options)
            : EpigeneticsAnalyzer.GenerateExtractorFiles(Main.Genome(), (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)AlignmentsOf(run), options);
    }

    public static IEnumerable<TestCaseData> Cases()
    {
        foreach (var run in new[] { "se_d", "se_nd", "se_pb", "se_nd_local", "pe_d", "pe_nd", "pe_pb", "pe_nd_local" })
            foreach (var set in new[] { "default", "comp", "merge", "compmerge", "nohd", "ign", "gz" }.Concat(run.StartsWith("pe_") ? ["ovl"] : []))
                yield return new TestCaseData(run, set).SetName($"EqualsBismarkExtractor({run},{set})");
    }

    private static string Decode(EpigeneticsAnalyzer.BismarkOutputFile file)
    {
        var bytes = file.Bytes();
        if (!file.Gzip) return Encoding.UTF8.GetString(bytes);
        using var gz = new GZipStream(new MemoryStream(bytes), CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        return reader.ReadToEnd();
    }

    [TestCaseSource(nameof(Cases))]
    public void Files_EqualBismarkExtractor_LineByLine(string run, string set)
    {
        var expected = Oracle()[(run, set)];
        var actual = Generate(run, set).ToDictionary(f => f.Name, StringComparer.Ordinal);
        Assert.That(actual.Keys.Order(StringComparer.Ordinal), Is.EqualTo(expected.Keys), "the set of files (empty files are not left by the script)");
        var diffs = new List<string>();
        foreach (var (name, lines) in expected)
        {
            var got = Decode(actual[name]).Split('\n').SkipLast(1).ToList();
            for (int i = 0; i < Math.Max(got.Count, lines.Count); i++)
            {
                string a = i < got.Count ? got[i] : "<missing>", e = i < lines.Count ? lines[i] : "<missing>";
                if (a != e) diffs.Add($"{name} line {i + 1}:\n  expected {e}\n  actual   {a}");
            }
        }
        Assert.That(diffs, Is.Empty, $"{run}/{set}: {diffs.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    [Test]
    public void Gzip_FilesAreCompressedAndReportsAreNot()
    {
        var files = Generate("se_nd", "gz");
        Assert.Multiple(() =>
        {
            Assert.That(files.Where(f => f.Gzip).All(f => f.Name.EndsWith(".txt.gz", StringComparison.Ordinal)), Is.True);
            Assert.That(files.Single(f => f.Name.EndsWith("_splitting_report.txt", StringComparison.Ordinal)).Gzip, Is.False);
            Assert.That(files.Single(f => f.Name.EndsWith("M-bias.txt", StringComparison.Ordinal)).Gzip, Is.False);
            Assert.That(files.First(f => f.Gzip).Bytes()[..2], Is.EqualTo(new byte[] { 0x1f, 0x8b }));
        });
    }

    [Test]
    public void Validation()
    {
        var genome = Main.Genome();
        var none = new List<EpigeneticsAnalyzer.BisulfiteReadAlignment>();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(null!, none));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(genome, none, new BismarkExtractorOptions { Calling = new BisulfiteCallingOptions { MinBaseQuality = 20 } }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(genome, none, new BismarkExtractorOptions { Calling = new BisulfiteCallingOptions { IncludeOverlap = true } }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(genome, none, new BismarkExtractorOptions { InputFile = "" }));
        });
    }

    [Test]
    public void EmptyRun_HasOnlyTheReports_AndTheCannotDetermineLines()
    {
        var files = EpigeneticsAnalyzer.GenerateExtractorFiles(Main.Genome(), new List<EpigeneticsAnalyzer.BisulfiteReadAlignment>(),
            new BismarkExtractorOptions { MergeNonCpG = true, InputFile = "x.bam" });
        var report = files.Single(f => f.Name == "x_splitting_report.txt").Text;
        Assert.Multiple(() =>
        {
            Assert.That(files.Select(f => f.Name).Order(StringComparer.Ordinal), Is.EqualTo(new[] { "x.M-bias.txt", "x_splitting_report.txt" }));
            Assert.That(report, Does.Contain("Can't determine percentage of methylated Cs in CpG context if value was 0\nCan't determine percentage of methylated Cs in non-CpG context if value was 0\n\n\n"));
            Assert.That(files.Single(f => f.Name == "x.M-bias.txt").Text, Is.EqualTo("CpG context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n\nCHG context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n\nCHH context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n\n"));
        });
    }
}
