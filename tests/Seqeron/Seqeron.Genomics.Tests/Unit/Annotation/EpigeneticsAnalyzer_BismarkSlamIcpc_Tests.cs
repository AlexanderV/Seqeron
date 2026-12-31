// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R6-A3.4) — `bismark --slam` (SLAM-seq: T->C / A->G conversion, `methylation_call_slam`) and `--icpc` (read identifiers cut at the
// first space or tab).
// Oracle (TestData/Epigenetics/bismark_slam_oracle.tsv.gz, tools/review/oracles/B15/bismark_slam_oracle.py): the unmodified `bismark` v0.24.2 perl script + bowtie2 2.5.2 on the genome of the corpus
// prepared with `bismark_genome_preparation --slam`, on simulated SLAM-seq reads / pairs (bismark_slam_*.fq; names with a comment after a space or a tab) in nine runs (single-end and paired-end;
// directional, non-directional, PBAT, --local, --icpc), on the bisulfite genome with --icpc / without it (five runs, bismark_icpc_*.fq), and `bismark_methylation_extractor` on the --slam SAM files
// (default, --ignore, --comprehensive --merge_non_CpG). Every line of every SAM, report and extractor file must be equal.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); Herzog et al. (2017) Nat Methods 14:1198 (SLAM-seq: T>C conversions of 4sU-labelled RNA).

using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfitePairInput = EpigeneticsAnalyzer.BisulfitePairInput;
using BisulfiteReadInput = EpigeneticsAnalyzer.BisulfiteReadInput;
using BismarkExtractorOptions = EpigeneticsAnalyzer.BismarkExtractorOptions;
using BismarkReportOptions = EpigeneticsAnalyzer.BismarkReportOptions;
using BismarkSamOptions = EpigeneticsAnalyzer.BismarkSamOptions;
using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkSlamIcpc_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BismarkSlamIcpc_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    // (run, kind) -> lines; extractor files: (run, "ext:<set>/<file>")
    private static readonly Lazy<Dictionary<(string Run, string Kind), List<string>>> _oracle = new(Build, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

    private static Dictionary<(string, string), List<string>> Build()
    {
        var map = new Dictionary<(string, string), List<string>>();
        foreach (var line in Main.GzipResource("bismark_slam_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 4);
            if (!map.TryGetValue((f[0], f[1]), out var list)) map[(f[0], f[1])] = list = [];
            list.Add(f[3]);
        }

        return map;
    }

    private static readonly Lazy<List<KeyValuePair<string, string>>> _chromosomes = new(() =>
    {
        var list = new List<KeyValuePair<string, string>>();
        string? name = null;
        var sb = new StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) list.Add(new(name, sb.ToString()));
                name = line[1..].Trim();
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }

        list.Add(new(name!, sb.ToString()));
        return list;
    });

    private static BisulfiteGenome Genome(bool slam) => new(_chromosomes.Value, slam: slam);

    private static List<string[]> Fastq(string file) =>
        Resource(file).Split('\n').Chunk(4).Where(c => c.Length == 4 && c[0].Length > 0).Select(c => new[] { c[0][1..], c[1], c[3] }).ToList();

    private static IReadOnlyList<BisulfiteReadInput> Reads(string file) => Fastq(file).Select(r => new BisulfiteReadInput(r[0], r[1], r[2])).ToList();

    private static IReadOnlyList<BisulfitePairInput> Pairs(string stem)
    {
        var a = Fastq(stem + "_1.fq");
        var b = Fastq(stem + "_2.fq");
        return a.Zip(b, (x, y) => new BisulfitePairInput(x[0], x[1], y[1], x[2], y[2])).ToList();
    }

    // run -> (genome folder name, slam, paired, file stem, arguments)
    private static readonly (string Run, bool Slam, bool Paired, string Files, string Args)[] RunTable =
    [
        ("slam_se_d", true, false, "bismark_slam_reads.fq", "--slam"),
        ("slam_se_nd", true, false, "bismark_slam_reads.fq", "--slam --non_directional"),
        ("slam_se_pb", true, false, "bismark_slam_reads.fq", "--slam --pbat"),
        ("slam_se_nd_local", true, false, "bismark_slam_reads.fq", "--slam --non_directional --local"),
        ("slam_se_icpc", true, false, "bismark_slam_reads.fq", "--slam --non_directional --icpc"),
        ("slam_pe_d", true, true, "bismark_slam_pairs", "--slam"),
        ("slam_pe_nd", true, true, "bismark_slam_pairs", "--slam --non_directional"),
        ("slam_pe_pb", true, true, "bismark_slam_pairs", "--slam --pbat"),
        ("slam_pe_icpc", true, true, "bismark_slam_pairs", "--slam --non_directional --icpc"),
        ("icpc_se_d", false, false, "bismark_icpc_reads.fq", "--icpc"),
        ("icpc_se_nd", false, false, "bismark_icpc_reads.fq", "--non_directional --icpc"),
        ("icpc_se_off", false, false, "bismark_icpc_reads.fq", "--non_directional"),
        ("icpc_pe_nd", false, true, "bismark_icpc_pairs", "--non_directional --icpc"),
        ("icpc_pe_off", false, true, "bismark_icpc_pairs", "--non_directional"),
    ];

    public static IEnumerable<string> AllRuns() => RunTable.Select(r => r.Run);

    private static (BisulfiteAlignmentOptions Alignment, bool Slam, bool Paired, string Files, string Args) Run(string run)
    {
        var (_, slam, paired, files, args) = RunTable.Single(r => r.Run == run);
        var library = args.Contains("--pbat") ? BisulfiteLibrary.Pbat : args.Contains("--non_directional") ? BisulfiteLibrary.NonDirectional : BisulfiteLibrary.Directional;
        return (new BisulfiteAlignmentOptions { Library = library, Local = args.Contains("--local"), Icpc = args.Contains("--icpc") }, slam, paired, files, args);
    }

    private static readonly Dictionary<string, object> AlignmentCache = [];

    private static object Align(string run)
    {
        lock (AlignmentCache)
        {
            if (AlignmentCache.TryGetValue(run, out var cached)) return cached;
            var (alignment, slam, paired, files, _) = Run(run);
            var genome = Genome(slam);
            return AlignmentCache[run] = paired
                ? EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, Pairs(files), alignment)
                : EpigeneticsAnalyzer.AlignBisulfiteReads(genome, Reads(files), alignment);
        }
    }

    private static (IReadOnlyList<string> Sam, string Report) Produce(string run)
    {
        var (alignment, slam, paired, files, args) = Run(run);
        var genome = Genome(slam);
        string gdir = slam ? "genome_slam" : "genome";
        var oracleReport = _oracle.Value[(run, "report")];
        long seconds = long.Parse(System.Text.RegularExpressions.Regex.Match(oracleReport[^1], @"(\d+)s$").Groups[1].Value);
        string read = paired ? $"{gdir} -1 {files}_1.fq -2 {files}_2.fq" : $"{gdir} {files}";
        var sam = new BismarkSamOptions { CommandLine = $"--bowtie2 --sam {args} -o out_{run} {read}", Alignment = alignment };
        var report = new BismarkReportOptions
        {
            InputFile = paired ? files + "_1.fq" : files,
            InputFile2 = paired ? files + "_2.fq" : "",
            GenomeFolder = "genome/",
            Alignment = alignment,
            ElapsedSeconds = seconds,
        };
        return Align(run) is IReadOnlyList<EpigeneticsAnalyzer.BisulfitePairAlignment> pairs
            ? (EpigeneticsAnalyzer.FormatBismarkSam(genome, pairs, sam), EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, pairs, report))
            : (EpigeneticsAnalyzer.FormatBismarkSam(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)Align(run), sam),
               EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)Align(run), report));
    }

    private static void AssertSameLines(IReadOnlyList<string> got, IReadOnlyList<string> expected, string what)
    {
        var diffs = new List<string>();
        for (int i = 0; i < Math.Max(got.Count, expected.Count); i++)
        {
            string a = i < got.Count ? got[i] : "<missing>", e = i < expected.Count ? expected[i] : "<missing>";
            if (a != e) diffs.Add($"line {i + 1}:\n  expected {e}\n  actual   {a}");
        }

        Assert.That(diffs, Is.Empty, $"{what}: {diffs.Count} of {expected.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    [TestCaseSource(nameof(AllRuns))]
    public void Sam_EqualsBismark_LineByLine(string run) => AssertSameLines(Produce(run).Sam, _oracle.Value[(run, "sam")], run);

    [TestCaseSource(nameof(AllRuns))]
    public void AlignmentReport_EqualsBismark_LineByLine(string run) =>
        AssertSameLines(Produce(run).Report.Split('\n').SkipLast(1).ToList(), _oracle.Value[(run, "report")], run);

    // ---- bismark_methylation_extractor on the --slam SAM files ----

    private static readonly string[] ExtractorSets = ["default", "ign", "compmerge"];

    public static IEnumerable<TestCaseData> ExtractorCases() =>
        from r in RunTable where r.Slam from set in ExtractorSets select new TestCaseData(r.Run, set).SetName($"EqualsBismarkExtractor({r.Run},{set})");

    [TestCaseSource(nameof(ExtractorCases))]
    public void Extractor_Files_OfSlamAlignments_EqualBismarkExtractor(string run, string set)
    {
        var (_, slam, paired, files, _) = Run(run);
        var o = new BismarkExtractorOptions { InputFile = paired ? files + "_1_bismark_bt2_pe.sam" : Path.GetFileNameWithoutExtension(files) + "_bismark_bt2.sam" };
        o = set switch
        {
            "default" => o,
            "ign" => o with { Calling = new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2 } },
            _ => o with { Comprehensive = true, MergeNonCpG = true },
        };
        var genome = Genome(slam);
        var actual = (Align(run) is IReadOnlyList<EpigeneticsAnalyzer.BisulfitePairAlignment> pairs
            ? EpigeneticsAnalyzer.GenerateExtractorFiles(genome, pairs, o)
            : EpigeneticsAnalyzer.GenerateExtractorFiles(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)Align(run), o)).ToDictionary(f => f.Name, StringComparer.Ordinal);
        string prefix = $"ext:{set}/";
        var expected = _oracle.Value.Where(kv => kv.Key.Run == run && kv.Key.Kind.StartsWith(prefix, StringComparison.Ordinal)).ToDictionary(kv => kv.Key.Kind[prefix.Length..], kv => kv.Value, StringComparer.Ordinal);
        Assert.That(actual.Keys.Order(StringComparer.Ordinal), Is.EqualTo(expected.Keys.Order(StringComparer.Ordinal)), "the set of files");
        foreach (var (name, lines) in expected)
            AssertSameLines(actual[name].Text.Split('\n').SkipLast(1).ToList(), lines, $"{run}/{set}/{name}");
    }

    // ---- guards of the oracle and of the semantics ----

    [Test]
    public void Corpus_HasSlamReads_OnBothStrandsAndAllFourLibraryStrands_AndCommentedNames()
    {
        var nd = _oracle.Value[("slam_se_nd", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')).ToList();
        var reads = Fastq("bismark_slam_reads.fq");
        Assert.Multiple(() =>
        {
            Assert.That(nd.Select(f => f[1]).Distinct().Order(StringComparer.Ordinal), Is.EqualTo(new[] { "0", "16" }));
            Assert.That(nd.Select(f => f[14] + f[15]).Distinct().Count(), Is.EqualTo(4), "XR/XG: OT, OB, CTOT, CTOB");
            Assert.That(nd.Count(f => f[13].Contains('Z')), Is.GreaterThan(20), "T read as C: the converted (labelled) positions");
            Assert.That(nd.Count(f => f[13].Contains('z')), Is.GreaterThan(50));
            Assert.That(nd.All(f => f[13][5..].All(c => c is '.' or 'z' or 'Z')), Is.True, "no context: methylation_call_slam only knows z / Z");
            Assert.That(reads.Count(r => r[0].Contains(' ')), Is.GreaterThan(10));
            Assert.That(reads.Count(r => r[0].Contains('\t')), Is.GreaterThan(5));
        });
    }

    [Test]
    public void Icpc_TruncatesAtTheFirstSpaceOrTab_WhileTheDefaultJoinsWithUnderscores()
    {
        var on = _oracle.Value[("icpc_se_nd", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')[0]).ToList();
        var off = _oracle.Value[("icpc_se_off", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')[0]).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(on.Any(n => n.Contains('_') && n.Contains(':')), Is.False, "the comment is gone");
            Assert.That(off.Any(n => n.Contains(":N:0:")), Is.True, "without --icpc the comment is kept, joined by an underscore");
            Assert.That(on.Count, Is.EqualTo(off.Count));
        });
    }

    [Test]
    public void Icpc_SetsTheAlignmentName_AndSlamIsAPropertyOfTheGenome()
    {
        var genome = new BisulfiteGenome("chr1", "ACGTACGTTGCATGCCGGAATTCCGGTTAACCGGTTACGTACGATCGATTTAGGGCCC");
        Assert.Multiple(() =>
        {
            Assert.That(genome.Slam, Is.False);
            Assert.That(new BisulfiteGenome([new KeyValuePair<string, string>("chr1", "ACGTACGTTGCATGCCGGAATTCC")], slam: true).Slam, Is.True);
            var read = new BisulfiteReadInput("id1 comment\tx", "TGCATGCCGGAATTCCGGTTAACCGG", new string('I', 26));
            Assert.That(EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [read], new BisulfiteAlignmentOptions { Icpc = true }).Single().ReadName, Is.EqualTo("id1"));
            Assert.That(EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [read]).Single().ReadName, Is.EqualTo("id1 comment\tx"), "the alignment keeps the raw name; the SAM text underscores it");
        });
    }
}
