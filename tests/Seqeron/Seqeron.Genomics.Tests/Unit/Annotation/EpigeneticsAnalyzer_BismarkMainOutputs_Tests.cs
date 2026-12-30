// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R5-A1) — the main outputs of the `bismark` script: the SAM text with the NM:i MD:Z XM:Z XR:Z XG:Z [XA/XB] [RG] [YS] tags and the
// "Final Alignment report" (_SE_report.txt / _PE_report.txt).
// Oracle (TestData/Epigenetics/bismark_main_oracle.tsv.gz): the unmodified `bismark` v0.24.2 perl script + bowtie2 2.5.2 on the 300 single-end reads / 359 read pairs of the corpus in 16 runs
// (tools/review/oracles/B15/bismark_main_oracle.py): directional / non-directional / PBAT, --non_bs_mm, --rg_id/--rg_sample, --rg_tag, --strandID, --local, --sam-no-hd, --no_dovetail, --old_flag,
// -I/-X and explicit -N/-L/--rdg/--rfg/--score_min. Every line of every SAM file and every line of every report (the run time of the last line is read from the oracle) must be equal.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); SAM format specification v1 (MD, NM, FLAG, TLEN).

using System.IO.Compression;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfitePairInput = EpigeneticsAnalyzer.BisulfitePairInput;
using BisulfiteReadInput = EpigeneticsAnalyzer.BisulfiteReadInput;
using BismarkReportOptions = EpigeneticsAnalyzer.BismarkReportOptions;
using BismarkSamOptions = EpigeneticsAnalyzer.BismarkSamOptions;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkMainOutputs_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BismarkMainOutputs_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    internal static string GzipResource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BismarkMainOutputs_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var gzip = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gzip);
        return reader.ReadToEnd();
    }


    private static readonly Lazy<Dictionary<(string Run, string Kind), List<string>>> _oracleLazy = new(BuildOracle, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static Dictionary<(string Run, string Kind), List<string>> Oracle() => _oracleLazy.Value;

    private static Dictionary<(string Run, string Kind), List<string>> BuildOracle()
    {
        var map = new Dictionary<(string, string), List<string>>();
        foreach (var line in GzipResource("bismark_main_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 4);
            if (!map.TryGetValue((f[0], f[1]), out var list)) map[(f[0], f[1])] = list = [];
            list.Add(f[3]);
        }
        return map;
    }

    private static readonly Lazy<BisulfiteGenome> _genomeLazy = new(BuildGenome, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    internal static BisulfiteGenome Genome() => _genomeLazy.Value;

    private static BisulfiteGenome BuildGenome()
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = line[1..].Trim();
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }
        chromosomes.Add(new(name!, sb.ToString()));
        return new BisulfiteGenome(chromosomes);
    }

    private static readonly Lazy<IReadOnlyList<BisulfiteReadInput>> _readsLazy = new(BuildReads, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    internal static IReadOnlyList<BisulfiteReadInput> Reads() => _readsLazy.Value;

    private static IReadOnlyList<BisulfiteReadInput> BuildReads()
    {
        var lines = Resource("bismark_aligner_reads.fq").Split('\n');
        var reads = new List<BisulfiteReadInput>();
        for (int i = 0; i + 3 < lines.Length; i += 4)
            reads.Add(new BisulfiteReadInput(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static readonly Lazy<IReadOnlyList<BisulfitePairInput>> _pairsLazy = new(BuildPairs, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    internal static IReadOnlyList<BisulfitePairInput> Pairs() => _pairsLazy.Value;

    private static IReadOnlyList<BisulfitePairInput> BuildPairs()
    {
        var l1 = Resource("bismark_pairs_reads_1.fq").Split('\n');
        var l2 = Resource("bismark_pairs_reads_2.fq").Split('\n');
        var pairs = new List<BisulfitePairInput>();
        for (int i = 0; i + 3 < l1.Length; i += 4)
            pairs.Add(new BisulfitePairInput(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
        return pairs;
    }

    // run -> (alignment options, SAM options, command line, whether the run is paired)
    private static (BisulfiteAlignmentOptions Alignment, BismarkSamOptions Sam, bool Paired) Run(string run)
    {
        string args = run switch
        {
            "se_d" => "", "se_nd" => "--non_directional", "se_pb" => "--pbat",
            "se_nd_xa_rg" => "--non_directional --non_bs_mm --rg_id grp1 --rg_sample sample1",
            "se_nd_local" => "--non_directional --local", "se_d_nohd" => "--sam-no-hd",
            "se_nd_opts" => "--non_directional --rdg 4,2 --rfg 6,4 -N 1 -L 20 --score_min L,0,-0.4",
            "pe_d" => "", "pe_nd" => "--non_directional", "pe_pb" => "--pbat", "pe_nd_local" => "--non_directional --local",
            "pe_nd_xa_rg" => "--non_directional --non_bs_mm --rg_tag", "pe_nd_ys" => "--non_directional --strandID --rg_tag",
            "pe_nd_nodove" => "--non_directional --no_dovetail", "pe_nd_old" => "--non_directional --old_flag --no_dovetail",
            "pe_nd_ix" => "--non_directional -I 60 -X 450",
            _ => throw new ArgumentOutOfRangeException(nameof(run)),
        };
        bool paired = run.StartsWith("pe_", StringComparison.Ordinal);
        var library = run.Contains("_pb") ? BisulfiteLibrary.Pbat : run.Contains("_d") && !run.Contains("_nd") ? BisulfiteLibrary.Directional : BisulfiteLibrary.NonDirectional;
        if (run is "se_d" or "pe_d" or "se_d_nohd") library = BisulfiteLibrary.Directional;
        var alignment = new BisulfiteAlignmentOptions
        {
            Library = library,
            Local = run.Contains("local"),
            Dovetail = !run.Contains("nodove") && !run.Contains("old"),
        };
        if (run == "se_nd_opts")
            alignment = alignment with
            {
                ReadGap = (4, 2),
                ReferenceGap = (6, 4),
                ScoreMin = new SequenceAssembler.BowtieFunction('L', 0, -0.4),
                Search = new SequenceAssembler.Bowtie2SearchOptions { SeedMismatches = 1, SeedLength = 20 },
            };
        if (run == "pe_nd_ix")
            alignment = alignment with { MinFragmentLength = 60, MaxFragmentLength = 450 };
        string read = paired ? "genome -1 reads_1.fq -2 reads_2.fq" : "genome reads.fq";
        var sam = new BismarkSamOptions
        {
            CommandLine = $"--bowtie2 --sam {args} -o out_{run} {read}".Replace("  ", " "),
            NoHeader = run.Contains("nohd"),
            NonBisulfiteMismatchTags = run.Contains("_xa"),
            ReadGroup = run.Contains("_rg") && paired || run.Contains("ys"),
            ReadGroupId = run == "se_nd_xa_rg" ? "grp1" : null,
            ReadGroupSample = run == "se_nd_xa_rg" ? "sample1" : null,
            StrandId = run.Contains("ys"),
            OldFlag = run.Contains("old"),
            Alignment = alignment,
        };
        return (alignment, sam, paired);
    }

    public static IEnumerable<string> AllRuns() =>
        ["se_d", "se_nd", "se_pb", "se_nd_xa_rg", "se_nd_local", "se_d_nohd", "se_nd_opts", "pe_d", "pe_nd", "pe_pb", "pe_nd_local", "pe_nd_xa_rg", "pe_nd_ys", "pe_nd_nodove", "pe_nd_old", "pe_nd_ix"];

    private static (IReadOnlyList<string> Sam, string Report) Produce(string run)
    {
        var (alignment, sam, paired) = Run(run);
        var oracleReport = Oracle()[(run, "report")];
        long seconds = long.Parse(System.Text.RegularExpressions.Regex.Match(oracleReport[^1], @"(\d+)s$").Groups[1].Value);
        var report = new BismarkReportOptions
        {
            InputFile = paired ? "reads_1.fq" : "reads.fq",
            InputFile2 = "reads_2.fq",
            GenomeFolder = "genome/",
            Alignment = alignment,
            ElapsedSeconds = seconds,
        };
        if (paired)
        {
            var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), alignment);
            return (EpigeneticsAnalyzer.FormatBismarkSam(Genome(), alignments, sam), EpigeneticsAnalyzer.FormatBismarkAlignmentReport(Genome(), alignments, report));
        }
        else
        {
            var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), alignment);
            return (EpigeneticsAnalyzer.FormatBismarkSam(Genome(), alignments, sam), EpigeneticsAnalyzer.FormatBismarkAlignmentReport(Genome(), alignments, report));
        }
    }

    [TestCaseSource(nameof(AllRuns))]
    public void Sam_EqualsBismark_LineByLine(string run)
    {
        var (sam, _) = Produce(run);
        var expected = Oracle()[(run, "sam")];
        var diffs = new List<string>();
        for (int i = 0; i < Math.Max(sam.Count, expected.Count); i++)
        {
            string a = i < sam.Count ? sam[i] : "<missing>", e = i < expected.Count ? expected[i] : "<missing>";
            if (a != e) diffs.Add($"line {i + 1}:\n  expected {e}\n  actual   {a}");
        }
        Assert.That(diffs, Is.Empty, $"{run}: {diffs.Count} of {expected.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    // R6-A1: `bismark --bam` = samtools view -bSh over the SAM. The oracle BAMs are what samtools 1.19.2 made of the real bismark SAM text (TestData/Bam/bam_samtools_oracle.jsonl.gz).
    public static IEnumerable<string> BamRuns() => AllRuns().Where(r => !r.EndsWith("_nohd", StringComparison.Ordinal));

    private static byte[] SamtoolsBam(string run) => Convert.FromBase64String(
        Helpers.OracleData.ReadRows("bam_samtools_oracle.jsonl").Single(r => r.GetProperty("name").GetString() == "bismark_" + run).GetProperty("bam").GetString()!);

    private static byte[] Decompressed(byte[] bgzf)
    {
        using var reader = new Seqeron.Genomics.IO.BgzfReader(new MemoryStream(bgzf));
        using var output = new MemoryStream();
        reader.CopyTo(output);
        return output.ToArray();
    }

    [TestCaseSource(nameof(BamRuns))]
    public void FormatBismarkBam_EqualsSamtoolsBamOfTheBismarkSam(string run)
    {
        var (alignment, sam, paired) = Run(run);
        byte[] bam = paired
            ? EpigeneticsAnalyzer.FormatBismarkBam(Genome(), EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), alignment), sam)
            : EpigeneticsAnalyzer.FormatBismarkBam(Genome(), EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), alignment), sam);
        byte[] expected = SamtoolsBam(run);
        Assert.Multiple(() =>
        {
            Assert.That(Decompressed(bam), Is.EqualTo(Decompressed(expected)), $"{run}: BAM content");
            Assert.That(Seqeron.Genomics.IO.BamReader.Read(expected).ToSamLines(), Is.EqualTo(Oracle()[(run, "sam")]), $"{run}: samtools BAM decodes to the bismark SAM");
        });
    }

    [Test]
    public void FormatBismarkBam_WithoutAHeader_IsRefused()
    {
        var (alignment, sam, _) = Run("se_d_nohd");
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), alignment);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatBismarkBam(Genome(), alignments, sam));
    }

    [TestCaseSource(nameof(AllRuns))]
    public void AlignmentReport_EqualsBismark_LineByLine(string run)
    {
        var (_, report) = Produce(run);
        var expected = Oracle()[(run, "report")];
        var actual = report.Split('\n').SkipLast(1).ToList();
        var diffs = new List<string>();
        for (int i = 0; i < Math.Max(actual.Count, expected.Count); i++)
        {
            string a = i < actual.Count ? actual[i] : "<missing>", e = i < expected.Count ? expected[i] : "<missing>";
            if (a != e) diffs.Add($"line {i + 1}:\n  expected {e}\n  actual   {a}");
        }
        Assert.That(diffs, Is.Empty, $"{run}: {diffs.Count} of {expected.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    [Test]
    public void Corpus_CoversEveryStrandIndelsNsUnknownContextAndBothMateOrders()
    {
        // Guards of the oracle itself: the checks above are only as strong as the data they run on.
        var nd = Oracle()[("se_nd", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')).ToList();
        var pe = Oracle()[("pe_nd", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')).ToList();
        var local = Oracle()[("se_nd_local", "sam")].Where(l => l[0] != '@').Select(l => l.Split('\t')).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(nd.Select(f => f[1]).Distinct().Order(), Is.EqualTo(new[] { "0", "16" }));
            Assert.That(nd.Select(f => f[11 + 3] + f[11 + 4]).Distinct().Count(), Is.EqualTo(4), "XR/XG: OT, OB, CTOT, CTOB");
            Assert.That(nd.Count(f => f[5].Contains('D')), Is.GreaterThanOrEqualTo(5), "reads with a deletion (MD ^)");
            Assert.That(nd.Count(f => f[5].Contains('I')), Is.GreaterThanOrEqualTo(5), "reads with an insertion");
            Assert.That(nd.Count(f => f[9].Contains('N')), Is.GreaterThanOrEqualTo(3), "reads with an N");
            Assert.That(nd.Count(f => f[13].Any(c => c is 'U' or 'u') ), Is.GreaterThanOrEqualTo(3), "XM with an unknown context");
            Assert.That(pe.Select(f => f[1]).Distinct().Order(), Is.EqualTo(new[] { "147", "163", "83", "99" }.Order()));
            Assert.That(pe.Any(f => f[8].StartsWith('-')), Is.True, "negative TLEN");
            Assert.That(local.Count(f => f[5].Contains('S')), Is.GreaterThanOrEqualTo(15), "soft-clipped local alignments (X columns in NM/MD)");
        });
    }

    [Test]
    public void Sam_DropsReadsThatAreNotUnique_And_NamesAreSanitised()
    {
        var genome = new BisulfiteGenome("chr1", "ACGTACGTTGCATGCCGGAATTCCGGTTAACCGGTTACGTACGATCGATTTAGGGCCC");
        var unique = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("a b\tc", "TGCATGCCGGAATTCCGGTTAACCGG", new string('I', 26)), new BisulfiteReadInput("none", "AAAAAAAAAAAAAAAAAAAAAAAAAAAA", new string('I', 28))]);
        var sam = EpigeneticsAnalyzer.FormatBismarkSam(genome, unique, new BismarkSamOptions { CommandLine = "x" });
        Assert.That(sam.Where(l => l[0] != '@').Count(), Is.EqualTo(1));
        Assert.That(sam.First(l => l[0] != '@').Split('\t')[0], Is.EqualTo("a_b_c"));
        Assert.That(sam[^1], Does.StartWith("a_b_c\t"));
    }

    [Test]
    public void Validation()
    {
        var genome = new BisulfiteGenome("chr1", "ACGTACGTTGCATGCCGGAATTCCGGTTAACCGGTT");
        var empty = new List<EpigeneticsAnalyzer.BisulfiteReadAlignment>();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatBismarkSam(null!, empty));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatBismarkSam(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatBismarkSam(genome, empty, new BismarkSamOptions { ReadGroupSample = "s" }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatBismarkSam(genome, new List<EpigeneticsAnalyzer.BisulfitePairAlignment>(), new BismarkSamOptions { OldFlag = true }));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)null!));
        });
    }

    [Test]
    public void AlignerOptions_FollowTheOptionOrderOfTheScript()
    {
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.BismarkAlignerOptions(), Is.EqualTo("-q --score-min L,0,-0.2 --ignore-quals"));
            Assert.That(EpigeneticsAnalyzer.BismarkAlignerOptions(null, paired: true), Is.EqualTo("-q --score-min L,0,-0.2 --ignore-quals --no-mixed --no-discordant --dovetail --maxins 500"));
            Assert.That(EpigeneticsAnalyzer.BismarkAlignerOptions(new BisulfiteAlignmentOptions { Local = true, QualityEncoding = EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred64 }, false, true),
                Is.EqualTo("-f --phred64 --local --score-min G,20,8 --ignore-quals"));
        });
    }
}
