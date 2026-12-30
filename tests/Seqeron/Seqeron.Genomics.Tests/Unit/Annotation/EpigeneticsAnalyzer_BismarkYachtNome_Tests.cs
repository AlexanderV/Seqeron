// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R6-A3.1 / A3.2) — `bismark_methylation_extractor --yacht` and `NOMe_filtering`.
// Oracle (TestData/Epigenetics/bismark_yacht_nome_oracle.tsv.gz, tools/review/oracles/B15/bismark_yacht_nome_oracle.py): the unmodified perl scripts of Bismark v0.24.2.
//  - `--yacht` (alone, --no_header, --gzip, --ignore 3 --ignore_3prime 2, --ignore 4, --ignore_3prime 3) on the SAM files of the four single-end runs of bismark_main_oracle (directional, non-directional,
//    PBAT, local): every file the script leaves (the single any_C_context file with read start / read end / orientation, the splitting report, the M-bias table) must be equal line by line;
//  - NOMe_filtering on those yacht files (real genome) and on three synthetic yacht files (a genome with N, lower case and three chromosomes; reads at the chromosome edges, calls of a context other than
//    the genome's, an unknown chromosome): the per-read counts file must be equal line by line.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); the NOMe-seq design of Kelly et al. (2012) Genome Res 22:2497 (GpC methyltransferase, ACG / TCG CpGs).

using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BismarkExtractorOptions = EpigeneticsAnalyzer.BismarkExtractorOptions;
using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkYachtNome_Tests
{
    private static readonly string[] Runs = ["se_d", "se_nd", "se_pb", "se_nd_local"];
    private static readonly string[] Sets = ["yacht", "nohd", "gz", "ign", "ign5", "ign3"];

    // kind -> name -> sub -> lines
    private static readonly Lazy<Dictionary<(string Kind, string Name, string Sub), List<string>>> _oracle = new(Build, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

    private static Dictionary<(string, string, string), List<string>> Build()
    {
        var map = new Dictionary<(string, string, string), List<string>>();
        foreach (var line in Main.GzipResource("bismark_yacht_nome_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 5);
            if (!map.TryGetValue((f[0], f[1], f[2]), out var lines)) map[(f[0], f[1], f[2])] = lines = [];
            lines.Add(f[4]);
        }

        return map;
    }

    private static List<string> Lines(string kind, string name, string sub) => _oracle.Value[(kind, name, sub)];

    private static BismarkExtractorOptions ExtractorOptions(string set) => ApplySet(new BismarkExtractorOptions { InputFile = "reads_bismark_bt2.sam", Yacht = true }, set);

    private static BismarkExtractorOptions ApplySet(BismarkExtractorOptions o, string set) => set switch
    {
        "yacht" => o,
        "nohd" => o with { NoHeader = true },
        "gz" => o with { Gzip = true },
        "ign" => o with { Calling = new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2 } },
        "ign5" => o with { Calling = new BisulfiteCallingOptions { IgnoreFivePrime = 4 } },
        "ign3" => o with { Calling = new BisulfiteCallingOptions { IgnoreThreePrime = 3 } },
        _ => throw new ArgumentOutOfRangeException(nameof(set)),
    };

    private static IReadOnlyList<EpigeneticsAnalyzer.BismarkOutputFile> Generate(string run, string set) =>
        EpigeneticsAnalyzer.GenerateExtractorFiles(Main.Genome(),
            (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)EpigeneticsAnalyzer_BismarkExtractorFiles_Tests.AlignmentsOf(run), ExtractorOptions(set));

    private static string Decode(EpigeneticsAnalyzer.BismarkOutputFile file)
    {
        var bytes = file.Bytes();
        if (!file.Gzip) return Encoding.UTF8.GetString(bytes);
        using var gz = new GZipStream(new MemoryStream(bytes), CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        return reader.ReadToEnd();
    }

    public static IEnumerable<TestCaseData> YachtCases() =>
        from run in Runs from set in Sets select new TestCaseData(run, set).SetName($"EqualsBismarkExtractorYacht({run},{set})");

    [TestCaseSource(nameof(YachtCases))]
    public void Yacht_Files_EqualBismarkExtractor_LineByLine(string run, string set)
    {
        var prefix = set + "/";
        var expected = _oracle.Value.Where(kv => kv.Key.Kind == "yacht" && kv.Key.Name == run && kv.Key.Sub.StartsWith(prefix, StringComparison.Ordinal))
            .ToDictionary(kv => kv.Key.Sub[prefix.Length..], kv => kv.Value, StringComparer.Ordinal);
        var actual = Generate(run, set).ToDictionary(f => f.Name, StringComparer.Ordinal);
        Assert.That(actual.Keys.Order(StringComparer.Ordinal), Is.EqualTo(expected.Keys.Order(StringComparer.Ordinal)), "the set of files");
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
    public void Yacht_CorpusCoversBothOrientationsIndelsAndSoftClips()
    {
        // guards of the oracle: the comparison above is only as strong as the data
        var rows = Lines("yacht", "se_nd_local", "yacht/any_C_context_reads_bismark_bt2.txt").Skip(1).Select(l => l.Split('\t')).ToList();
        var indel = Lines("yacht", "se_nd", "yacht/any_C_context_reads_bismark_bt2.txt").Skip(1).Select(l => l.Split('\t')).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(rows.Select(f => f[7]).Distinct().Order(StringComparer.Ordinal), Is.EqualTo(new[] { "+", "-" }), "both orientations");
            Assert.That(rows.Select(f => f[4][0]).Distinct().Select(char.ToLowerInvariant).Distinct().Order(), Is.EqualTo(new[] { 'h', 'x', 'z' }), "all three contexts in one file");
            Assert.That(rows.Any(f => int.Parse(f[6]) - int.Parse(f[5]) is > 0), Is.True, "forward reads: start < end");
            Assert.That(rows.Any(f => int.Parse(f[6]) - int.Parse(f[5]) is < 0), Is.True, "reverse reads: start (right end) > end (left end)");
            Assert.That(indel.Select(f => f[0]).Distinct().Count(), Is.GreaterThan(150));
        });
    }

    [Test]
    public void Yacht_ImpliesComprehensiveAndMerge_SingleFile_AndReportSaysSo()
    {
        var files = Generate("se_d", "yacht");
        var report = files.Single(f => f.Name.EndsWith("_splitting_report.txt", StringComparison.Ordinal)).Text;
        Assert.Multiple(() =>
        {
            Assert.That(files.Select(f => f.Name).Order(StringComparer.Ordinal), Is.EqualTo(new[] { "any_C_context_reads_bismark_bt2.txt", "reads_bismark_bt2.M-bias.txt", "reads_bismark_bt2_splitting_report.txt" }));
            Assert.That(report, Does.Contain("Output specified: comprehensive\n").And.Contain("Methylation in CHG and CHH context will be merged into \"non-CpG context\" output\n"));
        });
    }

    [Test]
    public void Yacht_IsSingleEndOnly()
    {
        var none = new List<EpigeneticsAnalyzer.BisulfitePairAlignment>();
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.GenerateExtractorFiles(Main.Genome(), none, new BismarkExtractorOptions { Yacht = true }));
    }

    // ---- NOMe_filtering ----

    private static string NomeText(IReadOnlyList<EpigeneticsAnalyzer.NomeReadCounts> reads, string input)
    {
        var file = EpigeneticsAnalyzer.FormatNomeFiltering(reads, input);
        Assert.That(file.Gzip, Is.True);
        return file.Text;
    }

    private static void AssertSameLines(string actual, List<string> expected, string what)
    {
        var got = actual.Split('\n').SkipLast(1).ToList();
        var diffs = new List<string>();
        for (int i = 0; i < Math.Max(got.Count, expected.Count); i++)
        {
            string a = i < got.Count ? got[i] : "<missing>", e = i < expected.Count ? expected[i] : "<missing>";
            if (a != e) diffs.Add($"line {i + 1}:\n  expected {e}\n  actual   {a}");
        }

        Assert.That(diffs, Is.Empty, $"{what}: {diffs.Count} of {expected.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    public static IEnumerable<TestCaseData> NomeRealCases() =>
        from run in Runs from set in new[] { "yacht", "ign", "ign5", "ign3" } select new TestCaseData(run, set).SetName($"EqualsNOMeFiltering({run},{set})");

    [TestCaseSource(nameof(NomeRealCases))]
    public void NomeFiltering_OnTheRealYachtFiles_EqualsTheScript(string run, string set)
    {
        string text = string.Join('\n', Lines("yacht", run, $"{set}/any_C_context_reads_bismark_bt2.txt")) + "\n";
        var reads = EpigeneticsAnalyzer.FilterNomeSeq(Main.Genome(), text);
        AssertSameLines(NomeText(reads, "any_C_context.txt"), Lines("nome_out", $"real_{run}_{set}", "any_C_context.manOwar.txt.gz"), $"{run}/{set}");
    }

    [TestCase("se_d")]
    [TestCase("se_nd_local")]
    public void NomeFiltering_FromOurOwnYachtFile_EqualsTheScript(string run)
    {
        // the whole chain: alignment -> --yacht file -> NOMe_filtering, all of it ours
        var yacht = Generate(run, "yacht").Single(f => f.Name.StartsWith("any_C_context", StringComparison.Ordinal));
        var reads = EpigeneticsAnalyzer.FilterNomeSeq(Main.Genome(), yacht.Text);
        AssertSameLines(NomeText(reads, "any_C_context.txt"), Lines("nome_out", $"real_{run}_yacht", "any_C_context.manOwar.txt.gz"), run);
        Assert.That(reads.Count, Is.GreaterThan(100), "many reads of the corpus are suitable");
        Assert.That(reads.Sum(r => r.MethylatedCpG + r.UnmethylatedCpG), Is.GreaterThan(0));
        Assert.That(reads.Sum(r => r.MethylatedGpC + r.UnmethylatedGpC), Is.GreaterThan(0));
    }

    private static BisulfiteGenome SyntheticGenome(string name)
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? chromosome = null;
        var sb = new StringBuilder();
        foreach (var line in Lines("nome_genome", name, "genome.fa"))
        {
            if (line.StartsWith('>'))
            {
                if (chromosome is not null) chromosomes.Add(new(chromosome, sb.ToString()));
                chromosome = line[1..].Split(' ')[0];
                sb.Clear();
            }
            else sb.Append(line);
        }

        chromosomes.Add(new(chromosome!, sb.ToString()));
        return new BisulfiteGenome(chromosomes);
    }

    [TestCase("syn0")]
    [TestCase("syn1")]
    [TestCase("syn2")]
    public void NomeFiltering_OnSyntheticYachtFiles_EqualsTheScript(string name)
    {
        string text = string.Join('\n', Lines("nome_in", name, "any_C_context.txt")) + "\n";
        var reads = EpigeneticsAnalyzer.FilterNomeSeq(SyntheticGenome(name), text);
        AssertSameLines(NomeText(reads, "any_C_context.txt"), Lines("nome_out", name, "any_C_context.manOwar.txt.gz"), name);
    }

    [Test]
    public void NomeFiltering_SyntheticCorpus_ExercisesEdgesUnknownChromosomesAndEveryCount()
    {
        var all = new[] { "syn0", "syn1", "syn2" }.SelectMany(n => EpigeneticsAnalyzer.FilterNomeSeq(SyntheticGenome(n), string.Join('\n', Lines("nome_in", n, "any_C_context.txt")) + "\n")).ToList();
        var inputs = new[] { "syn0", "syn1", "syn2" }.SelectMany(n => Lines("nome_in", n, "any_C_context.txt").Skip(1).Select(l => l.Split('\t')[0] + n)).Distinct().Count();
        Assert.Multiple(() =>
        {
            Assert.That(all.Count, Is.LessThan(inputs), "unsuitable reads (chromosome edges, unknown chromosome) are dropped");
            Assert.That(all.Sum(r => r.MethylatedCpG), Is.GreaterThan(0));
            Assert.That(all.Sum(r => r.UnmethylatedCpG), Is.GreaterThan(0));
            Assert.That(all.Sum(r => r.MethylatedGpC), Is.GreaterThan(0));
            Assert.That(all.Sum(r => r.UnmethylatedGpC), Is.GreaterThan(0));
            Assert.That(all.All(r => r.Start <= r.End), Is.True, "reverse reads are reported left to right");
        });
    }

    [Test]
    public void NomeFiltering_SuitabilityRule_UsesTheFirstColumnOfTheRead()
    {
        // 30 bp chromosome; the rule is start - 2 > 1 and length >= start - 2 + readLength + 4 with start = column 6 (the right end of a reverse read)
        var genome = new BisulfiteGenome("c", "ACGTACGTAGCTAGGCATCGATCGGCATGC");
        string Line(string id, int start, int end, string strand) => $"{id}\t+\tc\t{Math.Min(start, end) + 2}\tZ\t{start}\t{end}\t{strand}\n";
        string text = "Bismark methylation extractor version v0.24.2\n"
            + Line("fwd_ok", 4, 9, "+")      // 4 - 2 > 1 and 30 >= 4 - 2 + 6 + 4
            + Line("fwd_start3", 3, 8, "+")  // 3 - 2 = 1 is not > 1
            + Line("fwd_end", 21, 26, "+")   // 30 >= 21 - 2 + 6 + 4 = 29
            + Line("fwd_end2", 22, 27, "+")  // 30 >= 30
            + Line("fwd_end3", 23, 28, "+")  // 30 >= 31 fails
            + Line("rev_right", 26, 21, "-"); // start = 26 (right end): 30 >= 26 - 2 + 6 + 4 = 34 fails although the read lies inside
        var reads = EpigeneticsAnalyzer.FilterNomeSeq(genome, text);
        Assert.That(reads.Select(r => r.ReadId), Is.EqualTo(new[] { "fwd_ok", "fwd_end", "fwd_end2" }));
    }

    [Test]
    public void NomeFiltering_CountsOnlyAcgTcgCpGsAndGcContextOutsideCpG()
    {
        // genome (1-based): ...A CG... positions: build a read covering ACG (counts), GCG (CpG of GCG is not A/T-CG: skipped, GC context of a CG is CpG), GCA (counts as GC)
        var genome = new BisulfiteGenome("c", "TTTTACGTTTTGCGTTTTGCATTTTCCGTTTTGCCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT");
        //                                      1234567890123456789012345678901234567890
        string text = string.Join('\n',
            "Bismark methylation extractor version v0.24.2",
            "r1\t+\tc\t6\tZ\t5\t40\t+",   // C of ACG (pos 6): counts, methylated CpG
            "r1\t-\tc\t13\tz\t5\t40\t+",  // C of GCG (pos 13): CpG preceded by G: skipped
            "r1\t-\tc\t20\th\t5\t40\t+",  // C of GCA (pos 20): GC context, unmethylated
            "r1\t+\tc\t27\tZ\t5\t40\t+",  // C of CCG (pos 26 is the first C, 27 the second): second C is CpG preceded by C: skipped
            "r1\t+\tc\t34\tH\t5\t40\t+") + "\n";  // C of GCC (pos 34): GC context, methylated
        var read = EpigeneticsAnalyzer.FilterNomeSeq(genome, text).Single();
        Assert.Multiple(() =>
        {
            Assert.That((read.MethylatedCpG, read.UnmethylatedCpG), Is.EqualTo((1, 0)));
            Assert.That((read.MethylatedGpC, read.UnmethylatedGpC), Is.EqualTo((1, 1)));
            Assert.That((read.Start, read.End), Is.EqualTo((5, 40)));
        });
    }

    [Test]
    public void NomeFiltering_OutputFileName_AndValidation()
    {
        var genome = new BisulfiteGenome("c", "ACGTACGTAGCTAGGCATCGATCGGCATGC");
        var one = EpigeneticsAnalyzer.FilterNomeSeq(genome, "r\t+\tc\t8\tZ\t4\t9\t+\n");
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.FormatNomeFiltering(one, "dir/any_C_context_x.txt").Name, Is.EqualTo("any_C_context_x.manOwar.txt.gz"));
            Assert.That(EpigeneticsAnalyzer.FormatNomeFiltering(one, "any_C_context_x.txt.gz").Name, Is.EqualTo("any_C_context_x.manOwar.txt.gz"));
            Assert.That(EpigeneticsAnalyzer.FormatNomeFiltering(one, "calls").Name, Is.EqualTo("calls.manOwar.txt.gz"));
            Assert.That(EpigeneticsAnalyzer.FormatNomeFiltering(one).Text, Does.StartWith("ReadID\tChr\tStart\tEnd\tmeth_CG\tunmeth_CG\tmeth_GC\tunmeth_GC\nr\tc\t4\t9\t"));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FilterNomeSeq(null!, "x"));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FilterNomeSeq(genome, null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNomeSeq(genome, "Bismark methylation extractor version v0.24.2\n"), "no last read was defined");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNomeSeq(genome, "r\t+\tc\t8\tZ\n"), "a file written without --yacht");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNomeSeq(genome, "r\t*\tc\t8\tZ\t4\t9\t+\n"));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterNomeSeq(genome, "r\t+\tc\tx\tZ\t4\t9\t+\n"));
            Assert.That(EpigeneticsAnalyzer.FilterNomeSeq(genome, "r\t+\tunknown\t8\tZ\t4\t9\t+\n"), Is.Empty, "a chromosome the script does not know: length(undef) >= n is false");
        });
    }
}
