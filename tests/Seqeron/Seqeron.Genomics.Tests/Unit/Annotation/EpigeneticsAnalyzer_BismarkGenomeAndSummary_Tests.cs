// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R5-A2.4/A2.5) — the converted genome FASTA of bismark_genome_preparation and the summary table of bismark2summary.
// Oracles (TestData/Epigenetics, generators in tools/review/oracles/B15/): the unmodified perl scripts of Bismark v0.24.2 —
//   bismark_genome_conversion_oracle.tsv.gz — bismark_genome_preparation --bowtie2 [--single_fasta | --slam] on the corpus genome and on a two-file edge-case genome (lower case, IUPAC codes, blank lines, CRLF,
//     a last line without a newline, descriptions with tabs after the name);
//   bismark_summary_oracle.tsv.gz — the report files bismark2summary reads (from bismark, deduplicate_bismark, bismark_methylation_extractor runs) and the table it writes.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkGenomeAndSummary_Tests
{
    private static readonly (string Name, string Text)[] EdgeGenome =
    [
        ("a.fa", ">chrA description words\r\nACGTacgtNNRYacgtCCGG\r\n\r\nGGccAATTnnKMACGT\r\nTTTTCCCCGGGGAAAA\r\n>chrB\r\nCGCGCGCG\r\nacgtsw"),
        ("b.fa", ">chrC\tTAB desc\nCCCCCCCCGGGGGGGGAAAATTTT\nacgtacgtacgtacgtacgtacgt\n"),
    ];

    private static List<EpigeneticsAnalyzer.GenomeFastaFile> GenomeFiles(string set)
    {
        if (set == "edge")
            return EdgeGenome.Select(f => new EpigeneticsAnalyzer.GenomeFastaFile(f.Name, f.Text)).ToList();
        using var stream = typeof(EpigeneticsAnalyzer_BismarkGenomeAndSummary_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.bismark_aligner_genome.fa")!;
        using var reader = new StreamReader(stream);
        return [new EpigeneticsAnalyzer.GenomeFastaFile("g.fa", reader.ReadToEnd())];
    }

    public static IEnumerable<TestCaseData> ConversionCases()
    {
        foreach (var set in new[] { "corpus", "edge" })
            foreach (var option in new[] { "default", "single", "slam" })
                yield return new TestCaseData(set, option).SetName($"ConvertGenomeFiles_EqualsBismarkGenomePreparation({set},{option})");
    }

    [TestCaseSource(nameof(ConversionCases))]
    public void ConvertGenomeFiles_EqualsBismarkGenomePreparation(string set, string option)
    {
        var expected = new Dictionary<string, List<string>>();
        var eof = new Dictionary<string, string>();
        var totals = new List<string>();
        foreach (var line in Main.GzipResource("bismark_genome_conversion_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 5);
            if (f[0] != set || f[1] != option) continue;
            if (f[2] == "totals") { totals.Add(f[4]); continue; }
            if (f[3] == "EOF") { eof[f[2]] = f[4]; continue; }
            if (!expected.TryGetValue(f[2], out var lines)) expected[f[2]] = lines = [];
            lines.Add(f[4]);
        }

        var result = EpigeneticsAnalyzer.ConvertGenomeFiles(GenomeFiles(set), singleFasta: option == "single", slam: option == "slam");
        Assert.That(result.Files.Select(f => f.Name).Order(StringComparer.Ordinal), Is.EqualTo(expected.Keys.Order(StringComparer.Ordinal)));
        foreach (var file in result.Files)
        {
            var actual = file.Text.Split('\n').ToList();
            if (actual[^1] == "") actual.RemoveAt(actual.Count - 1);
            Assert.That(actual.Select(l => l.Replace("\r", "<CR>")).ToList(), Is.EqualTo(expected[file.Name]), file.Name);
            Assert.That(file.Text.EndsWith('\n') ? "newline" : "no-newline", Is.EqualTo(eof[file.Name]), file.Name + " end of file");
        }

        string a = option == "slam" ? "T->C:\t" : "C->T:\t", b = option == "slam" ? "A->G:\t" : "G->A:\t";
        Assert.That(new[] { a + result.TotalCT, b + result.TotalGA }, Is.EqualTo(totals));
        Assert.That(result.PerChromosome.Sum(c => c.CT), Is.EqualTo(result.TotalCT));
    }

    [Test]
    public void ConvertGenomeFiles_LongS_U017F_BecomesN_LikeEveryNonAcgtLetter()   // R6-A8: Perl uc() is byte-ASCII
    {
        var longS = EpigeneticsAnalyzer.ConvertGenomeFiles([new EpigeneticsAnalyzer.GenomeFastaFile("g.fa", ">c\nACG\u017fT\n")]);
        var n = EpigeneticsAnalyzer.ConvertGenomeFiles([new EpigeneticsAnalyzer.GenomeFastaFile("g.fa", ">c\nACGNT\n")]);
        Assert.That(longS.Files.Select(f => f.Text), Is.EqualTo(n.Files.Select(f => f.Text)));
        Assert.That(longS.TotalCT, Is.EqualTo(n.TotalCT));
    }

    [Test]
    public void ConvertGenomeFiles_Validation()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles(null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles([]));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles([new("x.fa", "ACGT\n")]), "not FASTA");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles([new("x.fa", ">a\nAC\n>a\nGT\n")]), "duplicate name");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles([new("x.fa", ">\nAC\n")]), "no name");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertGenomeFiles([new("x.fa", "")]), "empty");
        });
    }

    [Test]
    public void SummaryTable_EqualsBismark2Summary_ForRawAndDeduplicatedSamples()
    {
        var inputs = new Dictionary<string, string>();
        var tables = new Dictionary<string, List<string>>();
        string header = "";
        foreach (var line in Main.GzipResource("bismark_summary_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0) continue;
            if (line[0] == '#') { header = line; continue; }
            var f = line.Split('\t', 4);
            if (f[0] == "input") inputs[f[1]] = inputs.GetValueOrDefault(f[1]) + f[3] + "\n";
            else { if (!tables.TryGetValue(f[0], out var l)) tables[f[0]] = l = []; l.Add(f[3]); }
        }

        foreach (var group in new[] { "raw", "dedup" })
        {
            // "#oracle: ... BAM files given: raw: a b c; dedup: d e"
            string bams = header[(header.IndexOf(group + ": ", StringComparison.Ordinal) + group.Length + 2)..];
            var files = bams.Split(';')[0].Split(' ', StringSplitOptions.RemoveEmptyEntries);
            var samples = files.Select(bam =>
            {
                string dir = bam[..bam.IndexOf('/')], b = bam[..^4];
                bool pe = b.EndsWith("_pe", StringComparison.Ordinal);
                string stem = pe ? b[..^3] : b;
                string? dedup = inputs.GetValueOrDefault(pe ? stem + "_pe.deduplication_report.txt" : stem + ".deduplication_report.txt");
                string? split = inputs.GetValueOrDefault(dedup is not null
                    ? (pe ? stem + "_pe.deduplicated_splitting_report.txt" : stem + ".deduplicated_splitting_report.txt")
                    : (pe ? stem + "_pe_splitting_report.txt" : stem + "_splitting_report.txt"));
                return new EpigeneticsAnalyzer.BismarkSummarySample(bam, inputs[pe ? stem + "_PE_report.txt" : stem + "_SE_report.txt"], dedup, split);
            }).ToList();
            Assert.That(dir(samples), Is.Not.Empty);
            var actual = EpigeneticsAnalyzer.FormatBismarkSummaryReport(samples).Split('\n').SkipLast(1).ToList();
            Assert.That(actual, Is.EqualTo(tables["summary_" + group]), group);
        }

        static string dir(List<EpigeneticsAnalyzer.BismarkSummarySample> s) => string.Join(",", s.Select(x => x.BamFile));
    }

    [Test]
    public void SummaryTable_Validation_And_MissingValuesStayEmpty()
    {
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatBismarkSummaryReport(null!));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatBismarkSummaryReport([new("a.sam", "")]));
        var table = EpigeneticsAnalyzer.FormatBismarkSummaryReport([new("a.bam", "Sequences analysed in total:\t5\n")]);
        Assert.That(table.Split('\n')[1], Is.EqualTo("a.bam\t5\t\t\t\t\t\t\t\t\t\t\t\t\t"));
    }
}
