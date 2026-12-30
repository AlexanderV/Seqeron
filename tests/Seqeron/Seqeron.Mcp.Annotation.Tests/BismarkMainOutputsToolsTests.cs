using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R5-A1.4 / R5-A2.6: MCP bindings of the main outputs of the Bismark scripts (format_bismark_sam, bismark_alignment_report, the per-read mode of
/// bismark_methylation_extractor_files, bismark_nucleotide_coverage, convert_bismark_genome, bismark_summary_report). The expected values (SAM lines, report texts,
/// extractor files, bam2nuc tables, converted genome, summary table) are locked line for line against the real Perl scripts of Bismark v0.24.2 in the library tests
/// (EpigeneticsAnalyzer_BismarkMainOutputs_Tests and neighbours); here the bindings are checked for delegation to the library on a small corpus and for argument validation.
/// </summary>
[TestFixture]
public class BismarkMainOutputsToolsTests
{
    private static string Resource(string name)
    {
        using var stream = typeof(BismarkMainOutputsToolsTests).Assembly.GetManifestResourceStream(name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static BisulfiteChromosomeDto[] Genome()
    {
        var chromosomes = new List<BisulfiteChromosomeDto>();
        string? name = null;
        var sb = new StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = new string(line[1..].TakeWhile(ch => ch != ' ' && ch != '\t').ToArray());
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }

        chromosomes.Add(new(name!, sb.ToString()));
        return chromosomes.ToArray();
    }

    private static List<BisulfiteReadInputDto> Reads()
    {
        var lines = Resource("bismark_postalign_reads.fq").Split('\n');
        var reads = new List<BisulfiteReadInputDto>();
        for (int i = 0; i + 3 < lines.Length && reads.Count < 60; i += 4)
            reads.Add(new BisulfiteReadInputDto(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static List<BisulfitePairInputDto> Pairs()
    {
        var l1 = Resource("bismark_postalign_reads_1.fq").Split('\n');
        var l2 = Resource("bismark_postalign_reads_2.fq").Split('\n');
        var pairs = new List<BisulfitePairInputDto>();
        for (int i = 0; i + 3 < l1.Length && pairs.Count < 60; i += 4)
            pairs.Add(new BisulfitePairInputDto(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
        return pairs;
    }

    private static EpigeneticsAnalyzer.BisulfiteGenome LibraryGenome() =>
        new(Genome().Select(c => new KeyValuePair<string, string>(c.Name, c.Sequence)));

    private static EpigeneticsAnalyzer.BisulfiteAlignmentOptions Nd() => new() { Library = EpigeneticsAnalyzer.BisulfiteLibrary.NonDirectional };

    private static List<EpigeneticsAnalyzer.BisulfiteReadInput> LibReads() => Reads().Select(r => new EpigeneticsAnalyzer.BisulfiteReadInput(r.Name, r.Sequence, r.Qualities)).ToList();

    private static List<EpigeneticsAnalyzer.BisulfitePairInput> LibPairs() =>
        Pairs().Select(p => new EpigeneticsAnalyzer.BisulfitePairInput(p.Name, p.Sequence1, p.Sequence2, p.Qualities1, p.Qualities2)).ToList();

    [Test]
    public void FormatBismarkSam_Reads_DelegatesToTheLibrary()
    {
        var genome = LibraryGenome();
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, LibReads(), Nd());
        var expected = EpigeneticsAnalyzer.FormatBismarkSam(genome, alignments, new EpigeneticsAnalyzer.BismarkSamOptions { CommandLine = "x", Alignment = Nd() });
        var result = AnnotationTools.FormatBismarkSam(Genome(), reads: Reads(), library: "NonDirectional", commandLine: "x");
        Assert.That(result.Lines, Is.EqualTo(expected));
        Assert.That(result.Lines.Count(l => l[0] != '@'), Is.GreaterThan(5));
        Assert.That(result.Lines.Where(l => l[0] != '@').All(l => l.Contains("\tXM:Z:") && l.Contains("\tNM:i:") && l.Contains("\tMD:Z:")), Is.True);
    }

    [Test]
    public void FormatBismarkSam_Pairs_DelegatesToTheLibrary_AndHonoursTheTagOptions()
    {
        var genome = LibraryGenome();
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, LibPairs(), Nd());
        var sam = new EpigeneticsAnalyzer.BismarkSamOptions { CommandLine = "y", Alignment = Nd(), ReadGroup = true, StrandId = true };
        var result = AnnotationTools.FormatBismarkSam(Genome(), pairs: Pairs(), library: "NonDirectional", commandLine: "y", readGroup: true, strandId: true);
        Assert.That(result.Lines, Is.EqualTo(EpigeneticsAnalyzer.FormatBismarkSam(genome, alignments, sam)));
        Assert.That(result.Lines.Any(l => l.StartsWith("@RG\t", StringComparison.Ordinal)), Is.True);
        Assert.That(result.Lines.Where(l => l[0] != '@').All(l => l.Contains("\tYS:Z:")), Is.True);
    }

    [Test]
    public void BismarkAlignmentReport_DelegatesToTheLibrary_ForReadsAndPairs()
    {
        var genome = LibraryGenome();
        var se = AnnotationTools.BismarkAlignmentReport(Genome(), reads: Reads(), library: "NonDirectional", inputFile: "a.fq", genomeFolder: "/g/", elapsedSeconds: 3725);
        var pe = AnnotationTools.BismarkAlignmentReport(Genome(), pairs: Pairs(), library: "NonDirectional", inputFile: "a_1.fq", inputFile2: "a_2.fq", genomeFolder: "/g/");
        var seOptions = new EpigeneticsAnalyzer.BismarkReportOptions { InputFile = "a.fq", GenomeFolder = "/g/", Alignment = Nd(), ElapsedSeconds = 3725 };
        var peOptions = new EpigeneticsAnalyzer.BismarkReportOptions { InputFile = "a_1.fq", InputFile2 = "a_2.fq", GenomeFolder = "/g/", Alignment = Nd() };
        Assert.Multiple(() =>
        {
            Assert.That(se.Text, Is.EqualTo(EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, LibReads(), Nd()), seOptions)));
            Assert.That(pe.Text, Is.EqualTo(EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, LibPairs(), Nd()), peOptions)));
            Assert.That(se.Text, Does.EndWith("Bismark completed in 0d 1h 2m 5s\n"));
            Assert.That(se.Text, Does.Contain("Sequences analysed in total:\t60\n"));
            Assert.That(pe.Text, Does.Contain("Sequence pairs analysed in total:\t60\n"));
        });
    }

    [Test]
    public void ExtractorFiles_PerRead_DelegatesToTheLibrary_AndKeepsTheAggregatedMode()
    {
        var genome = LibraryGenome();
        var expected = EpigeneticsAnalyzer.GenerateExtractorFiles(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, LibReads(), Nd()),
            new EpigeneticsAnalyzer.BismarkExtractorOptions { InputFile = "s.sam", Comprehensive = true, Gzip = true, Calling = new EpigeneticsAnalyzer.BisulfiteCallingOptions { IgnoreFivePrime = 2 } });
        var result = AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), reads: Reads(), library: "NonDirectional", inputFile: "s.sam",
            comprehensive: true, gzip: true, ignoreFivePrime: 2);
        Assert.Multiple(() =>
        {
            Assert.That(result.Files, Is.Empty);
            Assert.That(result.RawFiles!.Select(f => f.Name), Is.EqualTo(expected.Select(f => f.Name)));
            Assert.That(result.RawFiles!.Select(f => f.Text), Is.EqualTo(expected.Select(f => f.Text)));
            Assert.That(result.RawFiles!.Where(f => f.Name.EndsWith(".gz", StringComparison.Ordinal)).All(f => f.GzipBase64 is not null), Is.True);
            var gz = result.RawFiles!.First(f => f.GzipBase64 is not null);
            using var reader = new StreamReader(new GZipStream(new MemoryStream(Convert.FromBase64String(gz.GzipBase64!)), CompressionMode.Decompress));
            Assert.That(reader.ReadToEnd(), Is.EqualTo(gz.Text));
            Assert.That(result.RawFiles!.Select(f => f.Name), Does.Contain("s_splitting_report.txt").And.Contain("s.M-bias.txt"));
        });
        var pairs = AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), pairs: Pairs(), library: "NonDirectional", mergeNonCpG: true, noHeader: true);
        Assert.That(pairs.RawFiles!.Select(f => f.Name), Does.Contain("Non_CpG_OT_reads_bismark_bt2.txt").Or.Contain("Non_CpG_OB_reads_bismark_bt2.txt"));
        Assert.That(pairs.RawFiles!.First(f => f.Name.StartsWith("CpG_", StringComparison.Ordinal)).Text, Does.Not.StartWith("Bismark"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, reads: Reads()), "perRead needs the reference");
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome()), "perRead needs reads or pairs");
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), reads: Reads(), pairs: Pairs()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.BismarkMethylationExtractorFiles());
    }

    [Test]
    public void NucleotideCoverage_DelegatesToTheLibrary()
    {
        var genome = LibraryGenome();
        var rows = EpigeneticsAnalyzer.NucleotideCoverage(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, LibReads(), Nd()));
        var result = AnnotationTools.BismarkNucleotideCoverage(Genome(), reads: Reads(), library: "NonDirectional");
        Assert.Multiple(() =>
        {
            Assert.That(result.Rows, Has.Count.EqualTo(20));
            Assert.That(result.Rows.Select(r => (r.Word, r.SampleCount, r.GenomicCount)), Is.EqualTo(rows.Select(r => (r.Word, r.SampleCount, r.GenomicCount))));
            Assert.That(result.NucleotideStats, Is.EqualTo(EpigeneticsAnalyzer.FormatNucleotideCoverage(rows)));
            Assert.That(result.GenomicNucleotideFrequencies, Is.EqualTo(EpigeneticsAnalyzer.FormatGenomicNucleotideFrequencies(genome)));
        });
        var pairs = AnnotationTools.BismarkNucleotideCoverage(Genome(), pairs: Pairs(), library: "NonDirectional");
        Assert.That(pairs.Rows.Sum(r => r.SampleCount), Is.GreaterThan(result.Rows.Take(4).Sum(r => r.SampleCount) / 4));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkNucleotideCoverage(Genome()));
    }

    [Test]
    public void ConvertGenome_DelegatesToTheLibrary_AndValidates()
    {
        var files = new[] { new GenomeFastaFileDto("g.fa", ">chrA desc\nACGTacgtNNRYCCGG\nGGCCAATT\n>chrB\nCGCGAAAA\n") };
        var result = AnnotationTools.ConvertBismarkGenome(files);
        var expected = EpigeneticsAnalyzer.ConvertGenomeFiles([new EpigeneticsAnalyzer.GenomeFastaFile("g.fa", files[0].Text)]);
        Assert.Multiple(() =>
        {
            Assert.That(result.Files.Select(f => (f.Name, f.Text)), Is.EqualTo(expected.Files.Select(f => (f.Name, f.Text))));
            Assert.That((result.TotalCtConversions, result.TotalGaConversions), Is.EqualTo((expected.TotalCT, expected.TotalGA)));
            Assert.That(result.Files[0].Text, Is.EqualTo(">chrA_CT_converted\nATGTATGTNNNNTTGG\nGGTTAATT\n>chrB_CT_converted\nTGTGAAAA\n"));
            Assert.That(AnnotationTools.ConvertBismarkGenome(files, singleFasta: true).Files.Select(f => f.Name), Is.EqualTo(new[] { "CT_conversion/chrA.CT_conversion.fa", "GA_conversion/chrA.GA_conversion.fa", "CT_conversion/chrB.CT_conversion.fa", "GA_conversion/chrB.GA_conversion.fa" }));
            Assert.That(AnnotationTools.ConvertBismarkGenome(files, slam: true).TotalCtConversions, Is.Not.EqualTo(result.TotalCtConversions));
            Assert.Throws<ArgumentException>(() => AnnotationTools.ConvertBismarkGenome([]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.ConvertBismarkGenome([new GenomeFastaFileDto("x.fa", "ACGT")]));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.ConvertBismarkGenome(null!));
        });
    }

    [Test]
    public void SummaryReport_DelegatesToTheLibrary_AndValidates()
    {
        var genome = LibraryGenome();
        string report = EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, LibReads(), Nd()), new EpigeneticsAnalyzer.BismarkReportOptions { Alignment = Nd() });
        var result = AnnotationTools.BismarkSummaryReport([new BismarkSummarySampleDto("x_bismark_bt2.bam", report)]);
        var expected = EpigeneticsAnalyzer.FormatBismarkSummaryReport([new EpigeneticsAnalyzer.BismarkSummarySample("x_bismark_bt2.bam", report)]);
        Assert.Multiple(() =>
        {
            Assert.That(result.Text, Is.EqualTo(expected));
            Assert.That(result.Text.Split('\n')[1], Does.StartWith("x_bismark_bt2.bam\t60\t"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkSummaryReport([new BismarkSummarySampleDto("x.sam", report)]));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.BismarkSummaryReport(null!));
        });
    }

    [Test]
    public void BothOrNeitherReadsAndPairs_IsRejected()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.FormatBismarkSam(Genome()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FormatBismarkSam(Genome(), reads: Reads(), pairs: Pairs()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkAlignmentReport(Genome()));
    }

    [Test]
    public void FormatBismarkSam_Bam_ReturnsTheBinaryFileOfTheSameRecords()
    {
        var result = AnnotationTools.FormatBismarkSam(Genome(), reads: Reads(), library: "NonDirectional", commandLine: "x", bam: true);
        Assert.That(result.BamBase64, Is.Not.Null);
        var decoded = Seqeron.Genomics.IO.BamReader.Read(Convert.FromBase64String(result.BamBase64!));
        Assert.That(decoded.ToSamLines(), Is.EqualTo(result.Lines));
        Assert.That(AnnotationTools.FormatBismarkSam(Genome(), reads: Reads(), library: "NonDirectional", commandLine: "x").BamBase64, Is.Null);
        Assert.Throws<ArgumentException>(() => AnnotationTools.FormatBismarkSam(Genome(), reads: Reads(), library: "NonDirectional", noHeader: true, bam: true));
    }
}
