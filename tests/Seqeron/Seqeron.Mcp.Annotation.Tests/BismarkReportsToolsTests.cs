using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R3-A5 (F140-F146): MCP binding of the Bismark stages after the aligner. The algorithms are locked against the Perl scripts of Bismark v0.24.2
/// (deduplicate_bismark, filter_non_conversion, bismark2bedGraph, coverage2cytosine) in <c>EpigeneticsAnalyzer_BismarkReports_Tests</c>; here the bindings are checked
/// for delegation (the same text the scripts write), 1-based SAM positions, option mapping and argument errors.
/// </summary>
[TestFixture]
public class BismarkReportsToolsTests
{
    [Test]
    public void Deduplicate_SingleEnd_KeyIsStartForwardAndEndReverse()
    {
        var r = AnnotationTools.DeduplicateBisulfiteAlignments(reads:
        [
            new("r1", "chr1", "OT", 100, "50M"), new("r2", "chr1", "OT", 100, "30M"),
            new("r3", "chr1", "OB", 100, "50M"), new("r4", "chr1", "OB", 120, "30M"), new("r5", "chr1", "CTOB", 100, "50M"),
        ]);
        Assert.Multiple(() =>
        {
            Assert.That(r.Kept, Is.EqualTo(new[] { true, false, true, false, true }));
            Assert.That((r.Analysed, r.Removed, r.DuplicatePositions, r.Leftover), Is.EqualTo((5, 2, 2, 3)));
            Assert.That(r.Report, Does.Contain("Total number duplicated alignments removed:\t2 (40.00%)"));
        });
    }

    [Test]
    public void Deduplicate_Paired_AndBarcode()
    {
        var pairs = AnnotationTools.DeduplicateBisulfiteAlignments(pairs:
        [
            new("a", "chr1", "OT", 100, "50M", 200, "50M"), new("b", "chr1", "OT", 100, "75M", 200, "50M"), new("c", "chr1", "OB", 200, "50M", 100, "50M"),
        ]);
        Assert.That(pairs.Kept, Is.EqualTo(new[] { true, false, true }));

        var umi = AnnotationTools.DeduplicateBisulfiteAlignments(reads:
        [
            new("x:AAAA", "chr1", "OT", 10, "10M"), new("y:AAAA", "chr1", "OT", 10, "10M"), new("z:CCCC", "chr1", "OT", 10, "10M"),
        ], barcode: true);
        Assert.That(umi.Kept, Is.EqualTo(new[] { true, false, true }));
        Assert.That(umi.Report, Does.Contain("UMI"));
    }

    [Test]
    public void Deduplicate_ArgumentErrors()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.DeduplicateBisulfiteAlignments());
        Assert.Throws<ArgumentException>(() => AnnotationTools.DeduplicateBisulfiteAlignments(reads: [new("a", "c", "OT", 1, "5M")], pairs: [new("a", "c", "OT", 1, "5M", 9, "5M")]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DeduplicateBisulfiteAlignments(reads: [new("a", "c", "XX", 1, "5M")]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DeduplicateBisulfiteAlignments(reads: [new("a", "c", "1", 1, "5M")]), "numeric strand names are not accepted");
        Assert.Throws<ArgumentException>(() => AnnotationTools.DeduplicateBisulfiteAlignments(reads: [new("a", "c", "OB", 1, "5M5=")]), "the script only reads the CIGAR of reverse-strand alignments");
    }

    [Test]
    public void Filter_Thresholds_ConsecutiveAndPercentage()
    {
        var plain = AnnotationTools.FilterNonConvertedReads(["HHH", "HHZZ", "HhH.X", "..Z.z.Z", "XxHhXx"]);
        Assert.That(plain.Removed, Is.EqualTo(new[] { true, false, true, false, true }));
        Assert.That((plain.Analysed, plain.RemovedCount), Is.EqualTo((5, 3)));
        Assert.That(plain.Report, Does.Contain("(at least 3 non-CG calls per read):\t3 (60.0%)"));

        var consecutive = AnnotationTools.FilterNonConvertedReads(["HHhHH", "HHH"], consecutive: true);
        Assert.That(consecutive.Removed, Is.EqualTo(new[] { false, true }));

        var pct = AnnotationTools.FilterNonConvertedReads(["Hhhhh", "Hhhh", "HHHHH"], percentageCutoff: 20);
        Assert.That(pct.Removed, Is.EqualTo(new[] { true, false, true }));
    }

    [Test]
    public void Filter_Pairs_EitherMateFailsThePair_AndArgumentErrors()
    {
        var r = AnnotationTools.FilterNonConvertedReads(pairs: [new("...", "HHH"), new("HH", "HH")]);
        Assert.That(r.Removed, Is.EqualTo(new[] { true, false }));
        Assert.That(r.Report, Does.Contain("paired-end").Or.Contain("pairs"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FilterNonConvertedReads());
        Assert.Throws<ArgumentException>(() => AnnotationTools.FilterNonConvertedReads(["H"], threshold: 0));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FilterNonConvertedReads(["H"], percentageCutoff: 10, consecutive: true));
    }

    [Test]
    public void BedGraph_TextEqualsTheScriptOutput()
    {
        var r = AnnotationTools.BismarkBedGraph(
        [
            new("CpG_context_s.txt",
            [
                "Bismark methylation extractor version v0.24.2", "r1\t+\tchr2\t100\tZ", "r2\t-\tchr2\t100\tz", "r3\t+\tchr1\t7\tZ", "r4\t-\tchr1\t7\tz", "r5\t-\tchr1\t7\tz", "r6\t+\tchr1\t30\tZ",
            ]),
        ]);
        Assert.Multiple(() =>
        {
            Assert.That(r.BedGraph, Is.EqualTo("track type=bedGraph\nchr1\t6\t7\t33.3333333333333\nchr1\t29\t30\t100\nchr2\t99\t100\t50\n"));
            Assert.That(r.Coverage, Is.EqualTo("chr1\t7\t7\t33.3333333333333\t1\t2\nchr1\t30\t30\t100\t1\t0\nchr2\t100\t100\t50\t1\t1\n"));
            Assert.That(r.ZeroBasedCoverage, Does.StartWith("chr1\t6\t7\t"));
            Assert.That(r.Records, Has.Count.EqualTo(3));
        });
        Assert.That(AnnotationTools.BismarkBedGraph([new("CpG_context_s.txt", ["Bismark methylation extractor version v0.24.2", "a\t+\tchr1\t5\tZ"])], cutoff: 2).Coverage, Is.Empty);
    }

    [Test]
    public void BedGraph_OnlyCpGFilesWithoutCx_AndErrors()
    {
        var chh = new BismarkContextFileDto("CHH_context_s.txt", ["Bismark methylation extractor version v0.24.2", "a\t+\tchr1\t5\tH"]);
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkBedGraph([chh]));
        Assert.That(AnnotationTools.BismarkBedGraph([chh], cxContext: true).Coverage, Is.EqualTo("chr1\t5\t5\t100\t1\t0\n"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.BismarkBedGraph([chh], cutoff: 0, cxContext: true));
    }

    [Test]
    public void CytosineReport_CpGRowsContextAndStrands()
    {
        var r = AnnotationTools.BismarkCytosineReport([new("c", "aacgtcgcgaaa")], ["c\t3\t3\t100.000000\t2\t0", "c\t4\t4\t0.000000\t0\t1"]);
        Assert.Multiple(() =>
        {
            Assert.That(r.Report, Is.EqualTo("c\t3\t+\t2\t0\tCG\tCGT\nc\t4\t-\t0\t1\tCG\tCGT\nc\t6\t+\t0\t0\tCG\tCGC\nc\t7\t-\t0\t0\tCG\tCGA\nc\t8\t+\t0\t0\tCG\tCGA\nc\t9\t-\t0\t0\tCG\tCGC\n"));
            Assert.That(r.ContextSummary, Does.StartWith("upstream\tC-context\tfull context\tcount methylated\tcount unmethylated\tpercent methylation\n"));
            Assert.That(r.NomeCoverage, Is.Empty);
            Assert.That(r.DrachReport, Is.Empty);
        });
    }

    [Test]
    public void CytosineReport_SplitByChromosome_AndGzip_ListTheScriptsFiles()
    {
        // two covered chromosomes, one without coverage; the script (Bismark v0.24.2) names x.chr<name>.CpG_report.txt[.gz], the whole-genome summary goes to the last file opened
        BisulfiteChromosomeDto[] genome = [new("a", "aacgtcgcgaaa"), new("b", "ttcgaatt"), new("u", "gcgcgc")];
        string[] coverage = ["a\t3\t3\t100.000000\t2\t0", "b\t3\t3\t0.000000\t0\t1"];
        var plain = AnnotationTools.BismarkCytosineReport(genome, coverage);
        Assert.That(plain.Files, Is.Null, "no layout option: only the text members");

        var split = AnnotationTools.BismarkCytosineReport(genome, coverage, splitByChromosome: true, gzip: true);
        Assert.Multiple(() =>
        {
            Assert.That(split.Files!.Select(f => f.Name), Is.EqualTo(new[]
            {
                "x.chra.cytosine_context_summary.txt", "x.chra.CpG_report.txt.gz", "x.chrb.cytosine_context_summary.txt", "x.chrb.CpG_report.txt.gz",
                "x.chru.cytosine_context_summary.txt", "x.chru.CpG_report.txt.gz"
            }));
            Assert.That(split.Files!.Single(f => f.Name == "x.chra.CpG_report.txt.gz").Text, Does.StartWith("a\t3\t+\t2\t0\tCG\tCGT\n"));
            Assert.That(split.Files!.Single(f => f.Name == "x.chra.cytosine_context_summary.txt").Text, Is.Empty, "all but the last summary file are empty");
            Assert.That(split.Files!.Single(f => f.Name == "x.chru.cytosine_context_summary.txt").Text, Does.StartWith("upstream\t"));
            var zipped = split.Files!.Single(f => f.Name == "x.chrb.CpG_report.txt.gz");
            using var reader = new StreamReader(new System.IO.Compression.GZipStream(new MemoryStream(Convert.FromBase64String(zipped.GzipBase64!)), System.IO.Compression.CompressionMode.Decompress));
            Assert.That(reader.ReadToEnd(), Is.EqualTo(zipped.Text));
            Assert.That(split.Files!.Single(f => f.Name == "x.chra.cytosine_context_summary.txt").GzipBase64, Is.Null);
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkCytosineReport(genome, coverage, mergeCpG: true, splitByChromosome: true));

        var drach = AnnotationTools.BismarkCytosineReport([new("c", "gcAACagcAACa")], ["c\t5\t5\t100.000000\t1\t0"], drach: true, splitByChromosome: true, outputName: "m");
        Assert.That(drach.Files!.Select(f => f.Name), Is.EqualTo(new[] { "m.chrc_DRACH_report.txt", "m.chrc_DRACH.cov" }));
    }

    [Test]
    public void CytosineReport_NomeSeq_AndOptionErrors()
    {
        var chromosomes = new[] { new BisulfiteChromosomeDto("c", "ATCGGCATCGAGCAACGT") };
        var nome = AnnotationTools.BismarkCytosineReport(chromosomes, ["c\t3\t3\t100.000000\t3\t0", "c\t6\t6\t100.000000\t1\t0", "c\t9\t9\t50.000000\t1\t1"], nomeSeq: true);
        Assert.Multiple(() =>
        {
            Assert.That(nome.Report, Is.EqualTo("c\t3\t+\t3\t0\tCG\tCGG\nc\t9\t+\t1\t1\tCG\tCGA\n"));
            Assert.That(nome.NomeCoverage, Is.EqualTo("c\t3\t3\t100.000000\t3\t0\nc\t9\t9\t50.000000\t1\t1\n"));
            Assert.That(nome.GpCReport, Does.Contain("c\t6\t+\t1\t0\tCG").Or.Contain("c\t6\t+\t1\t0"));
        });

        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkCytosineReport([], []));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkCytosineReport(chromosomes, [], mergeCpG: true, cxContext: true));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkCytosineReport(chromosomes, [], discordance: 10));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkCytosineReport(chromosomes, [], nomeSeq: true, mergeCpG: true));
    }

    [Test]
    public void CytosineReport_Drach_ReportsCoveredChromosomesOnly()
    {
        var chromosomes = new[] { new BisulfiteChromosomeDto("c", "GGACTAAAGGACTTT"), new BisulfiteChromosomeDto("d", "GGACTAAA") };
        var r = AnnotationTools.BismarkCytosineReport(chromosomes, ["c\t4\t4\t100.000000\t1\t0"], drach: true);
        Assert.Multiple(() =>
        {
            Assert.That(r.Report, Is.Empty);
            Assert.That(r.DrachReport, Does.Contain("c\t4\t+\t1\t0\tGGACT"));
            Assert.That(r.DrachReport, Does.Not.Contain("d\t"));
            Assert.That(r.DrachCoverage, Does.StartWith("c\t4\t4\t100.000000\t1\t0"));
        });
    }
}
