using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// ChromHMM pre-processing / model-selection tools (EPIGEN-CHROM-001, R2-A4). The byte-for-byte comparison with ChromHMM.jar v1.28
/// lives in EpigeneticsAnalyzer_ChromHmmPrep_Tests; here the tools are checked on hand-computable inputs.
/// </summary>
[TestFixture]
public class ChromHmmPreprocessingToolsTests
{
    private static readonly ChromatinChromosomeLengthDto[] Chromosome = [new("c", 1000)];

    // Ten + reads start at 10 (bin 0), mean 13/5 = 2.6, Poisson(2.6) threshold 10 -> only bin 0 present (see the C# test).
    private static string Bed() => string.Concat(Enumerable.Repeat("c\t10\t46\t+\n", 10)) + "c\t963\t999\t-\nc\t960\t999\t-\nc\t450\t486\t+\n";

    [Test]
    public void BinarizeChromatinReads_Bed_CallsTheBinWithTheReads()
    {
        var result = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed\n", [new("r.bed", Bed())]);

        var chromosome = result.Chromosomes.Single();
        Assert.Multiple(() =>
        {
            Assert.That(chromosome.Signal!.Select(r => r[0]), Is.EqualTo(new[] { 10, 0, 1, 0, 2 }));
            Assert.That(chromosome.Binary!.Select(r => r[0]), Is.EqualTo(new[] { 1, 0, 0, 0, 0 }));
            Assert.That(chromosome.BinaryFiles.Single().Text, Is.EqualTo("x\tc\nK\n1\n0\n0\n0\n0\n"));
        });
    }

    [Test]
    public void BinarizeChromatinReads_Sam_AndInvalidInput()
    {
        const string sam = "q1\t0\tc\t301\t60\t36M\t*\t0\t0\tA\tI\n";
        var result = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.sam\n", [new("r.sam", sam)], "sam");
        Assert.That(result.Chromosomes.Single().Signal!.Select(r => r[0]), Is.EqualTo(new[] { 0, 0, 1, 0, 0 }));

        Assert.Throws<ArgumentException>(() => AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed\n", [new("r.bed", Bed())], "bam"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed\n", [new("r.bed", Bed()), new("r.bed", "")]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tmissing.bed\n", [new("r.bed", Bed())]));
    }

    [Test]
    public void MergeChromatinBinary_JoinsTheColumnsOfTheSets()
    {
        var merged = AnnotationTools.MergeChromatinBinary(
        [
            new("b", [new("y_binary.txt", "x\tc\nM2\n0\n1\n")]),
            new("a", [new("y_binary.txt", "x\tc\nM1\n1\n1\n")])
        ]);

        Assert.That(merged.Files.Single().Text, Is.EqualTo("x\tc\nM1\tM2\n1\t0\n1\t1\n"));
    }

    [Test]
    public void ConvertGeneTable_WritesTssAnnotation()
    {
        const string table = "h\n0\tg1\tc\t+\t100\t900\t110\t890\t1\t100,\t900,\n";
        var files = AnnotationTools.ConvertGeneTable(table, Chromosome, "p", "hg", 150).Files;

        Assert.That(files.Select(f => f.Name), Does.Contain("pTSS150bp.hg.bed").And.Contain("pTSS.hg.txt"));
        Assert.That(files.Single(f => f.Name == "pTSS150bp.hg.bed").Text, Does.Contain("c\t0\t251"));
    }

    private const string Model = "3\t2\tE\t-1.0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.3\nprobinit\t3\t0.2\n"
        + "transitionprobs\t1\t1\t0.8\ntransitionprobs\t1\t2\t0.1\ntransitionprobs\t1\t3\t0.1\n"
        + "transitionprobs\t2\t1\t0.1\ntransitionprobs\t2\t2\t0.8\ntransitionprobs\t2\t3\t0.1\n"
        + "transitionprobs\t3\t1\t0.1\ntransitionprobs\t3\t2\t0.1\ntransitionprobs\t3\t3\t0.8\n"
        + "emissionprobs\t1\t0\tm1\t0\t0.1\nemissionprobs\t1\t0\tm1\t1\t0.9\nemissionprobs\t1\t1\tm2\t0\t0.1\nemissionprobs\t1\t1\tm2\t1\t0.9\n"
        + "emissionprobs\t2\t0\tm1\t0\t0.1\nemissionprobs\t2\t0\tm1\t1\t0.9\nemissionprobs\t2\t1\tm2\t0\t0.2\nemissionprobs\t2\t1\tm2\t1\t0.8\n"
        + "emissionprobs\t3\t0\tm1\t0\t0.9\nemissionprobs\t3\t0\tm1\t1\t0.1\nemissionprobs\t3\t1\tm2\t0\t0.9\nemissionprobs\t3\t1\tm2\t1\t0.1\n";

    [Test]
    public void PruneChromatinStates_RemovesTheRedundantState_With1BasedNumbers()
    {
        var step = AnnotationTools.PruneChromatinStates([new("model_3.txt", Model)]).Steps.Single();

        Assert.Multiple(() =>
        {
            Assert.That(step.EliminatedState, Is.EqualTo(1));
            Assert.That(step.RetainedStates, Is.EqualTo(new[] { 2, 3 }));
            Assert.That(step.TotalAgreement, Is.EqualTo(-0.1).Within(1e-12));
            Assert.That(step.FileName, Is.EqualTo("elim_2_model_3.txt"));
        });
    }

    [Test]
    public void EvalChromatinSubset_SegmentsAndStates_AgreeAndInvalidMaskThrows()
    {
        // bins (1,1),(1,0),(0,1),(0,0): with both marks states S1,S1,S3,S3 (1-based); with mark 1 alone the same assignment.
        int[][] bins = [[1, 1], [1, 0], [0, 1], [0, 0]];
        var states = new ChromatinSubsetSequenceDto(bins, States: [1, 1, 3, 3]);
        var segments = new ChromatinSubsetSequenceDto(bins, Segments: [new("c", 0, 400, 1), new("c", 400, 800, 3)]);

        var viaStates = AnnotationTools.EvalChromatinSubset(Model, [states], "10");
        var viaSegments = AnnotationTools.EvalChromatinSubset(Model, [segments], "10", binSize: 200);

        Assert.Multiple(() =>
        {
            Assert.That(viaSegments.Confusion, Is.EqualTo(viaStates.Confusion));
            Assert.That(viaStates.Marks, Is.EqualTo(new[] { "m1" }));
            Assert.That(viaStates.Confusion.Sum(r => r.Sum()), Is.EqualTo(4));
            Assert.That(viaStates.Text, Does.StartWith("EvalSubset\t10\tm1\n"));
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.EvalChromatinSubset(Model, [states], "1"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EvalChromatinSubset(Model, [states], "10", stateLabel: "EE"));
    }
    // Two states over 400 marks that are both nearly absent in the data (P(present) 0.001 / 0.002, all marks observed present): the
    // emission products of both states underflow to 0, so the jar's default path floors both rows at 1e-300 (a tie that goes to
    // state 1), while -many rescales mark by mark and keeps the 2^400 ratio in favour of state 2. -lowmem changes no number.
    private static string UnderflowModel()
    {
        var sb = new System.Text.StringBuilder("2\t400\tE\t-1.0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.5\n");
        foreach (int a in new[] { 1, 2 })
            foreach (int b in new[] { 1, 2 })
                sb.Append("transitionprobs\t").Append(a).Append('\t').Append(b).Append("\t0.5\n");
        for (int state = 1; state <= 2; state++)
        {
            double present = state == 1 ? 0.001 : 0.002;
            for (int m = 0; m < 400; m++)
            {
                sb.Append("emissionprobs\t").Append(state).Append('\t').Append(m).Append("\tm").Append(m).Append("\t0\t")
                    .Append((1 - present).ToString("R", System.Globalization.CultureInfo.InvariantCulture)).Append('\n');
                sb.Append("emissionprobs\t").Append(state).Append('\t').Append(m).Append("\tm").Append(m).Append("\t1\t")
                    .Append(present.ToString("R", System.Globalization.CultureInfo.InvariantCulture)).Append('\n');
            }
        }

        return sb.ToString();
    }

    [Test]
    public void EvalChromatinSubset_NumericalSwitches_SelectTheJarsCodePaths()
    {
        int[][] bins = Enumerable.Range(0, 3).Select(_ => Enumerable.Repeat(1, 400).ToArray()).ToArray();
        var sequence = new ChromatinSubsetSequenceDto(bins, States: [2, 2, 2]);
        string all = new('1', 400);

        var defaults = AnnotationTools.EvalChromatinSubset(UnderflowModel(), [sequence], all);
        var many = AnnotationTools.EvalChromatinSubset(UnderflowModel(), [sequence], all, many: true);
        var lowMemory = AnnotationTools.EvalChromatinSubset(UnderflowModel(), [sequence], all, lowMemory: true);
        var scaleBeta = AnnotationTools.EvalChromatinSubset(UnderflowModel(), [sequence], all, scaleBeta: true);

        Assert.Multiple(() =>
        {
            Assert.That(defaults.Confusion, Is.EqualTo(new[] { new[] { 0.0, 0.0 }, new[] { 3.0, 0.0 } }));   // both rows floored: tie -> state 1
            Assert.That(many.Confusion, Is.EqualTo(new[] { new[] { 0.0, 0.0 }, new[] { 0.0, 3.0 } }));       // 2^400 ratio kept: state 2
            Assert.That(lowMemory.Confusion, Is.EqualTo(defaults.Confusion));
            Assert.That(scaleBeta.Confusion, Is.EqualTo(defaults.Confusion));
        });
    }

    [Test]
    public void SegmentChromatinStates_NumericalSwitches_AreForwarded()
    {
        int[][] bins = Enumerable.Range(0, 3).Select(_ => Enumerable.Repeat(1, 400).ToArray()).ToArray();

        var defaults = AnnotationTools.SegmentChromatinStates(bins, modelText: UnderflowModel(), binSize: 200);
        var many = AnnotationTools.SegmentChromatinStates(bins, modelText: UnderflowModel(), binSize: 200, many: true);

        Assert.Multiple(() =>
        {
            Assert.That(defaults.Segments.Select(s => s.State), Is.EqualTo(new[] { 1 }));
            Assert.That(many.Segments.Select(s => s.State), Is.EqualTo(new[] { 2 }));
        });
    }

    [Test]
    public void GzipFiles_AreReadAsBase64_AndWrittenWithGzipNames()
    {
        // a gzip read file arrives as base64 under its .gz name and is decompressed as the jar reads it; -gzip names the outputs <name>.gz
        byte[] gz = new EpigeneticsAnalyzer.ChromHmmTextFile("r.bed.gz", Bed()).ToBytes(gzip: true);
        var plain = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed\n", [new("r.bed", Bed())]);
        var zipped = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed.gz\n", [new("r.bed.gz", "", Convert.ToBase64String(gz))], gzip: true);

        var file = zipped.Chromosomes.Single().BinaryFiles.Single();
        Assert.Multiple(() =>
        {
            Assert.That(zipped.Chromosomes.Single().Binary, Is.EqualTo(plain.Chromosomes.Single().Binary));
            Assert.That(file.Name, Is.EqualTo("x_c_binary.txt.gz"));
            Assert.That(file.Text, Is.EqualTo(plain.Chromosomes.Single().BinaryFiles.Single().Text));
            Assert.That(EpigeneticsAnalyzer.ReadChromHmmText(file.Name, Convert.FromBase64String(file.Base64!)), Is.EqualTo(file.Text));
        });
        Assert.Throws<InvalidDataException>(() => AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bed.gz\n", [new("r.bed.gz", "", Convert.ToBase64String(System.Text.Encoding.UTF8.GetBytes("plain")))]));

        var merged = AnnotationTools.MergeChromatinBinary([new("a", [new("y_binary.txt.gz", "", Convert.ToBase64String(new EpigeneticsAnalyzer.ChromHmmTextFile("y", "x\tc\nM1\n1\n1\n").ToBytes(true)))])], gzip: true);
        Assert.That(merged.Files.Single().Name, Is.EqualTo("x_c_binary.txt.gz"));
        Assert.That(merged.Files.Single().Text, Is.EqualTo("x\tc\nM1\n1\n1\n"));
    }

    [Test]
    public void LoadChromatinBinaryFiles_SelectsAndSortsTheBinaryFiles_AndFeedsTheLearner()
    {
        var loaded = AnnotationTools.LoadChromatinBinaryFiles(
        [
            new("b_binary.txt.gz", "", Convert.ToBase64String(new EpigeneticsAnalyzer.ChromHmmTextFile("b", "c\tchr2\nM1\tM2\n0\t1\n").ToBytes(true))),
            new("a_binary.txt", "c\tchr1\nM1\tM2\n1\t0\n1\t1\n"),
            new(".h_binary.txt", "junk"),
            new("notes.txt", "junk")
        ]);

        Assert.Multiple(() =>
        {
            Assert.That(loaded.FileNames, Is.EqualTo(new[] { "a_binary.txt", "b_binary.txt.gz" }));
            Assert.That(loaded.Cells, Is.EqualTo(new[] { "c", "c" }));
            Assert.That(loaded.Chromosomes, Is.EqualTo(new[] { "chr1", "chr2" }));
            Assert.That(loaded.Marks, Is.EqualTo(new[] { "M1", "M2" }));
            Assert.That(loaded.Sequences, Is.EqualTo(new[] { new[] { new[] { 1, 0 }, new[] { 1, 1 } }, new[] { new[] { 0, 1 } } }));
            Assert.That(loaded.Warnings, Is.Empty);
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.LoadChromatinBinaryFiles([new("notes.txt", "x")]));
    }

    [Test]
    public void BinarizeChromatinReads_Bam_ReadsBinaryFilesLikeTheSamText()
    {
        const string sam = "@SQ\tSN:c\tLN:1000\nq1\t0\tc\t301\t60\t36M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGT\t" + "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII" + "\n";
        var bam = new ChromatinTextFileDto("r.bam", "", Convert.ToBase64String(Seqeron.Genomics.IO.BamWriter.FromSamText(sam)));
        var fromBam = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.bam\n", [bam], "bam");
        var fromSam = AnnotationTools.BinarizeChromatinReads(Chromosome, "x\tK\tr.sam\n", [new("r.sam", sam)], "sam");
        Assert.That(fromBam.Chromosomes.Single().Signal!.Select(r => r[0]), Is.EqualTo(new[] { 0, 0, 1, 0, 0 }));
        Assert.That(fromBam.Chromosomes.Single().Signal, Is.EqualTo(fromSam.Chromosomes.Single().Signal));
        Assert.That(fromBam.Chromosomes.Single().Binary, Is.EqualTo(fromSam.Chromosomes.Single().Binary));
    }
}
