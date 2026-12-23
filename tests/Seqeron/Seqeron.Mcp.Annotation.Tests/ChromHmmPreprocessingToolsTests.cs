using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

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
}
