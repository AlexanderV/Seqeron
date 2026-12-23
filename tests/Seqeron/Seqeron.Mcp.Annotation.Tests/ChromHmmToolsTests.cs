using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// ChromHMM learning / utility tools (EPIGEN-CHROM-001). Expected values are the output of ChromHMM.jar v1.28 on the same
/// inputs (see the tool's C# tests, EpigeneticsAnalyzer_ChromHmmLearn_Tests); here a small hand-checkable set.
/// </summary>
[TestFixture]
public class ChromHmmToolsTests
{
    // Two marks, two planted states in 40-bin blocks.
    private static int[][][] Data() =>
    [
        Enumerable.Range(0, 200).Select(t => (t / 40) % 2 == 0 ? new[] { 1, t % 10 == 0 ? 1 : 0 } : new[] { 0, t % 4 == 0 ? 0 : 1 }).ToArray()
    ];

    [Test]
    public void LearnChromatinModel_ReturnsAModelTheOtherToolsAccept()
    {
        var learned = AnnotationTools.LearnChromatinModel(Data(), ["a", "b"], 2);

        Assert.Multiple(() =>
        {
            Assert.That(learned.Model, Does.StartWith("2\t2\tE\t"));
            Assert.That(learned.Emissions, Has.Length.EqualTo(2));
            Assert.That(learned.Transitions[0].Sum(), Is.EqualTo(1).Within(1e-12));
            Assert.That(learned.LogLikelihood, Is.LessThan(0));
        });

        var swapped = AnnotationTools.ReorderChromatinModel(learned.Model, [2, 1]);
        Assert.That(swapped.Emissions[0], Is.EqualTo(learned.Emissions[1]));
        Assert.That(swapped.Model, Does.StartWith("2\t2\tU\t"));

        var same = AnnotationTools.CompareChromatinModels(learned.Model, [swapped.Model]);
        Assert.That(same.BestCorrelation.Select(r => r[0]).ToArray(), Is.EqualTo(new[] { 1.0, 1.0 }).Within(1e-12));
    }

    // 4 bins of state 1 then 6 of state 2; the annotation covers 100 bp of state 1 only:
    // fold(state 1) = 1 / (4/10) = 2.5, Base = 100 * 0.5 bin / 10 bins = 5 %.
    [Test]
    public void ChromatinOverlapAndNeighborhoodEnrichment_HandComputed()
    {
        ChromatinSegmentDto[] segments = [new("chr1", 0, 800, 1), new("chr1", 800, 2000, 2)];

        var overlap = AnnotationTools.ChromatinOverlapEnrichment(segments, [new("x", [new("chr1", 0, 100)])]);
        var near = AnnotationTools.ChromatinNeighborhoodEnrichment(segments, [new("chr1", 800)], left: 1, right: 0);

        Assert.Multiple(() =>
        {
            Assert.That(overlap.States, Is.EqualTo(new[] { 1, 2 }));
            Assert.That(overlap.FoldEnrichment[0][0], Is.EqualTo(2.5).Within(1e-12));
            Assert.That(overlap.FoldEnrichment[1][0], Is.EqualTo(0).Within(1e-12));
            Assert.That(overlap.CategoryGenomePercent[0], Is.EqualTo(5).Within(1e-12));
            Assert.That(near.Offsets, Is.EqualTo(new[] { -200, 0 }));
            Assert.That(near.FoldEnrichment[0], Is.EqualTo(new double?[] { 2.5, 0 }));
        });
    }

    [Test]
    public void ChromatinBrowserBed_WritesBed9()
    {
        var bed = AnnotationTools.ChromatinBrowserBed([new("chr1", 0, 200, 2)], "s", palette: "roadmap15", includeHeader: false);

        Assert.That(bed.Bed, Is.EqualTo("chr1\t0\t200\t2\t0\t.\t0\t200\t255,69,0\n"));
    }

    [Test]
    public void ChromHmmTools_RejectInvalidInput()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => AnnotationTools.LearnChromatinModel(Data(), ["a", "b"], 2, initialization: "x"),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AnnotationTools.ReorderChromatinModel(""), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AnnotationTools.ChromatinBrowserBed([new("chr1", 0, 200, 1)], "s", view: "x"),
                NUnit.Framework.Throws.ArgumentException);
        });
    }
}
