using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class SegmentCopyNumberTests
{
    private static List<CopyNumberProbeDto> Probes(double logRatio) =>
        Enumerable.Range(1, 5)
            .Select(i => new CopyNumberProbeDto("chr1", i * 100, logRatio, 0.5))
            .ToList();

    [Test]
    public void SegmentCopyNumber_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.SegmentCopyNumber(Probes(0.0)));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.SegmentCopyNumber(null!));
    }

    [Test]
    public void SegmentCopyNumber_Binding_InvokesSuccessfully()
    {
        // CBS: a constant log ratio has no change point -> one segment. CopyNumber = round(2 * 2^meanLogR). meanLogR 0 -> CN 2 (diploid).
        var result = AnnotationTools.SegmentCopyNumber(Probes(0.0));

        Assert.That(result.Segments, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result.Segments[0].LogRatio, Is.EqualTo(0.0).Within(1e-10));
            Assert.That(result.Segments[0].CopyNumber, Is.EqualTo(2));
            Assert.That(result.Segments[0].ProbeCount, Is.EqualTo(5));
            Assert.That(result.Segments[0].Start, Is.EqualTo(100));
            Assert.That(result.Segments[0].End, Is.EqualTo(500));
        });
    }

    [Test]
    public void SegmentCopyNumber_HalfDepth_CopyNumberOne()
    {
        // meanLogR -1 -> round(2 * 2^-1) = round(1) = 1 (single-copy deletion).
        var result = AnnotationTools.SegmentCopyNumber(Probes(-1.0));
        Assert.That(result.Segments, Has.Count.EqualTo(1));
        Assert.That(result.Segments[0].CopyNumber, Is.EqualTo(1));
    }

    [Test]
    public void SegmentCopyNumber_ShortChromosome_OneSegment()
    {
        // DNAcopy 1.88.0 segment() reports a chromosome too short to split as one segment (num.mark = 3).
        var few = Enumerable.Range(1, 3)
            .Select(i => new CopyNumberProbeDto("chr1", i * 100, 0.0, 0.5)).ToList();
        var segment = AnnotationTools.SegmentCopyNumber(few).Segments.Single();
        Assert.That(segment.ProbeCount, Is.EqualTo(3));
    }

    [Test]
    public void SegmentCopyNumber_Step_SplitsAtChangePoint()
    {
        // DNAcopy 1.88.0, set.seed(0xA5EED): 30 probes at 0 then 30 at -1 give two segments of 30.
        var probes = Enumerable.Range(1, 60)
            .Select(i => new CopyNumberProbeDto("chr1", i * 100, (i <= 30 ? 0.0 : -1.0) + (i % 2 == 0 ? 0.01 : -0.01), 0.5))
            .ToList();

        var result = AnnotationTools.SegmentCopyNumber(probes).Segments;

        Assert.That(result.Select(s => (s.Start, s.End, s.CopyNumber)), Is.EqualTo(new[] { (100, 3000, 2), (3100, 6000, 1) }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.SegmentCopyNumber(probes, undoSplits: "x"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.SegmentCopyNumber(probes, weights: new[] { 1.0 }));
    }

    [Test]
    public void SegmentCopyNumber_PurityPloidySex_MatchesCnvKitCall()
    {
        // CNVkit 0.9.14 call -m clonal --purity 0.6, log2 0.3 on chr1: cn 3, log2 0.4701366697947143.
        var impure = AnnotationTools.SegmentCopyNumber(Probes(0.3), purity: 0.6).Segments.Single();
        Assert.That(impure.CopyNumber, Is.EqualTo(3));
        Assert.That(impure.LogRatio, Is.EqualTo(0.4701366697947143).Within(1e-12));
        Assert.That(impure.BAlleleFrequency, Is.EqualTo(0.5).Within(1e-12));
        Assert.That(AnnotationTools.SegmentCopyNumber(Probes(0.0), ploidy: 4).Segments.Single().CopyNumber, Is.EqualTo(4));
        var y = Probes(0.0).Select(p => p with { Chromosome = "chrY" }).ToList();
        Assert.That(AnnotationTools.SegmentCopyNumber(y, sampleSex: "male").Segments.Single().CopyNumber, Is.EqualTo(1));
        Assert.Throws<ArgumentException>(() => AnnotationTools.SegmentCopyNumber(y, sampleSex: "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.SegmentCopyNumber(y, purity: 0));
    }

    // DNAcopy 1.88.0 (R 4.3.3): set.seed(0xA5EED); segments.p(segment(CNA(x, rep(1,60), 100*(1:60), presorted=TRUE)))
    // with x = rep(c(0,-1), c(30,30)) + 0.5*sin((1:60)*1.7): two segments of 30.
    [Test]
    public void SegmentCopyNumber_SegmentPValues_AddsChangePoint()
    {
        var probes = Enumerable.Range(1, 60)
            .Select(i => new CopyNumberProbeDto("chr1", i * 100, (i <= 30 ? 0.0 : -1.0) + 0.5 * Math.Sin(i * 1.7), 0.5))
            .ToList();

        var without = AnnotationTools.SegmentCopyNumber(probes);
        var result = AnnotationTools.SegmentCopyNumber(probes, segmentPValues: true);

        Assert.That(without.Segments.Select(x => x.ChangePoint), Is.All.Null);
        Assert.That(result.Segments, Has.Count.EqualTo(2));
        var point = result.Segments[0].ChangePoint!;
        Assert.Multiple(() =>
        {
            Assert.That(point.Statistic, Is.EqualTo(10.776313777165589).Within(1e-10));
            Assert.That(point.PValue!.Value, Is.EqualTo(2.2440195734751966e-25).Within(1e-10 * 2.2440195734751966e-25));
            Assert.That(point.LowerPosition, Is.EqualTo(2900));
            Assert.That(point.UpperPosition, Is.EqualTo(3000));
            Assert.That(result.Segments[1].ChangePoint, Is.Null);
        });
    }

    [Test]
    public void SegmentCopyNumber_SegmentPValuesWithoutVariation_ReturnsNulls()
    {
        var probes = Enumerable.Range(1, 40)
            .Select(i => new CopyNumberProbeDto("chr1", i * 100, i <= 20 ? 0.0 : -1.0, 0.5))
            .ToList();

        var point = AnnotationTools.SegmentCopyNumber(probes, segmentPValues: true).Segments[0].ChangePoint!;

        Assert.That((point.Statistic, point.PValue, point.LowerPosition, point.UpperPosition),
            Is.EqualTo(((double?)null, (double?)null, 2000, 2000)));
    }
}
