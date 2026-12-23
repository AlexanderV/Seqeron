using Seqeron.Genomics.Infrastructure;
using NUnit.Framework;
using Cbs = Seqeron.Genomics.Infrastructure.CircularBinarySegmentation;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// SV-CNV-001: circular binary segmentation. Every expected value is the output of Bioconductor DNAcopy 1.88.0
/// (R 4.3.3) for the same data with <c>set.seed(0xA5EED); segment(CNA(x, chrom, 1:n, presorted=TRUE), ...)</c>,
/// except the pruning case noted below.
/// </summary>
[TestFixture]
public class CircularBinarySegmentationTests
{
    private const double RRounded = 5.0001e-5; // DNAcopy rounds seg.mean to 4 decimals

    // rep(levels, lengths) + 0.25*sin(i*1.7) + 0.15*cos(i*0.37), i = 1..n
    private static double[] Series(double[] levels, int[] lengths)
    {
        var values = levels.SelectMany((level, k) => Enumerable.Repeat(level, lengths[k])).ToArray();
        for (int i = 1; i <= values.Length; i++)
            values[i - 1] += 0.25 * Math.Sin(i * 1.7) + 0.15 * Math.Cos(i * 0.37);
        return values;
    }

    private static double[] Long() => Series(new[] { 0, 0.58, -1, 0 }, new[] { 100, 60, 8, 150 });
    private static double[] Short() => Series(new[] { 0, 1, 1.3, 1.1 }, new[] { 20, 20, 20, 20 });

    private static void AssertSegments(IReadOnlyList<Cbs.Segment> actual, params (int Count, double Mean)[] expected)
    {
        Assert.That(actual.Select(s => s.Count), Is.EqualTo(expected.Select(e => e.Count)));
        Assert.That(actual.Select(s => s.Start), Is.EqualTo(expected.Select((_, i) => expected.Take(i).Sum(e => e.Count))));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i].Mean, Is.EqualTo(expected[i].Mean).Within(RRounded), $"mean of segment {i}");
    }

    private static IReadOnlyList<Cbs.Segment> One(double[] x, Cbs.Options? options = null, double[]? weights = null)
        => Cbs.SegmentChromosomes(
            new[] { x }, weights is null ? null : new[] { weights }, options)[0];

    [TestCase(Cbs.PValueMethod.Hybrid, 2)]
    [TestCase(Cbs.PValueMethod.Permutation, 2)]
    [TestCase(Cbs.PValueMethod.Hybrid, 5)]
    public void Segment_LongSeries_MatchesDnaCopy(Cbs.PValueMethod method, int minWidth)
    {
        AssertSegments(One(Long(), new Cbs.Options { Method = method, MinWidth = minWidth }),
            (100, -0.002300), (60, 0.588900), (8, -1.040200), (150, -0.002900));
    }

    [Test]
    public void Segment_Weighted_MatchesDnaCopy()
    {
        var weights = Enumerable.Range(0, 318).Select(i => new[] { 1.0, 2.0, 0.5 }[i % 3]).ToArray();

        AssertSegments(One(Long(), weights: weights), (100, -0.001800), (60, 0.588600), (8, -0.995800), (150, -0.005300));
    }

    [Test]
    public void Segment_UndoSd_MatchesDnaCopy()
    {
        AssertSegments(One(Long(), new Cbs.Options { Undo = Cbs.UndoMethod.SdUndo, UndoSd = 3 }),
            (160, 0.219400), (8, -1.040200), (150, -0.002900));
    }

    [Test]
    public void Segment_NoUndoAndPruneKeepingAll_MatchesDnaCopy()
    {
        var expected = new[] { (20, 0.029400), (24, 1.008600), (13, 1.366500), (23, 1.088600) };

        AssertSegments(One(Short()), expected);
        AssertSegments(One(Short(), new Cbs.Options { Undo = Cbs.UndoMethod.Prune }), expected);
    }

    [Test]
    public void Segment_PruneToOneChangePoint_KeepsTheBestOne()
    {
        // With undo.prune = 5 a single change point suffices. DNAcopy 1.88.0 prune.f then returns the LAST change
        // point (57 | 23); the change point with the smallest residual sum of squares is after probe 20.
        var x = Short();
        var segments = One(x, new Cbs.Options { Undo = Cbs.UndoMethod.Prune, UndoPrune = 5 });

        AssertSegments(segments, (20, x.Take(20).Average()), (60, x.Skip(20).Average()));
    }

    [Test]
    public void Segment_SmoothOutliers_UsesDnaCopySmoothedValues()
    {
        // smooth.CNA replaces the outliers at probes 50 and 200 by 0.450749403436 and -0.523661592658.
        var x = Long();
        x[49] = 4;
        x[199] = -4;
        var smoothed = (double[])x.Clone();
        smoothed[49] = 0.450749403436;
        smoothed[199] = -0.523661592658;

        var actual = One(x, new Cbs.Options { SmoothOutliers = true });
        var expected = One(smoothed);

        Assert.That(actual.Select(s => s.Count), Is.EqualTo(expected.Select(s => s.Count)));
        for (int i = 0; i < actual.Count; i++)
            Assert.That(actual[i].Mean, Is.EqualTo(expected[i].Mean).Within(1e-11));
    }

    [Test]
    public void Segment_TwoChromosomes_ShareOneRandomStream()
    {
        var result = Cbs.SegmentChromosomes(new[] { Long(), Short() });

        AssertSegments(result[0], (100, -0.002300), (60, 0.588900), (8, -1.040200), (150, -0.002900));
        AssertSegments(result[1], (20, 0.029400), (24, 1.008600), (13, 1.366500), (23, 1.088600));
    }

    [Test]
    public void SequentialBoundary_MatchesDnaCopyGetbdry()
    {
        // getbdry(0.05, 10000, 101) equals DNAcopy's stored default.DNAcopy.bdry.
        var defaults = Cbs.SequentialBoundary(0.05, 10000, 101);
        var small = Cbs.SequentialBoundary(0.1, 1000, 11);

        Assert.Multiple(() =>
        {
            Assert.That(defaults.Take(6), Is.EqualTo(new[] { 9500, 8352, 9864, 7316, 9174, 9936 }));
            Assert.That(defaults.Sum(v => (long)v), Is.EqualTo(32930329));
            Assert.That(small.Sum(), Is.EqualTo(50932));
            Assert.That(small.Reverse().Take(5), Is.EqualTo(new[] { 999, 982, 948, 902, 847 }));
        });
    }

    [Test]
    public void Segment_DegenerateInput()
    {
        var result = Cbs.SegmentChromosomes(new[] { Array.Empty<double>(), new[] { 0.3 }, new[] { 0.5, 0.5, 0.5, 0.5, 0.5 } });

        Assert.That(result[0], Is.Empty);
        Assert.That(result[1], Is.EqualTo(new[] { new Cbs.Segment(0, 1, 0.3) }));
        Assert.That(result[2], Is.EqualTo(new[] { new Cbs.Segment(0, 5, 0.5) }));
    }

    [Test]
    public void Segment_InvalidArguments_Throw()
    {
        var x = new[] { new[] { 0.0, 1.0 } };

        Assert.Throws<ArgumentNullException>(() => Cbs.SegmentChromosomes(null!));
        Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(new[] { new[] { double.NaN } }));
        Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(x, new[] { new[] { 1.0, 0.0 } }));
        Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(x, new[] { new[] { 1.0 } }));
        foreach (var options in new[]
        {
            new Cbs.Options { Alpha = 0 },
            new Cbs.Options { Alpha = 1 },
            new Cbs.Options { Permutations = 0 },
            new Cbs.Options { MinWidth = 1 },
            new Cbs.Options { MinWidth = 6 },
            new Cbs.Options { NMin = 99 },
            new Cbs.Options { Eta = 0 },
            new Cbs.Options { Trim = 0.5 },
        })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => Cbs.SegmentChromosomes(x, options: options));
        }
    }

    // R 4.3.3: lchoose(10000, 500), lchoose(200, 3), cumsum(c(0.1, 0.2, 0.3)).
    [Test]
    public void StatisticsHelper_LogChooseAndCumulativeSum_MatchR()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.LogChooseAccurate(10000, 500), Is.EqualTo(1981.1516704182625).Within(1e-12 * 1981));
            Assert.That(StatisticsHelper.LogChooseAccurate(200, 3), Is.EqualTo(14.088129752739011).Within(1e-13));
            Assert.That(StatisticsHelper.ExtendedPrecisionCumulativeSum(new[] { 0.1, 0.2, 0.3 }),
                Is.EqualTo(new[] { 0.1, 0.30000000000000004, 0.6 }));
        });
    }
}
