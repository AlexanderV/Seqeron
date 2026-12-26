using Seqeron.Genomics.Infrastructure;
using NUnit.Framework;
using Cbs = Seqeron.Genomics.Infrastructure.CircularBinarySegmentation;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// SV-CNV-001: DNAcopy <c>segments.p()</c> (change-point p-values and confidence limits) and
/// <c>data.type="binary"</c>. Expected values are the output of Bioconductor DNAcopy 1.88.0 (R 4.3.3) for
/// <c>set.seed(25); segments.p(segment(CNA(x, chrom, 100*seq_along(x), data.type=..., presorted=TRUE)))</c>.
/// </summary>
[TestFixture]
public class CircularBinarySegmentationPValueTests
{
    // set.seed(7); round(rnorm(260, sd=0.25) + rep(c(0,0.6,0,-0.5,0.1), c(60,25,75,30,70)), 3); chromosomes 1:160 and 161:260.
    private static readonly double[] LogRatios =
    {
        0.572, -0.299, -0.174, -0.103, -0.243, -0.237, 0.187, -0.029, 0.038, 0.547, 0.089, 0.679, 0.57,
        0.081, 0.474, 0.117, -0.223, -0.077, -0.001, 0.247, 0.21, 0.176, 0.326, -0.347, 0.318, 0.046,
        0.188, 0.148, -0.246, -0.069, -0.218, 0.18, 0.028, -0.02, -0.105, -0.141, 0.249, -0.276, -0.036,
        0.079, 0.305, -0.175, -0.071, -0.328, -0.098, -0.1, 0.338, 0.148, 0.025, 0.233, -0.066, -0.002,
        0.092, 0.427, 0.181, 0.12, -0.392, 0.08, 0.041, -0.225, 0.619, 0.64, 0.736, 0.776, 0.68,
        0.877, 0.792, 0.888, 0.915, 0.775, 0.708, 0.369, 0.446, 0.383, 0.19, 0.269, 0.378, 0.461,
        0.584, 1.206, 0.686, 0.601, 0.607, 0.502, 0.402, -0.078, -0.087, -0.076, -0.446, 0.147, 0.409,
        -0.161, 0.155, 0.059, 0.212, -0.143, 0.279, -0.385, -0.11, -0.038, 0.13, 0.147, -0.02, -0.294,
        0.077, -0.401, 0.248, 0.256, 0.21, 0.03, -0.107, 0.115, 0.161, 0.153, -0.222, 0.386, -0.31,
        0.276, 0.246, 0.076, -0.389, 0.392, 0.172, -0.044, 0.182, 0.383, 0.127, 0.008, -0.367, 0.255,
        -0.148, 0.203, 0.217, 0.092, 0.284, -0.189, 0.111, 0.229, 0.067, 0.252, -0.365, -0.219, 0.041,
        0.052, 0.121, -0.018, -0.222, 0.121, 0.085, -0.274, -0.089, 0.274, -0.227, -0.052, 0.17, -0.199,
        -0.398, 0.295, 0.306, -0.003, -0.414, -0.476, -0.498, -0.314, -0.239, -0.58, -0.419, -0.329, -0.42,
        -0.979, -1.085, -0.379, -0.205, -0.823, -0.346, -0.436, -0.318, -0.169, -0.463, -0.65, 0.048, 0.082,
        -0.216, -0.548, -0.381, -0.636, -0.236, -0.393, -0.955, -0.673, -0.383, 0.402, 0.03, -0.174, 0.074,
        0.189, -0.121, 0.086, -0.045, 0.261, 0.606, 0.316, 0.094, 0.25, 0.404, -0.194, -0.052, 0.197,
        -0.25, 0.408, 0.104, -0.305, -0.066, -0.044, -0.125, 0.473, 0.066, 0.127, -0.159, -0.011, 0.051,
        -0.217, 0.338, 0.218, -0.04, 0.411, 0.096, -0.098, 0, -0.374, 0.343, -0.028, 0.104, 0.035,
        0.481, -0.268, 0.096, 0.106, 0.1, -0.008, -0.001, 0.139, -0.143, 0.487, 0.007, 0.59, -0.052,
        0.081, -0.357, 0.301, -0.269, -0.643, -0.235, 0.034, 0.004, -0.051, -0.063, 0.539, 0.095, 0.139
    };

    // set.seed(11); as.numeric(runif(240) < rep(c(0.15,0.8,0.2), c(100,60,80)))
    private const string Markers =
        "01011010010000000000000010011000000001010000000100000000000010000010000000000000" +
        "10000000000010000000111111111111101101111101111011011111111011111111011111111111" +
        "00000011010010001010011000000000001000000000000110000010000000000010000100000001";

    private static double[][] Chromosomes() => new[] { LogRatios[..160], LogRatios[160..] };

    private static double[] Binary() => Markers.Select(c => c == '1' ? 1.0 : 0.0).ToArray();

    private static Cbs.Options Options(Cbs.SegmentPValueOptions? inference = null) =>
        new() { Seed = 25, PValues = inference ?? new Cbs.SegmentPValueOptions() };

    // lcl / ucl of DNAcopy are probe positions 100 * (global 1-based index).
    private static void AssertPoint(Cbs.Segment segment, int offset, double statistic, double pValue, int lcl, int ucl)
    {
        Assert.That(segment.ChangePoint, Is.Not.Null);
        var point = segment.ChangePoint!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(point.Statistic, Is.EqualTo(statistic).Within(1e-12 * statistic));
            Assert.That(point.PValue, Is.EqualTo(pValue).Within(1e-10 * pValue));
            Assert.That(100 * (offset + point.LowerIndex + 1), Is.EqualTo(lcl), "lcl");
            Assert.That(100 * (offset + point.UpperIndex + 1), Is.EqualTo(ucl), "ucl");
        });
    }

    [Test]
    public void PValuesAndLimits_LogRatios_MatchSegmentsP()
    {
        var result = Cbs.SegmentChromosomes(Chromosomes(), options: Options());

        Assert.That(result[0].Select(s => s.Count), Is.EqualTo(new[] { 60, 11, 7, 7, 75 }));
        Assert.That(result[1].Select(s => s.Count), Is.EqualTo(new[] { 31, 69 }));
        AssertPoint(result[0][0], 0, 9.4490312754026515, 1.8700303860788982e-19, 5800, 6000);
        AssertPoint(result[0][1], 0, 8.8289909986428121, 1.4636436756972412e-17, 7100, 7100);
        AssertPoint(result[0][2], 0, 2.9791921126669809, 2.0866746944071330e-02, 7800, 8300);
        AssertPoint(result[0][3], 0, 7.0744660555408698, 7.6169912537006114e-11, 8500, 8600);
        AssertPoint(result[1][0], 160, 9.3795449675195037, 4.6615242204560087e-19, 18900, 19400);
        Assert.That(result[0][4].ChangePoint, Is.Null);
        Assert.That(result[1][1].ChangePoint, Is.Null);
    }

    // segments.p(s, alpha=0.2, search.range=3, nperm=200)
    [Test]
    public void Limits_OtherAlphaSearchRangeAndPermutations_MatchSegmentsP()
    {
        var result = Cbs.SegmentChromosomes(Chromosomes(), options: Options(
            new Cbs.SegmentPValueOptions { Alpha = 0.2, SearchRange = 3, Permutations = 200 }));

        var limits = result.SelectMany((chromosome, c) => chromosome
            .Where(s => s.ChangePoint is not null)
            .Select(s => (100 * (160 * c + s.ChangePoint!.Value.LowerIndex + 1), 100 * (160 * c + s.ChangePoint.Value.UpperIndex + 1))));
        Assert.That(limits, Is.EqualTo(new[] { (5900, 6000), (7100, 7100), (7800, 8100), (8500, 8500), (19000, 19200) }));
    }

    [Test]
    public void BinaryData_SegmentsAndPValues_MatchDnaCopy()
    {
        var segments = Cbs.SegmentChromosomes(
            new[] { Binary() }, options: Options() with { DataType = Cbs.ProbeDataType.Binary })[0];

        Assert.That(segments.Select(s => s.Count), Is.EqualTo(new[] { 100, 60, 80 }));
        Assert.That(segments.Select(s => s.Mean), Is.EqualTo(new[] { 0.15, 0.8833, 0.1875 }).Within(5.0001e-5));
        AssertPoint(segments[0], 0, 13.013738663177902, 1.2405454666626699e-36, 9700, 10300);
        AssertPoint(segments[1], 0, 11.207398165656535, 3.7660117983691735e-27, 15600, 16500);
    }

    [Test]
    public void PValuesNotRequested_NoChangePointAndSameSegments()
    {
        var without = Cbs.SegmentChromosomes(Chromosomes(), options: new Cbs.Options { Seed = 25 });
        var with = Cbs.SegmentChromosomes(Chromosomes(), options: Options());

        Assert.That(without.SelectMany(c => c).Select(s => s.ChangePoint), Is.All.Null);
        Assert.That(with.SelectMany(c => c).Select(s => s with { ChangePoint = null }),
            Is.EqualTo(without.SelectMany(c => c)));
    }

    // DNAcopy stops with "NA/NaN/Inf in foreign function call" when neither adjacent segment varies.
    [Test]
    public void NoVariationWithinSegments_ReportsNaNAndTheChangePointItself()
    {
        var x = Enumerable.Repeat(0.0, 10).Concat(Enumerable.Repeat(1.0, 10)).ToArray();

        var point = Cbs.SegmentChromosomes(new[] { x }, options: Options())[0][0].ChangePoint!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(point.Statistic, Is.NaN);
            Assert.That(point.PValue, Is.NaN);
            Assert.That((point.LowerIndex, point.UpperIndex), Is.EqualTo((9, 9)));
        });
    }

    [Test]
    public void BinaryData_InvalidInput_Throws()
    {
        var binary = new Cbs.Options { DataType = Cbs.ProbeDataType.Binary };
        var x = new[] { new[] { 0.0, 1, 0, 1 } };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(new[] { new[] { 0.0, 0.5 } }, options: binary));
            Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(x, new[] { new[] { 1.0, 1, 1, 1 } }, binary));
            Assert.Throws<ArgumentException>(() => Cbs.SegmentChromosomes(x, options: binary with { SmoothOutliers = true }));
        });
    }

    [Test]
    public void PValueOptions_OutOfRange_Throws()
    {
        var x = new[] { new[] { 0.0, 1, 0, 1 } };
        foreach (var inference in new[]
        {
            new Cbs.SegmentPValueOptions { Alpha = 0 },
            new Cbs.SegmentPValueOptions { Alpha = 1 },
            new Cbs.SegmentPValueOptions { GridPoints = 0 },
            new Cbs.SegmentPValueOptions { Tolerance = 0 },
            new Cbs.SegmentPValueOptions { SearchRange = -1 },
            new Cbs.SegmentPValueOptions { Permutations = 0 },
        })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => Cbs.SegmentChromosomes(x, options: Options(inference)));
        }
    }
}
