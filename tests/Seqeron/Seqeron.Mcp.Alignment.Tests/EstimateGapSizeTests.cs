using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>estimate_gap_size</c> (GapEst ML) and <c>bundle_mate_edges</c> (Huson et al. 2002 §2.2). Oracle:
/// tools/review/oracles/B10/gap_estimator_oracle.py.
/// </summary>
[TestFixture]
public class EstimateGapSizeTests
{
    [Test]
    public void EstimateGapSize_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateGapSize(500, 50, 100, 1000, 1000, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateGapSize(500, 50, 100, 1000, 1000, Array.Empty<double>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateGapSize(500, 0, 100, 1000, 1000, new[] { 300.0 }));
    }

    [Test]
    public void EstimateGapSize_Binding_DelegatesToGapEstMl()
    {
        // Oracle row (seed 1): mu 200, sigma 30, r 100, contigs 1917 / 3688, mean(o) 284.89 -> BESST -72.797, exact root -72.789.
        var r = AlignmentTools.EstimateGapSize(200, 30, 100, 1917, 3688, new[] { 284.89 - 5, 284.89 + 5 });

        Assert.That(r.UsedMaximumLikelihood, Is.True);
        Assert.That(r.Observations, Is.EqualTo(2));
        Assert.That(r.NaiveGap, Is.EqualTo(200 - 284.89).Within(1e-9));
        Assert.That(r.Gap, Is.EqualTo(-72.789086).Within(1e-3));
        // BESST stddev_given_d at the estimate (besst_estimators_oracle.py: quad 27.57955516385, literal transcription 27.57955516386)
        Assert.That(r.StdDevGivenGap, Is.EqualTo(27.5795551638).Within(1e-4));
    }

    [Test]
    public void EstimateGapSize_NaiveFallback_HasNoStdDev()
    {
        var r = AlignmentTools.EstimateGapSize(300, 100, 50, 150, 5000, new[] { 250.0 });
        Assert.That(r.UsedMaximumLikelihood, Is.False);
        Assert.That(r.StdDevGivenGap, Is.Null);
    }

    [Test]
    public void BundleMateEdges_Binding_DelegatesToHusonBundling()
    {
        var r = AlignmentTools.BundleMateEdges(new[]
        {
            new MateEdgeDto(100, 10), new MateEdgeDto(105, 10), new MateEdgeDto(200, 10), new MateEdgeDto(98, 20, 2),
        });

        Assert.That(r.Bundles, Has.Length.EqualTo(2));
        Assert.That(r.Bundles[0].Length, Is.EqualTo(102.0).Within(1e-9));
        Assert.That(r.Bundles[0].Weight, Is.EqualTo(4));
        Assert.That(r.Bundles[1], Is.EqualTo(new MateEdgeDto(200, 10, 1)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BundleMateEdges(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BundleMateEdges(new[] { new MateEdgeDto(1, 0) }));
    }

    [Test]
    public void EstimateGapSize_LogNormal_DelegatesToBesstLogNormalEstimator()
    {
        // R2-WP8. Oracle (besst_lognormal_oracle.py, literal transcription of mathstats log_normal_param_est.GapEstimator): mu = ln 1000, sigma 0.2,
        // r 100, contigs 1e5, observations 700..900 step 50 -> NR 238.72506404986152, linear 229.69511117447522.
        var obs = new[] { 700.0, 750, 800, 850, 900 };
        var nr = AlignmentTools.EstimateGapSize(1, 1, 100, 100_000, 100_000, obs, Math.Log(1000), 0.2);
        var lin = AlignmentTools.EstimateGapSize(1, 1, 100, 100_000, 100_000, obs, Math.Log(1000), 0.2, "linear");
        Assert.That(nr.Gap, Is.EqualTo(238.72506404986152).Within(1e-4));
        Assert.That(lin.Gap, Is.EqualTo(229.69511117447522).Within(1e-4));
        Assert.That(nr.NaiveGap, Is.EqualTo(Math.Exp(Math.Log(1000) + 0.02) - 800).Within(1e-9));
        Assert.That(nr.StdDevGivenGap, Is.Null);
        Assert.That(nr.UsedMaximumLikelihood, Is.True);
    }

    [Test]
    public void EstimateGapSize_LogNormal_InvalidArguments_Throw()
    {
        var obs = new[] { 800.0 };
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateGapSize(500, 50, 100, 1000, 1000, obs, 6.9, null));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateGapSize(500, 50, 100, 1000, 1000, obs, 6.9, 0.2, "bisection"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateGapSize(500, 50, 100, 1000, 1000, obs, 6.9, 0));
    }
}
