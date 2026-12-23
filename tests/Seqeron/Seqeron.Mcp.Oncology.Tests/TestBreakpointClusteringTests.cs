// MCP-ONCO-001 - MCP tool `test_breakpoint_clustering` (delegates to OncologyAnalyzer.TestBreakpointClustering(IReadOnlyList<long>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 37)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S183 / D183 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SV-001 - docs/Evidence/ONCO-SV-001-Evidence.md, tests/TestSpecs/ONCO-SV-001.md M9, M10, S3
// Source: Korbel JO & Campbell PJ (2013), Cell 152(6):1226-1236, criterion A for chromothripsis - the
//   inter-breakpoint distances of a randomly distributed set are exponential, whose coefficient of variation
//   is 1, so breakpoint clustering shows as over-dispersed spacing (CV > 1);
//   https://doi.org/10.1016/j.cell.2013.02.023
// The coefficients of variation below are written out from that definition (population standard deviation of
// the inter-breakpoint gaps divided by their mean), with the arithmetic in the comments - not read off this
// library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class TestBreakpointClusteringTests
{
    #region test_breakpoint_clustering

    // S183 - schema: the position list is required and needs at least three breakpoints (two gaps) for a
    // coefficient of variation to exist; positions are non-negative.
    [Test]
    public void TestBreakpointClustering_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.TestBreakpointClustering([100, 200, 300, 400, 500]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.TestBreakpointClustering(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.TestBreakpointClustering([100, 200]),
                "ONCO-SV-001: fewer than two gaps have no coefficient of variation");
            Assert.Throws<ArgumentException>(() => OncologyTools.TestBreakpointClustering([-1, 100, 200]),
                "a genomic position is non-negative");
        });
    }

    // D183 - ONCO-SV-001 M9 (Korbel & Campbell 2013, criterion A): regularly spaced breakpoints have equal
    // gaps, hence zero variance and a coefficient of variation of 0, which is below the exponential null's
    // CV of 1 - not clustered.
    [Test]
    public void TestBreakpointClustering_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.TestBreakpointClustering([100, 200, 300, 400, 500]);

        Assert.Multiple(() =>
        {
            Assert.That(result.CoefficientOfVariation, Is.EqualTo(0.0).Within(1e-10),
                "ONCO-SV-001 M9: equal gaps have zero variance, so CV = 0");
            Assert.That(result.IsClustered, Is.False,
                "ONCO-SV-001 M9: CV = 0 < 1, the exponential null of random spacing " +
                "(Korbel & Campbell 2013, criterion A)");
        });
    }

    // D183 / ONCO-SV-001 M10: a tight cluster plus a distant outlier gives gaps {1, 1, 1, 997}, mean 250,
    // population variance ((1 - 250)^2 * 3 + (997 - 250)^2)/4 = 744012/4 = 186003, so
    // CV = sqrt(186003)/250 = 1.7251226043386019 > 1 - clustered.
    [Test]
    public void TestBreakpointClustering_Binding_OverDispersedGapsAreClustered()
    {
        var result = OncologyTools.TestBreakpointClustering([0, 1, 2, 3, 1000]);

        Assert.Multiple(() =>
        {
            Assert.That(result.MeanGap, Is.EqualTo(250.0).Within(1e-10),
                "ONCO-SV-001 M10: the gaps {1, 1, 1, 997} have mean 1000/4 = 250");
            Assert.That(result.CoefficientOfVariation, Is.EqualTo(Math.Sqrt(186003.0) / 250.0).Within(1e-10),
                "ONCO-SV-001 M10: sqrt(186003)/250 = 1.7251226043386019 (population sd / mean of the gaps)");
            Assert.That(result.IsClustered, Is.True,
                "ONCO-SV-001 M10: CV > 1 is over-dispersed, the clustering signal of " +
                "Korbel & Campbell (2013) criterion A");
        });
    }

    // D183 / ONCO-SV-001 S3: an exact small case - positions 0, 1, 4 give gaps {1, 3}, mean 2, population
    // variance ((1 - 2)^2 + (3 - 2)^2)/2 = 1, sd 1, so CV = 0.5.
    [Test]
    public void TestBreakpointClustering_Binding_ExactCoefficientOfVariationOnKnownGaps()
    {
        var result = OncologyTools.TestBreakpointClustering([0, 1, 4]);

        Assert.Multiple(() =>
        {
            Assert.That(result.MeanGap, Is.EqualTo(2.0).Within(1e-10),
                "ONCO-SV-001 S3: the gaps {1, 3} have mean 2");
            Assert.That(result.CoefficientOfVariation, Is.EqualTo(0.5).Within(1e-10),
                "ONCO-SV-001 S3: sd 1 over mean 2 gives CV = 0.5 (population sd, divisor n)");
            Assert.That(result.IsClustered, Is.False,
                "ONCO-SV-001 S3: CV = 0.5 < 1 (Korbel & Campbell 2013)");
        });
    }

    #endregion
}
