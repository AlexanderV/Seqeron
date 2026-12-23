// MCP-ONCO-001 - MCP tool `vaf_confidence_interval` (delegates to OncologyAnalyzer.CalculateVAFConfidenceInterval(int, int, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S186 / D186 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-VAF-001 - docs/Evidence/ONCO-VAF-001-Evidence.md, tests/TestSpecs/ONCO-VAF-001.md M8-M12, M17
// Source: Wilson (1927), J. Am. Stat. Assoc. 22(158):209-212, "Probable Inference, the Law of Succession, and
//   Statistical Inference" - the score interval of a binomial proportion; https://doi.org/10.2307/2276774
// Source: Brown, Cai & DasGupta (2001), Statist. Sci. 16(2):101-133 (the Wilson interval does not overshoot
//   [0, 1]); https://doi.org/10.1214/ss/1009213286
// The expected bounds are the ONCO-VAF-001 oracle printed by scipy 1.18.1
// `binomtest(k, n).proportion_ci(confidence, method="wilson")`, not a run of this library.
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class VafConfidenceIntervalTests
{
    #region vaf_confidence_interval

    // S186 - schema: the read counts are non-negative, the alt count may not exceed the depth, a depth of
    // zero has no interval, and the confidence level is strictly inside (0, 1).
    [Test]
    public void VafConfidenceInterval_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.VafConfidenceInterval(25, 100));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(-1, 100));
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(101, 100));
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(0, 0),
                "an interval is undefined with zero trials");
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(25, 100, confidence: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(25, 100, confidence: 1.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.VafConfidenceInterval(25, 100, confidence: double.NaN));
        });
    }

    // D186 - ONCO-VAF-001 M8: the Wilson score interval of 25 of 100 reads at the default 95 % confidence is
    // [0.17545211362287677, 0.3430446354806161] around the point estimate 0.25 (scipy
    // binomtest(25, 100).proportion_ci(0.95, method="wilson"), z = 1.959963984540054).
    [Test]
    public void VafConfidenceInterval_Binding_InvokesSuccessfully()
    {
        var interval = OncologyTools.VafConfidenceInterval(25, 100);

        Assert.Multiple(() =>
        {
            Assert.That(interval.Vaf, Is.EqualTo(0.25).Within(1e-10),
                "ONCO-VAF-001 M8: the point estimate is the plain allele fraction 25/100");
            Assert.That(interval.Lower, Is.EqualTo(0.17545211362287677).Within(1e-9),
                "ONCO-VAF-001 M8: Wilson lower bound for p = 0.25, n = 100 (scipy oracle)");
            Assert.That(interval.Upper, Is.EqualTo(0.3430446354806161).Within(1e-9),
                "ONCO-VAF-001 M8: Wilson upper bound for p = 0.25, n = 100 (scipy oracle)");
            Assert.That(interval.Confidence, Is.EqualTo(0.95).Within(1e-10),
                "ONCO-VAF-001 M8: the documented default confidence level is 0.95");
        });
    }

    // D186 / ONCO-VAF-001 M11, M12 and M17: the Wilson interval never overshoots [0, 1] - at p = 0 the lower
    // bound is exactly 0 (upper 0.27753279986288926 for n = 10) and at p = 1 the upper bound is exactly 1
    // (lower 0.7224672001371109 for n = 10); a 99 % level widens 25/100 to
    // [0.1564298205184967, 0.37468052333941476] (scipy oracle).
    [Test]
    public void VafConfidenceInterval_Binding_BoundaryProportionsAndOtherLevels()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.VafConfidenceInterval(0, 10).Lower, Is.Zero,
                "ONCO-VAF-001 M11: the Wilson lower bound at p = 0 is exactly 0 (Brown et al. 2001: no overshoot)");
            Assert.That(OncologyTools.VafConfidenceInterval(0, 10).Upper, Is.EqualTo(0.27753279986288926).Within(1e-9),
                "ONCO-VAF-001 M11: Wilson upper bound for p = 0, n = 10 (scipy oracle)");
            Assert.That(OncologyTools.VafConfidenceInterval(10, 10).Upper, Is.EqualTo(1.0),
                "ONCO-VAF-001 M12: the Wilson upper bound at p = 1 is exactly 1 (no overshoot)");
            Assert.That(OncologyTools.VafConfidenceInterval(10, 10).Lower, Is.EqualTo(0.7224672001371109).Within(1e-9),
                "ONCO-VAF-001 M12: Wilson lower bound for p = 1, n = 10 (scipy oracle)");
            Assert.That(OncologyTools.VafConfidenceInterval(25, 100, confidence: 0.99).Lower,
                Is.EqualTo(0.1564298205184967).Within(1e-12),
                "ONCO-VAF-001 M17: Wilson lower bound of 25/100 at 99 % (scipy oracle)");
            Assert.That(OncologyTools.VafConfidenceInterval(25, 100, confidence: 0.99).Upper,
                Is.EqualTo(0.37468052333941476).Within(1e-12),
                "ONCO-VAF-001 M17: Wilson upper bound of 25/100 at 99 % (scipy oracle)");
        });
    }

    #endregion
}
