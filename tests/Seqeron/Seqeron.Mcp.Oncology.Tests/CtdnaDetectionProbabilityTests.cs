// MCP-ONCO-001 - MCP tool `ctdna_detection_probability` (delegates to OncologyAnalyzer.CtDnaDetectionProbability(int, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S058 / D058 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md
// Source: Newman et al. (2014), CAPP-Seq, Nat Med 20(5):548-554 and US Patent 11,085,084 B2 (Poisson detection model) - the probability of sampling at least one mutant molecule is p = 1 - exp(-n * d * k) for n genome equivalents, mutant fraction d and k reporters; https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/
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
public sealed class CtdnaDetectionProbabilityTests
{
    #region ctdna_detection_probability

    // S058 - schema: genome equivalents and reporter count are non-negative, the mutant allele fraction
    // is a fraction in [0, 1].
    [Test]
    public void CtdnaDetectionProbability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CtdnaDetectionProbability(15000, 0.001));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.CtdnaDetectionProbability(-1, 0.001));
            Assert.Catch<ArgumentException>(() => OncologyTools.CtdnaDetectionProbability(15000, 1.5));
            Assert.Catch<ArgumentException>(() => OncologyTools.CtdnaDetectionProbability(15000, 0.001, reporterCount: 0));
        });
    }

    // D058 - ONCO-CTDNA-001 M1-M3: p = 1 - exp(-n * d * k).
    //   (15000, 0.001, 1) -> lambda 15   -> 0.99999969409...
    //   (1000, 0.001, 1)  -> lambda 1    -> 1 - 1/e = 0.6321205588...
    //   (1000, 0.001, 10) -> lambda 10   -> 0.9999546...
    [Test]
    public void CtdnaDetectionProbability_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CtdnaDetectionProbability(15000, 0.001, 1).DetectionProbability,
                Is.EqualTo(1.0 - Math.Exp(-15.0)).Within(1e-12),
                "ONCO-CTDNA-001 M1: 1 - e^-15 = 0.99999969409 (CAPP-Seq Poisson model)");
            Assert.That(OncologyTools.CtdnaDetectionProbability(1000, 0.001, 1).DetectionProbability,
                Is.EqualTo(0.6321205588285577).Within(1e-12),
                "ONCO-CTDNA-001 M2: 1 - e^-1 = 0.6321205588");
            Assert.That(OncologyTools.CtdnaDetectionProbability(1000, 0.001, 10).DetectionProbability,
                Is.EqualTo(1.0 - Math.Exp(-10.0)).Within(1e-12),
                "ONCO-CTDNA-001 M3: ten reporters give lambda 10 -> 0.9999546");
        });
    }

    #endregion
}
