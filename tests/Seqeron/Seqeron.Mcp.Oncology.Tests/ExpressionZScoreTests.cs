// MCP-ONCO-001 - MCP tool `expression_z_score` (delegates to OncologyAnalyzer.CalculateExpressionZScore(double, IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S097 / D097 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-EXPR-001 - docs/Evidence/ONCO-EXPR-001-Evidence.md, tests/TestSpecs/ONCO-EXPR-001.md
// Source: cBioPortal mRNA z-score normalization specification and cbioportal-core NormalizeExpressionLevels.java - z = (value - mean of the reference cohort) / sample standard deviation (n-1 denominator); https://docs.cbioportal.org/z-score-normalization-script/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ExpressionZScoreTests
{
    #region expression_z_score

    // S097 - schema: the reference cohort is required, needs at least two values for a sample standard
    // deviation, and must have a standard deviation above 0 - a constant cohort has no scale to divide by,
    // which the backing unit rejects as invalid input rather than reporting a value (ONCO-EXPR-001 section
    // 1.3: "Zero-SD (constant) reference cohort -> no defined z-score (NA in the reference impl)";
    // cBioPortal NormalizeExpressionLevels.java).
    [Test]
    public void ExpressionZScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ExpressionZScore(10.0, new[] { 2.0, 2.0, 4.0, 6.0, 6.0 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ExpressionZScore(10.0, null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpressionZScore(10.0, new[] { 4.0 }),
                "a sample standard deviation needs at least two observations (n-1 denominator)");
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpressionZScore(4.0, new[] { 4.0, 4.0 }),
                "ONCO-EXPR-001: a zero-variance cohort has no defined z-score and is rejected");
        });
    }

    // D097 - ONCO-EXPR-001 M1-M4: the cohort {2,2,4,6,6} has mean 4 and sample standard deviation
    // sqrt(16/4) = 2 (n-1 denominator, cBioPortal specification), so z(10) = 3.0, z(4) = 0.0 and
    // z(-1) = -2.5.
    [Test]
    public void ExpressionZScore_Binding_InvokesSuccessfully()
    {
        var cohort = new[] { 2.0, 2.0, 4.0, 6.0, 6.0 };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ExpressionZScore(10.0, cohort).ZScore, Is.EqualTo(3.0).Within(1e-10),
                "ONCO-EXPR-001 M1: (10 - 4) / 2 = 3.0 (cBioPortal z-score, sample SD)");
            Assert.That(OncologyTools.ExpressionZScore(4.0, cohort).ZScore, Is.EqualTo(0.0).Within(1e-10),
                "ONCO-EXPR-001 M2: a value at the cohort mean has z 0");
            Assert.That(OncologyTools.ExpressionZScore(-1.0, cohort).ZScore, Is.EqualTo(-2.5).Within(1e-10),
                "ONCO-EXPR-001 M3: (-1 - 4) / 2 = -2.5");
        });
    }

    #endregion
}
