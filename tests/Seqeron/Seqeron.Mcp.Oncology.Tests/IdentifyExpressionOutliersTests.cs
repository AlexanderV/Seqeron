// MCP-ONCO-001 - MCP tool `identify_expression_outliers` (delegates to OncologyAnalyzer.IdentifyOutlierGenes(IReadOnlyDictionary<string, double>, IReadOnlyDictionary<string, IReadOnlyList<double>>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S131 / D131 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-EXPR-001 - docs/Evidence/ONCO-EXPR-001-Evidence.md, tests/TestSpecs/ONCO-EXPR-001.md
// Source: cBioPortal mRNA z-score normalization specification and cbioportal-core NormalizeExpressionLevels.java - z = (value - mean of the reference cohort) / sample standard deviation (n-1 denominator); https://docs.cbioportal.org/z-score-normalization-script/
// Source: cBioPortal FAQ - the default outlier threshold is +/- 2 z-scores; https://docs.cbioportal.org/user-guide/faq/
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
public sealed class IdentifyExpressionOutliersTests
{
    #region identify_expression_outliers

    // S131 - schema: both maps are required and the threshold must be positive.
    [Test]
    public void IdentifyExpressionOutliers_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyExpressionOutliers(Sample(), Cohorts()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyExpressionOutliers(null!, Cohorts()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyExpressionOutliers(Sample(), null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.IdentifyExpressionOutliers(
                Sample(), Cohorts(), threshold: 0.0));
        });
    }

    // D131 - ONCO-EXPR-001 TestSpec M5: a gene whose z-score is 3.0 against a reference cohort is an
    // over-expression outlier at the cBioPortal default threshold of 2.
    [Test]
    public void IdentifyExpressionOutliers_Binding_InvokesSuccessfully()
    {
        var outliers = OncologyTools.IdentifyExpressionOutliers(Sample(), Cohorts(), threshold: 2.0).Outliers;

        Assert.Multiple(() =>
        {
            Assert.That(outliers, Has.Count.EqualTo(1),
                "ONCO-EXPR-001 M5: only the gene beyond +/- 2 z is reported");
            Assert.That(outliers[0].Gene, Is.EqualTo("MYC"));
            Assert.That(outliers[0].ZScore, Is.EqualTo(3.0).Within(1e-10),
                "ONCO-EXPR-001 M1: (10 - 4) / 2 = 3.0 (cohort {2,2,4,6,6})");
            Assert.That(outliers[0].Direction, Is.EqualTo("Over"),
                "ONCO-EXPR-001 M5: a positive z beyond the threshold is over-expression");
        });
    }

    private static Dictionary<string, double> Sample() => new() { ["MYC"] = 10.0, ["TP53"] = 4.0 };

    private static Dictionary<string, double[]> Cohorts() => new()
    {
        ["MYC"] = [2.0, 2.0, 4.0, 6.0, 6.0],
        ["TP53"] = [2.0, 2.0, 4.0, 6.0, 6.0],
    };

    #endregion
}
