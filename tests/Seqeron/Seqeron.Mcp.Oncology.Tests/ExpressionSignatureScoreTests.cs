// MCP-ONCO-001 - MCP tool `expression_signature_score` (delegates to OncologyAnalyzer.CalculateSignatureScore(IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S096 / D096 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-EXPR-001 - docs/Evidence/ONCO-EXPR-001-Evidence.md, tests/TestSpecs/ONCO-EXPR-001.md M9 / M10 (INV-05, INV-06)
// Source: Lee et al. (2008), PLoS Comput Biol 4(11):e1000217, "Inferring Pathway Activity toward Precise
//   Disease Classification" - the combined z-score of a k-gene signature is a = (sum of the member z-scores)
//   / sqrt(k); https://doi.org/10.1371/journal.pcbi.1000217
// Source: GSVA (Bioconductor) `zscore` method, which attributes exactly this sum/sqrt(k) combination to
//   Lee et al. (2008) (corroboration recorded as source 5 of ONCO-EXPR-001).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ExpressionSignatureScoreTests
{
    #region expression_signature_score

    // S096 - schema: the member z-scores are required and a signature needs at least one member (k = 0 has
    // no combined z-score); every member must be a finite number.
    [Test]
    public void ExpressionSignatureScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ExpressionSignatureScore([3.0, 1.0, -1.0, 1.0]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ExpressionSignatureScore(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ExpressionSignatureScore([]),
                "an empty signature (k = 0) has no defined combined z-score");
            Assert.Throws<ArgumentException>(() => OncologyTools.ExpressionSignatureScore([1.0, double.NaN]));
        });
    }

    // D096 - ONCO-EXPR-001 M9 / M10: z = {3, 1, -1, 1} over k = 4 genes gives a = 4 / sqrt(4) = 2.0, and a
    // single-gene signature returns that gene's z-score unchanged (Lee et al. 2008).
    [Test]
    public void ExpressionSignatureScore_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ExpressionSignatureScore([3.0, 1.0, -1.0, 1.0]).Score,
                Is.EqualTo(2.0).Within(1e-10),
                "ONCO-EXPR-001 M9: a = (sum z)/sqrt(k) = 4/sqrt(4) = 2.0 (Lee et al. 2008)");
            Assert.That(OncologyTools.ExpressionSignatureScore([2.5]).Score,
                Is.EqualTo(2.5).Within(1e-10),
                "ONCO-EXPR-001 M10 (INV-06): a = z/sqrt(1) = z for a single-gene signature (Lee et al. 2008)");
        });
    }

    // D096 / ONCO-EXPR-001 INV-05: k equal member z-scores c give a = c * sqrt(k) - the denominator is
    // sqrt(k), not k, so a coherent signature grows with its size (Lee et al. 2008).
    [Test]
    public void ExpressionSignatureScore_Binding_EqualMembersScaleWithSqrtK()
    {
        Assert.That(OncologyTools.ExpressionSignatureScore([1.5, 1.5, 1.5, 1.5]).Score,
            Is.EqualTo(3.0).Within(1e-10),
            "ONCO-EXPR-001 INV-05: (4*1.5)/sqrt(4) = 1.5*2 = 3.0 - the sqrt(k) denominator (Lee et al. 2008)");
    }

    #endregion
}
