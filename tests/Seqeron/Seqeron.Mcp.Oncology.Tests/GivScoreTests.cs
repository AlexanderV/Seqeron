// MCP-ONCO-001 - MCP tool `giv_score` (delegates to OncologyAnalyzer.CalculateGivScore(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S117 / D117 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md M6 / M7 / S1 / S2
// Source: Chen L. et al. (2017), Science 355:752-756, "DNA damage is a pervasive cause of sequencing errors" -
//   the global imbalance value GIV(X) is the ratio of the read-1 and read-2 counts of a substitution and its
//   reverse complement; an undamaged library gives 1; https://www.science.org/doi/10.1126/science.aai8690
// Source: Nature Methods (2017), "DNA variants or DNA damage?" - GIV above 1.5 marks a damaged library;
//   https://www.nature.com/articles/nmeth.4254
// Source: Ettwiller Damage-estimator (reference implementation); https://github.com/Ettwiller/Damage-estimator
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
public sealed class GivScoreTests
{
    #region giv_score

    // S117 - schema: both are read counts, so neither may be negative (a zero denominator is a documented
    // corner case, not an error).
    [Test]
    public void GivScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.GivScore(200, 100));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.GivScore(-1, 10));
            Assert.Catch<ArgumentException>(() => OncologyTools.GivScore(10, -1));
        });
    }

    // D117 - ONCO-ARTIFACT-001 M6 / M7: 200 read-1 against 100 read-2 observations give GIV = 2.0, above the
    // damaged-library threshold of 1.5 (Nature Methods 2017); a balanced library gives exactly 1.0
    // (Chen et al. 2017), and the inverse imbalance gives 0.5.
    [Test]
    public void GivScore_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.GivScore(200, 100).Score, Is.EqualTo(2.0).Within(1e-12),
                "ONCO-ARTIFACT-001 M6: GIV = 200/100 = 2.0 > 1.5 => damaged library (Chen et al. 2017)");
            Assert.That(OncologyTools.GivScore(100, 100).Score, Is.EqualTo(1.0).Within(1e-12),
                "ONCO-ARTIFACT-001 M7: a balanced read-1 / read-2 count is GIV = 1 (undamaged library)");
            Assert.That(OncologyTools.GivScore(100, 200).Score, Is.EqualTo(0.5).Within(1e-12),
                "ONCO-ARTIFACT-001: GIV is the plain ratio, so the inverse imbalance is 0.5");
        });
    }

    // D117 / ONCO-ARTIFACT-001 S1 and S2 (documented corner cases): read-2 without a single observation
    // makes the ratio undefined - the library's sentinel is positive infinity (maximal imbalance), which JSON
    // cannot carry, so the tool reports it as null (INV-7). Both counts at zero carry no imbalance at all and
    // are reported as 1.
    [Test]
    public void GivScore_Binding_ZeroDenominatorCornerCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.GivScore(50, 0).Score, Is.Null,
                "ONCO-ARTIFACT-001 S1: an undefined GIV ratio (no read-2 observation) reaches the model as null, " +
                "never as Infinity text (INV-7; MCP has no non-finite JSON number)");
            Assert.That(OncologyTools.GivScore(0, 0).Score, Is.EqualTo(1.0).Within(1e-12),
                "ONCO-ARTIFACT-001 S2: no observation on either read carries no imbalance => GIV = 1");
        });
    }

    #endregion
}
