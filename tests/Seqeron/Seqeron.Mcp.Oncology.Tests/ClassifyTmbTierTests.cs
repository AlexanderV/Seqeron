// MCP-ONCO-001 - MCP tool `classify_tmb_tier` (delegates to OncologyAnalyzer.ClassifyTmbTier(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S050 / D050 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: ONCO-TMB-001 Evidence addendum 2026-12-23 - Goodman et al. 2017 / FoundationOne CDx TMB bands: low 1-5, intermediate 6-19, high >= 20 mutations/Mb (https://doi.org/10.1158/1535-7163.MCT-17-0386)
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
public sealed class ClassifyTmbTierTests
{
    #region classify_tmb_tier

    // S050 - schema: a negative mutation rate is out of range.
    [Test]
    public void ClassifyTmbTier_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyTmbTier(12.0));
        Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyTmbTier(-1.0));
    }

    // D050 - ONCO-TMB-001 Evidence addendum: the three FoundationOne / Goodman 2017 bands.
    [Test]
    public void ClassifyTmbTier_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyTmbTier(3.0).Tier, Is.EqualTo("Low"),
                "ONCO-TMB-001 addendum: 1-5 mut/Mb is the low band (Goodman 2017 / FoundationOne)");
            Assert.That(OncologyTools.ClassifyTmbTier(12.0).Tier, Is.EqualTo("Intermediate"),
                "ONCO-TMB-001 addendum: 6-19 mut/Mb is the intermediate band");
            Assert.That(OncologyTools.ClassifyTmbTier(25.0).Tier, Is.EqualTo("High"),
                "ONCO-TMB-001 addendum: >= 20 mut/Mb is the high band");
        });
    }

    #endregion
}
