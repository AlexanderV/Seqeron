// MCP-ONCO-001 - MCP tool `classify_tmb` (delegates to OncologyAnalyzer.ClassifyTMB(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S049 / D049 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: FDA approval of pembrolizumab for TMB-H solid tumours - TMB-high is defined as >= 10 mutations/megabase (re-checked via WebSearch snippet, Evidence S7; Marcus et al. 2021, Clin Cancer Res 27(17):4685, https://doi.org/10.1158/1078-0432.CCR-21-0327)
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
public sealed class ClassifyTmbTests
{
    #region classify_tmb

    // S049 - schema: any finite TMB is classifiable; a negative TMB is not a mutation rate.
    [Test]
    public void ClassifyTmb_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyTmb(10.0));
        Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyTmb(-0.1),
            "a negative mutation rate is out of range");
    }

    // D049 - ONCO-TMB-001 boundary row: FDA TMB-H is ">= 10 mutations/megabase", so 10.0 is already High
    // and 9.9 is Low. Enumerations cross the MCP boundary as strings (Evidence D-3).
    [Test]
    public void ClassifyTmb_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyTmb(9.9).Status, Is.EqualTo("Low"),
                "ONCO-TMB-001: 9.9 < 10 mut/Mb is below the FDA TMB-H threshold");
            Assert.That(OncologyTools.ClassifyTmb(10.0).Status, Is.EqualTo("High"),
                "ONCO-TMB-001: FDA TMB-H is defined as >= 10 mutations/megabase (inclusive)");
            Assert.That(OncologyTools.ClassifyTmb(15.0).Status, Is.EqualTo("High"),
                "ONCO-TMB-001: 15 mut/Mb is TMB-high");
            Assert.That(OncologyTools.ClassifyTmb(0.0).Status, Is.EqualTo("Low"),
                "ONCO-TMB-001: 0 mut/Mb is TMB-low");
        });
    }

    #endregion
}
