// MCP-ONCO-001 - MCP tool `classify_msi_status` (delegates to OncologyAnalyzer.ClassifyMSIStatus(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S046 / D046 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MSI-001 - docs/Evidence/ONCO-MSI-001-Evidence.md, tests/TestSpecs/ONCO-MSI-001.md
// Source: niu-lab/msisensor2 README (reference implementation, opened in Evidence S7) - "the msi score (number of msi sites / all valid sites) ... The recommended msi score cutoff value is 20% (msi high: msi score >= 20%)"; https://raw.githubusercontent.com/niu-lab/msisensor2/master/README.md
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
public sealed class ClassifyMsiStatusTests
{
    #region classify_msi_status

    // S046 - schema: the score is a fraction in [0, 1].
    [Test]
    public void ClassifyMsiStatus_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyMsiStatus(0.20));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyMsiStatus(-0.01));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyMsiStatus(1.01));
        });
    }

    // D046 - ONCO-MSI-001 cut-off row: msisensor2 "msi high: msi score >= 20%" (inclusive), so 0.20 is
    // MSI-High and 0.16 is not.
    [Test]
    public void ClassifyMsiStatus_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyMsiStatus(0.20).Status, Is.EqualTo("MSI_High"),
                "ONCO-MSI-001: msisensor2 README cut-off is inclusive (msi score >= 20%)");
            Assert.That(OncologyTools.ClassifyMsiStatus(0.16).Status, Is.Not.EqualTo("MSI_High"),
                "ONCO-MSI-001 Evidence dataset D2: 0.16 < 0.20 is not MSI-high");
        });
    }

    #endregion
}
