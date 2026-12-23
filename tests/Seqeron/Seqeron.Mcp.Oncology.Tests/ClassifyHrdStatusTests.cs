// MCP-ONCO-001 - MCP tool `classify_hrd_status` (delegates to OncologyAnalyzer.ClassifyHRDStatus(int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S044 / D044 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HRD-001 - docs/Evidence/ONCO-HRD-001-Evidence.md, tests/TestSpecs/ONCO-HRD-001.md
// Source: Telli et al. (2016), Clin Cancer Res 22(15):3764-3773 - HRD score is the unweighted sum LOH + TAI + LST, high at the published cut-off of 42; https://pubmed.ncbi.nlm.nih.gov/26957554/ (the >42 vs >=42 inequality is unresolved between sources, Evidence OQ-3, so these tests stay far from 42)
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
public sealed class ClassifyHrdStatusTests
{
    #region classify_hrd_status

    // S044 - schema: a negative HRD score is out of range.
    [Test]
    public void ClassifyHrdStatus_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyHrdStatus(47));
        Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyHrdStatus(-1));
    }

    // D044 - ONCO-HRD-001 M3/M4: 47 is HRD-high and 12 is HRD-negative. The published cut-off is 42; the
    // >42 / >=42 inequality is unresolved between sources (Evidence OQ-3), so both values stay far from it.
    [Test]
    public void ClassifyHrdStatus_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyHrdStatus(47).Status, Is.EqualTo("HrdHigh"),
                "ONCO-HRD-001 M3: 47 is above the Telli 2016 cut-off of 42");
            Assert.That(OncologyTools.ClassifyHrdStatus(12).Status, Is.EqualTo("HrdNegative"),
                "ONCO-HRD-001 M4: 12 is well below the Telli 2016 cut-off of 42");
        });
    }

    #endregion
}
