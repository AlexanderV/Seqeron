// MCP-ONCO-001 - MCP tool `detect_hrd_from_components` (delegates to OncologyAnalyzer.DetectHRD(HrdComponents); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S072 / D072 (M17 schema+binding, M18 delegation)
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
public sealed class DetectHrdFromComponentsTests
{
    #region detect_hrd_from_components

    // S072 - schema: the component record is required and its counts are non-negative.
    [Test]
    public void DetectHrdFromComponents_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectHrdFromComponents(new HrdComponentsItem(5, 4, 3)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectHrdFromComponents(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectHrdFromComponents(new HrdComponentsItem(-1, 4, 3)));
        });
    }

    // D072 - ONCO-HRD-001 M2: LOH 5 + TAI 4 + LST 3 = 12, not high; and ONCO-HRD-001 M8 (end-to-end high):
    // 20 + 15 + 12 = 47 is HRD-high with the components preserved in the result.
    [Test]
    public void DetectHrdFromComponents_Binding_InvokesSuccessfully()
    {
        var low = OncologyTools.DetectHrdFromComponents(new HrdComponentsItem(5, 4, 3));
        var high = OncologyTools.DetectHrdFromComponents(new HrdComponentsItem(20, 15, 12));

        Assert.Multiple(() =>
        {
            Assert.That(low.Score, Is.EqualTo(12), "ONCO-HRD-001 M2: 5 + 4 + 3 = 12 (Telli et al. 2016)");
            Assert.That(low.Status, Is.EqualTo("HrdNegative"), "ONCO-HRD-001 M2: 12 is below the cut-off 42");
            Assert.That(high.Score, Is.EqualTo(47), "ONCO-HRD-001 M8: 20 + 15 + 12 = 47");
            Assert.That(high.Status, Is.EqualTo("HrdHigh"), "ONCO-HRD-001 M8: 47 is above the cut-off 42");
            Assert.That((high.Components.Loh, high.Components.Tai, high.Components.Lst), Is.EqualTo((20, 15, 12)),
                "ONCO-HRD-001 M8: the components are carried through unchanged");
        });
    }

    #endregion
}
