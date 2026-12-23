// MCP-ONCO-001 - MCP tool `classify_bethesda_panel` (delegates to OncologyAnalyzer.ClassifyBethesdaPanel(int, int, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S037 / D037 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MSI-001 - docs/Evidence/ONCO-MSI-001-Evidence.md, tests/TestSpecs/ONCO-MSI-001.md
// Source: Boland et al. (1998), NCI Workshop on microsatellite instability, Cancer Res 58:5248-5257 - Bethesda five-marker panel: >= 2/5 unstable = MSI-H, 1/5 = MSI-L, 0/5 = MSS; https://pubmed.ncbi.nlm.nih.gov/9823339/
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
public sealed class ClassifyBethesdaPanelTests
{
    #region classify_bethesda_panel

    // S037 - schema: counts are non-negative, the unstable count may not exceed the total, and a panel of
    // zero markers cannot be classified.
    [Test]
    public void ClassifyBethesdaPanel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyBethesdaPanel(2, 5));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyBethesdaPanel(6, 5));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyBethesdaPanel(-1, 5));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyBethesdaPanel(0, 0));
        });
    }

    // D037 - ONCO-MSI-001 (Boland et al. 1998): on the five-marker Bethesda panel 2/5 unstable is MSI-H,
    // 1/5 is MSI-L and 0/5 is MSS.
    [Test]
    public void ClassifyBethesdaPanel_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyBethesdaPanel(1, 5).Status, Is.EqualTo("MSI_Low"),
                "ONCO-MSI-001: Boland 1998 - one unstable marker of five is MSI-Low");
            Assert.That(OncologyTools.ClassifyBethesdaPanel(2, 5).Status, Is.EqualTo("MSI_High"),
                "ONCO-MSI-001: Boland 1998 - >= 2/5 unstable markers is MSI-High");
            Assert.That(OncologyTools.ClassifyBethesdaPanel(0, 5).Status, Is.EqualTo("MSS"),
                "ONCO-MSI-001: Boland 1998 - no unstable marker is MSS");
            Assert.That(OncologyTools.ClassifyBethesdaPanel(5, 5).Status, Is.EqualTo("MSI_High"),
                "ONCO-MSI-001: Boland 1998 - all five unstable is MSI-High");
        });
    }

    #endregion
}
