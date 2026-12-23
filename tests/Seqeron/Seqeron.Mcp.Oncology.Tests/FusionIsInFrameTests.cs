// MCP-ONCO-001 - MCP tool `fusion_is_in_frame` (delegates to OncologyAnalyzer.IsInFrame(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S111 / D111 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-001 - docs/Evidence/ONCO-FUSION-001-Evidence.md, tests/TestSpecs/ONCO-FUSION-001.md
// Source: AGFusion model.py (Murphy & Elemento 2016, reference implementation) - the fusion is in frame when (5' coding bases - 3' start phase) is divisible by 3; https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py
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
public sealed class FusionIsInFrameTests
{
    #region fusion_is_in_frame

    // S111 - schema: the 5' coding-base count is non-negative and the 3' start phase is 0, 1 or 2
    // (a codon position).
    [Test]
    public void FusionIsInFrame_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FusionIsInFrame(9, 0));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.FusionIsInFrame(-1, 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.FusionIsInFrame(9, 3),
                "a reading-frame phase is 0, 1 or 2 (AGFusion)");
        });
    }

    // D111 - ONCO-FUSION-003 M1/M4: the AGFusion frame rule is (5' coding bases - 3' start phase) % 3 == 0,
    // so (9, 0) is in frame and (10, 0) is not.
    [Test]
    public void FusionIsInFrame_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.FusionIsInFrame(9, 0).IsInFrame, Is.True,
                "ONCO-FUSION-003 M1: (9 - 0) % 3 == 0 (AGFusion model.py)");
            Assert.That(OncologyTools.FusionIsInFrame(10, 0).IsInFrame, Is.False,
                "ONCO-FUSION-003 M4: (10 - 0) % 3 == 1 (AGFusion model.py)");
            Assert.That(OncologyTools.FusionIsInFrame(10, 1).IsInFrame, Is.True,
                "ONCO-FUSION-003 M1: (10 - 1) % 3 == 0 (AGFusion model.py)");
        });
    }

    #endregion
}
