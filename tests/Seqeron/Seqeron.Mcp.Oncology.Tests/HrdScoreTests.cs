// MCP-ONCO-001 - MCP tool `hrd_score` (delegates to OncologyAnalyzer.CalculateHRDScore(int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S121 / D121 (M17 schema+binding, M18 delegation)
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
public sealed class HrdScoreTests
{
    #region hrd_score

    // S121 - schema: the three component counts are non-negative.
    [Test]
    public void HrdScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.HrdScore(20, 15, 12));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.HrdScore(-1, 15, 12));
            Assert.Catch<ArgumentException>(() => OncologyTools.HrdScore(20, -1, 12));
            Assert.Catch<ArgumentException>(() => OncologyTools.HrdScore(20, 15, -1));
        });
    }

    // D121 - ONCO-HRD-001 M1: the HRD score is the unweighted sum of LOH, TAI and LST
    // (Telli et al. 2016), so 20 + 15 + 12 = 47.
    [Test]
    public void HrdScore_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.HrdScore(20, 15, 12).Score, Is.EqualTo(47),
                "ONCO-HRD-001 M1: unweighted sum LOH + TAI + LST (Telli et al. 2016)");
            Assert.That(OncologyTools.HrdScore(5, 4, 3).Score, Is.EqualTo(12),
                "ONCO-HRD-001 M2: 5 + 4 + 3 = 12");
            Assert.That(OncologyTools.HrdScore(0, 0, 0).Score, Is.EqualTo(0),
                "ONCO-HRD-001: no scar gives score 0");
        });
    }

    #endregion
}
