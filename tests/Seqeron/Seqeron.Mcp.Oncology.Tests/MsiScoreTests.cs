// MCP-ONCO-001 - MCP tool `msi_score` (delegates to OncologyAnalyzer.CalculateMSIScore(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S155 / D155 (M17 schema+binding, M18 delegation)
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
public sealed class MsiScoreTests
{
    #region msi_score

    // S155 - schema: the unstable count may not exceed the total and neither may be negative; a total of
    // zero has no MSI score (MSIsensor2: score = unstable sites / all valid sites).
    [Test]
    public void MsiScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.MsiScore(5, 25));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.MsiScore(26, 25),
                "more unstable loci than valid loci is impossible");
            Assert.Catch<ArgumentException>(() => OncologyTools.MsiScore(-1, 25));
            Assert.Catch<ArgumentException>(() => OncologyTools.MsiScore(0, 0),
                "no valid locus gives no score (MSIsensor2 README)");
        });
    }

    // D155 - ONCO-MSI-001 M1: 5 unstable of 25 valid sites = 0.20 (MSIsensor2 README, opened).
    [Test]
    public void MsiScore_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.MsiScore(5, 25).Score, Is.EqualTo(0.20).Within(1e-10),
                "ONCO-MSI-001 M1: 5/25 = 0.20 (msisensor2 README: msi score = msi sites / all valid sites)");
            Assert.That(OncologyTools.MsiScore(4, 25).Score, Is.EqualTo(0.16).Within(1e-10),
                "ONCO-MSI-001 Evidence dataset D2: 4/25 = 0.16");
            Assert.That(OncologyTools.MsiScore(0, 25).Score, Is.EqualTo(0.0).Within(1e-10),
                "ONCO-MSI-001 Evidence dataset D2: 0/25 = 0");
        });
    }

    #endregion
}
