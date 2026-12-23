// MCP-ONCO-001 - MCP tool `detect_msi` (delegates to OncologyAnalyzer.DetectMSI(IEnumerable<bool>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S075 / D075 (M17 schema+binding, M18 delegation)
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
public sealed class DetectMsiTests
{
    #region detect_msi

    // S075 - schema: the per-locus instability flags are required and must not be empty (a sample with no
    // valid locus has no MSI score - msisensor2 README).
    [Test]
    public void DetectMsi_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectMsi(new[] { true, false }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectMsi(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectMsi(Array.Empty<bool>()));
        });
    }

    // D075 - ONCO-MSI-001 M1: 25 loci of which 5 are unstable -> score 0.20, MSI-High
    // (msisensor2 README: msi score = msi sites / all valid sites, cut-off >= 20%).
    [Test]
    public void DetectMsi_Binding_InvokesSuccessfully()
    {
        var flags = Enumerable.Range(0, 25).Select(i => i < 5).ToArray();

        var result = OncologyTools.DetectMsi(flags);

        Assert.Multiple(() =>
        {
            Assert.That(result.UnstableLoci, Is.EqualTo(5), "ONCO-MSI-001 M1: 5 unstable loci");
            Assert.That(result.TotalLoci, Is.EqualTo(25), "ONCO-MSI-001 M1: 25 valid loci");
            Assert.That(result.Score, Is.EqualTo(0.20).Within(1e-10),
                "ONCO-MSI-001 M1: 5/25 = 0.20 (msisensor2 README)");
            Assert.That(result.Status, Is.EqualTo("MSI_High"),
                "ONCO-MSI-001 M1: 0.20 >= 20% cut-off (msisensor2 README)");
        });
    }

    #endregion
}
