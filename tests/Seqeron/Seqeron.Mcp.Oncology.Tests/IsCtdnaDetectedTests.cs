// MCP-ONCO-001 - MCP tool `is_ctdna_detected` (delegates to OncologyAnalyzer.IsCtDnaDetected(int, double, int, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S137 / D137 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md
// Source: Newman et al. (2014), CAPP-Seq, Nat Med 20(5):548-554 and US Patent 11,085,084 B2 (Poisson detection model) - the probability of sampling at least one mutant molecule is p = 1 - exp(-n * d * k) for n genome equivalents, mutant fraction d and k reporters; https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/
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
public sealed class IsCtdnaDetectedTests
{
    #region is_ctdna_detected

    // S137 - schema: as for the probability tool, plus a minimum detection probability in [0, 1].
    [Test]
    public void IsCtdnaDetected_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsCtdnaDetected(15000, 0.001, 1, 0.95));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.IsCtdnaDetected(15000, 0.001, 1, 1.5));
            Assert.Catch<ArgumentException>(() => OncologyTools.IsCtdnaDetected(-1, 0.001, 1, 0.95));
        });
    }

    // D137 - ONCO-CTDNA-001 TestSpec M5: n = 15000 genome equivalents, mutant fraction 0.001 and one
    // reporter give lambda = 15 and p = 1 - e^-15 ~ 1, which is above the 0.95 threshold -> detected.
    [Test]
    public void IsCtdnaDetected_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsCtdnaDetected(15000, 0.001, 1, 0.95).IsDetected, Is.True,
                "ONCO-CTDNA-001 M5: p = 1 - e^-15 >= 0.95 (CAPP-Seq Poisson model)");
            Assert.That(OncologyTools.IsCtdnaDetected(1000, 0.001, 1, 0.95).IsDetected, Is.False,
                "ONCO-CTDNA-001 M2: p = 1 - e^-1 = 0.632 is below 0.95");
        });
    }

    #endregion
}
