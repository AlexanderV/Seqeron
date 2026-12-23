// MCP-ONCO-001 - MCP tool `calculate_tmb` (delegates to OncologyAnalyzer.CalculateTMB(int, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S023 / D023 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: Chalmers et al. (2017), Genome Medicine 9:34 - TMB = coding somatic mutations / megabase of target territory; https://doi.org/10.1186/s13073-017-0424-2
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
public sealed class CalculateTmbTests
{
    #region calculate_tmb

    // S023 - schema: a positive target territory is accepted; a non-positive denominator and a negative
    // count are out of range (TMB is a count per megabase, Chalmers 2017).
    [Test]
    public void CalculateTmb_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalculateTmb(11, 1.1));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmb(11, 0.0),
                "targetRegionMb = 0 has no TMB (ONCO-TMB-001 Evidence: TMB = mutations / Mb)");
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmb(11, -1.1));
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmb(-1, 1.1));
        });
    }

    // D023 - ONCO-TMB-001 TestSpec M1: 11 mutations over the 1.1 Mb FoundationOne CDx panel = 10.0 mut/Mb
    // (Chalmers et al. 2017). Exact arithmetic, so the tolerance is 1e-10.
    [Test]
    public void CalculateTmb_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CalculateTmb(11, 1.1).TmbPerMb, Is.EqualTo(10.0).Within(1e-10),
                "ONCO-TMB-001 M1: 11 / 1.1 Mb = 10.0 mut/Mb (Chalmers et al. 2017, Genome Medicine 9:34)");
            Assert.That(OncologyTools.CalculateTmb(300, 30.0).TmbPerMb, Is.EqualTo(10.0).Within(1e-10),
                "ONCO-TMB-001 Evidence dataset D1: 300 / 30 Mb = 10.0 mut/Mb (exome denominator)");
            Assert.That(OncologyTools.CalculateTmb(150, 10.0).TmbPerMb, Is.EqualTo(15.0).Within(1e-10),
                "ONCO-TMB-001 Evidence dataset D1: 150 / 10 Mb = 15.0 mut/Mb");
            Assert.That(OncologyTools.CalculateTmb(0, 1.1).TmbPerMb, Is.EqualTo(0.0).Within(1e-10),
                "no mutation in the panel gives TMB 0 (Chalmers et al. 2017)");
        });
    }

    #endregion
}
