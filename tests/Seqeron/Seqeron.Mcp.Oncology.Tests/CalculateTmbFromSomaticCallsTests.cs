// MCP-ONCO-001 - MCP tool `calculate_tmb_from_somatic_calls` (delegates to OncologyAnalyzer.CalculateTMB(IEnumerable<SomaticCall>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S024 / D024 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: ONCO-TMB-001 TestSpec M10 (CalculateTMB from somatic calls) - only calls with somatic status count; Chalmers et al. 2017, Genome Medicine 9:34, https://doi.org/10.1186/s13073-017-0424-2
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
public sealed class CalculateTmbFromSomaticCallsTests
{
    #region calculate_tmb_from_somatic_calls

    private static SomaticCallItem Call(string status) => new(
        new VariantObservationItem("chr1", 100, "A", "T", 25, 100, 0, 100), 0.25, 0.0, status, 0.25);

    // S024 - schema: the call list is required and the denominator must be positive.
    [Test]
    public void CalculateTmbFromSomaticCalls_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalculateTmbFromSomaticCalls(new[] { Call("Somatic") }, 1.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalculateTmbFromSomaticCalls(null!, 1.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmbFromSomaticCalls(new[] { Call("Somatic") }, 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmbFromSomaticCalls(new[] { Call("Unknown") }, 1.0),
                "an unknown SomaticStatus name must list the allowed names (INV-8)");
        });
    }

    // D024 - ONCO-TMB-001 TestSpec M10: 3 Somatic + 1 Germline + 1 NotDetected over 1.0 Mb = 3.0 mut/Mb;
    // only somatic calls enter the numerator (Chalmers et al. 2017).
    [Test]
    public void CalculateTmbFromSomaticCalls_Binding_InvokesSuccessfully()
    {
        var calls = new[]
        {
            Call("Somatic"), Call("Somatic"), Call("Somatic"), Call("Germline"), Call("NotDetected"),
        };

        Assert.That(OncologyTools.CalculateTmbFromSomaticCalls(calls, 1.0).TmbPerMb, Is.EqualTo(3.0).Within(1e-10),
            "ONCO-TMB-001 M10: 3 somatic of 5 calls / 1.0 Mb = 3.0 mut/Mb (germline and not-detected excluded)");
    }

    #endregion
}
