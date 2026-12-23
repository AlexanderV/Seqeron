// MCP-ONCO-001 - MCP tool `call_copy_number` (delegates to OncologyAnalyzer.CallCopyNumber(double, IReadOnlyList<double>?, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S029 / D029 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-001 - docs/Evidence/ONCO-CNA-001-Evidence.md, tests/TestSpecs/ONCO-CNA-001.md
// Source: CNVkit cnvlib/call.py (reference implementation, opened in Evidence S7): _log2_ratio_to_absolute_pure computes ncopies = ref_copies * 2**log2_ratio; absolute_threshold uses DEL(0) <= -1.1, LOSS(1) <= -0.25, GAIN(3) > +0.2, AMP(4) > +0.7; https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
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
public sealed class CallCopyNumberTests
{
    #region call_copy_number

    // S029 - schema: the optional threshold list must be strictly increasing and ploidy positive.
    [Test]
    public void CallCopyNumber_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CallCopyNumber(-2.0));
        Assert.DoesNotThrow(() => OncologyTools.CallCopyNumber(-2.0, thresholds: new[] { -1.1, -0.25, 0.2, 0.7 }));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.CallCopyNumber(-2.0, thresholds: new[] { 0.2, -1.1 }),
                "CNVkit absolute_threshold walks an ascending threshold list");
            Assert.Catch<ArgumentException>(() => OncologyTools.CallCopyNumber(-2.0, ploidy: -1.0));
        });
    }

    // D029 - ONCO-CNA-001 M1-M4: CNVkit absolute_threshold bands at the default thresholds.
    [Test]
    public void CallCopyNumber_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CallCopyNumber(-2.0).IntegerCopyNumber, Is.EqualTo(0),
                "ONCO-CNA-001 M1: CNVkit <= -1.1 -> CN 0");
            Assert.That(OncologyTools.CallCopyNumber(-1.0).IntegerCopyNumber, Is.EqualTo(1),
                "ONCO-CNA-001 M2: CNVkit (-1.1, -0.25] -> CN 1");
            Assert.That(OncologyTools.CallCopyNumber(0.0).IntegerCopyNumber, Is.EqualTo(2),
                "ONCO-CNA-001 M3: CNVkit (-0.25, 0.2] -> CN 2");
            Assert.That(OncologyTools.CallCopyNumber(0.5849625).IntegerCopyNumber, Is.EqualTo(3),
                "ONCO-CNA-001 M4: log2(3/2) = 0.5849625 is in (0.2, 0.7] -> CN 3");
        });
    }

    #endregion
}
