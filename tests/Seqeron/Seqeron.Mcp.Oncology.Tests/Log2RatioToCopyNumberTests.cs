// MCP-ONCO-001 - MCP tool `log2_ratio_to_copy_number` (delegates to OncologyAnalyzer.Log2RatioToCopyNumber(double, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S146 / D146 (M17 schema+binding, M18 delegation)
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
public sealed class Log2RatioToCopyNumberTests
{
    #region log2_ratio_to_copy_number

    // S146 - schema: ploidy must be positive and purity, when given, is a fraction in (0, 1].
    [Test]
    public void Log2RatioToCopyNumber_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.Log2RatioToCopyNumber(1.0));
        Assert.DoesNotThrow(() => OncologyTools.Log2RatioToCopyNumber(1.0, ploidy: 2.0, purity: 0.8));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.Log2RatioToCopyNumber(1.0, ploidy: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.Log2RatioToCopyNumber(1.0, ploidy: 2.0, purity: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.Log2RatioToCopyNumber(1.0, ploidy: 2.0, purity: 1.5));
        });
    }

    // D146 - ONCO-CNA-001: CNVkit n = ref_copies * 2^log2, so log2 1.0 at ploidy 2 gives 4.0 absolute copies.
    [Test]
    public void Log2RatioToCopyNumber_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.Log2RatioToCopyNumber(1.0, ploidy: 2.0).AbsoluteCopyNumber,
                Is.EqualTo(4.0).Within(1e-10),
                "ONCO-CNA-001: CNVkit _log2_ratio_to_absolute_pure, 2 * 2^1.0 = 4.0");
            Assert.That(OncologyTools.Log2RatioToCopyNumber(0.0, ploidy: 2.0).AbsoluteCopyNumber,
                Is.EqualTo(2.0).Within(1e-10), "ONCO-CNA-001: 2 * 2^0 = 2.0 (balanced diploid)");
            Assert.That(OncologyTools.Log2RatioToCopyNumber(-1.0, ploidy: 2.0).AbsoluteCopyNumber,
                Is.EqualTo(1.0).Within(1e-10), "ONCO-CNA-001: 2 * 2^-1 = 1.0 (single-copy loss)");
        });
    }

    #endregion
}
