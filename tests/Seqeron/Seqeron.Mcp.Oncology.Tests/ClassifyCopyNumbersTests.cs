// MCP-ONCO-001 - MCP tool `classify_copy_numbers` (delegates to OncologyAnalyzer.ClassifyCopyNumbers(IEnumerable<double>, IReadOnlyList<double>?, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S042 / D042 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-001 - docs/Evidence/ONCO-CNA-001-Evidence.md, tests/TestSpecs/ONCO-CNA-001.md
// Source: CNVkit cnvlib/call.py (reference implementation, opened in Evidence S7): _log2_ratio_to_absolute_pure computes ncopies = ref_copies * 2**log2_ratio; absolute_threshold uses DEL(0) <= -1.1, LOSS(1) <= -0.25, GAIN(3) > +0.2, AMP(4) > +0.7; https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyCopyNumbersTests
{
    #region classify_copy_numbers

    // S042 - schema: the log2 list is required; the threshold list, when given, must be ascending.
    [Test]
    public void ClassifyCopyNumbers_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyCopyNumbers(new[] { -2.0, 0.0 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyCopyNumbers(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyCopyNumbers(
                new[] { 0.0 }, thresholds: new[] { 0.2, -1.1 }));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyCopyNumbers(new[] { double.NaN }),
                "a NaN log2 ratio is not a measurement");
        });
    }

    // D042 - ONCO-CNA-001 M1-M4: the same four log2 ratios classified into CNVkit states; the result keeps
    // the input order (INV-3) and renders the state enum as a string (Evidence D-3).
    [Test]
    public void ClassifyCopyNumbers_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.ClassifyCopyNumbers(new[] { -2.0, -1.0, 0.0, 0.5849625 }).Calls;

        Assert.Multiple(() =>
        {
            Assert.That(calls.Select(c => c.State),
                Is.EqualTo(new[] { "DeepDeletion", "Loss", "Neutral", "Gain" }),
                "ONCO-CNA-001 M1-M4: CNVkit absolute_threshold bands, input order preserved");
            Assert.That(calls.Select(c => c.IntegerCopyNumber), Is.EqualTo(new[] { 0, 1, 2, 3 }),
                "ONCO-CNA-001 M1-M4: the integer copy numbers of the same four bands");
        });
    }

    #endregion
}
