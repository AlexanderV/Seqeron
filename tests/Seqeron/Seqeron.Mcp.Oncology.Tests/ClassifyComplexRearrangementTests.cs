// MCP-ONCO-001 - MCP tool `classify_complex_rearrangement` (delegates to OncologyAnalyzer.ClassifyComplexRearrangement(ComplexRearrangementInput); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S041 / D041 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SV-001 - docs/Evidence/ONCO-SV-001-Evidence.md, tests/TestSpecs/ONCO-SV-001.md
// Source: Magrangeas et al. (2011), Blood 118(3):675-678 - chromothripsis screen: at least 10 copy-number state transitions (oscillations) in a region; https://doi.org/10.1182/blood-2011-03-344069
// Source: Korbel & Campbell (2013), Cell 152(6):1226-1236 - the hallmark of chromothripsis is oscillation between two copy-number states; Cortes-Ciriano et al. (2020), Nat Genet 52:331-341 - at least 7 adjacent oscillating segments for high confidence and a minimum clustered SV burden; https://doi.org/10.1016/j.cell.2013.02.023
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyComplexRearrangementTests
{
    #region classify_complex_rearrangement

    // S041 - schema: the input record is required, copy numbers are non-negative and the SV count is
    // non-negative.
    [Test]
    public void ClassifyComplexRearrangement_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyComplexRearrangement(TwoState(12)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyComplexRearrangement(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyComplexRearrangement(
                new ComplexRearrangementInputItem([2, -1], 12)));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyComplexRearrangement(
                new ComplexRearrangementInputItem([2, 1], -1)));
        });
    }

    // D041 - ONCO-SV-001 M4: an 11-segment profile alternating between two copy-number states (10 oscillations)
    // with 12 clustered SVs is chromothripsis over 2 distinct states (Magrangeas 2011 10-oscillation screen plus
    // the Korbel & Campbell two-state hallmark); M8: >= 7 adjacent oscillating segments give High confidence.
    [Test]
    public void ClassifyComplexRearrangement_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.ClassifyComplexRearrangement(TwoState(12));

        Assert.Multiple(() =>
        {
            Assert.That(result.Type, Is.EqualTo("Chromothripsis"),
                "ONCO-SV-001 M4: 10 oscillations between two states with 12 SVs (Magrangeas et al. 2011)");
            Assert.That(result.DistinctStateCount, Is.EqualTo(2),
                "ONCO-SV-001 M4: the two-state hallmark (Korbel & Campbell 2013)");
            Assert.That(result.OscillationCount, Is.EqualTo(10), "ONCO-SV-001 M1");
            Assert.That(result.Confidence, Is.EqualTo("High"),
                "ONCO-SV-001 M8: oscillation across at least 7 adjacent segments (Cortes-Ciriano et al. 2020)");
        });
    }

    // D041 - ONCO-SV-001 M5/M6/M7: fewer than 10 oscillations, more than two states, or an SV burden below the
    // focal minimum all fail the screen.
    [Test]
    public void ClassifyComplexRearrangement_Binding_EdgeCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyComplexRearrangement(
                    new ComplexRearrangementInputItem([2, 1, 2, 1, 2, 1], 12)).Type, Is.EqualTo("NotComplex"),
                "ONCO-SV-001 M5: 5 oscillations are below the 10-oscillation screen (Magrangeas et al. 2011)");
            Assert.That(OncologyTools.ClassifyComplexRearrangement(
                    new ComplexRearrangementInputItem([2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], 12)).Type,
                Is.EqualTo("NotComplex"),
                "ONCO-SV-001 M6: 10 transitions but 11 states is not a two-state oscillation (Korbel & Campbell 2013)");
            Assert.That(OncologyTools.ClassifyComplexRearrangement(TwoState(5)).Type, Is.EqualTo("NotComplex"),
                "ONCO-SV-001 M7: an SV burden below the focal minimum of 6 (Cortes-Ciriano et al. 2020)");
        });
    }

    // ONCO-SV-001 M4 dataset: 11 segments alternating between copy number 2 and 1.
    private static ComplexRearrangementInputItem TwoState(int structuralVariantCount) =>
        new([2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2], structuralVariantCount);

    #endregion
}
