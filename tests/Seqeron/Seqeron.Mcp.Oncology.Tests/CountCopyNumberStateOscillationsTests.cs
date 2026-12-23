// MCP-ONCO-001 - MCP tool `count_copy_number_state_oscillations` (delegates to OncologyAnalyzer.CountCopyNumberStateOscillations(IReadOnlyList<int>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S056 / D056 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SV-001 - docs/Evidence/ONCO-SV-001-Evidence.md, tests/TestSpecs/ONCO-SV-001.md
// Source: Magrangeas et al. (2011), Blood 118(3):675-678 - chromothripsis screen: at least 10 copy-number state transitions (oscillations) in a region; https://doi.org/10.1182/blood-2011-03-344069
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CountCopyNumberStateOscillationsTests
{
    #region count_copy_number_state_oscillations

    // S056 - schema: the segment copy-number list is required and copy numbers are non-negative.
    [Test]
    public void CountCopyNumberStateOscillations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CountCopyNumberStateOscillations(new[] { 2, 1, 2, 1 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CountCopyNumberStateOscillations(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CountCopyNumberStateOscillations(new[] { 2, -1 }));
        });
    }

    // D056 - ONCO-SV-001 M1-M3: the oscillation count is the number of state transitions between adjacent
    // segments, so an 11-segment 2/1 alternation has 10, an all-equal profile 0 and a monotone rise one per step.
    [Test]
    public void CountCopyNumberStateOscillations_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CountCopyNumberStateOscillations(
                    new[] { 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2 }).OscillationCount, Is.EqualTo(10),
                "ONCO-SV-001 M1: 11 segments alternating 2/1 give 10 transitions (Magrangeas et al. 2011)");
            Assert.That(OncologyTools.CountCopyNumberStateOscillations(new[] { 2, 2, 2, 2 }).OscillationCount,
                Is.EqualTo(0), "ONCO-SV-001 M2: no transition in a flat profile");
            Assert.That(OncologyTools.CountCopyNumberStateOscillations(new[] { 2, 3, 4, 5, 6 }).OscillationCount,
                Is.EqualTo(4), "ONCO-SV-001 M3: each step of a monotone rise is a transition");
        });
    }

    #endregion
}
