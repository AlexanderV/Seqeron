// MCP-ONCO-001 - MCP tool `is_focal_amplification` (delegates to OncologyAnalyzer.IsFocalAmplification(in CopyNumberArmSegment, FocalAmplificationThresholds); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S138 / D138 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md
// Source: Mermel et al. (2011), GISTIC2.0, Genome Biology 12(4):R41 - a segment covering more than 98% of a chromosome arm is arm-level, below that focal; broad_len_cutoff 0.98, amplitude cutoff t_amp 0.1; https://doi.org/10.1186/gb-2011-12-4-r41
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsFocalAmplificationTests
{
    #region is_focal_amplification

    // S138 - schema: the segment is required, start < end, the arm length must be positive and at least
    // the segment length, and the two thresholds are validated.
    [Test]
    public void IsFocalAmplification_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsFocalAmplification(
            new CopyNumberArmSegmentItem("17q", 0, 500_000, 1_000_000, 1.0)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsFocalAmplification(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IsFocalAmplification(
                new CopyNumberArmSegmentItem("17q", 500_000, 500_000, 1_000_000, 1.0)));
            Assert.Throws<ArgumentException>(() => OncologyTools.IsFocalAmplification(
                new CopyNumberArmSegmentItem("17q", 0, 500_000, 0, 1.0)),
                "a zero-length arm has no focality fraction (GISTIC2 broad_len_cutoff)");
            Assert.Throws<ArgumentException>(() => OncologyTools.IsFocalAmplification(
                new CopyNumberArmSegmentItem("17q", 0, 500_000, 1_000_000, 1.0),
                broadLengthCutoff: 1.5),
                "the broad-length cutoff is a fraction of the arm");
        });
    }

    // D138 - ONCO-CNA-002 M1/M3: a 0.5 Mb segment on a 1 Mb arm at log2 1.0 is focal; a 0.98 Mb segment on
    // the same arm is NOT (GISTIC2 broad_len_cutoff 0.98, strict <).
    [Test]
    public void IsFocalAmplification_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsFocalAmplification(
                    new CopyNumberArmSegmentItem("17q", 0, 500_000, 1_000_000, 1.0)).IsFocalAmplification,
                Is.True, "ONCO-CNA-002 M1: 0.50 of the arm < 0.98 and log2 1.0 > t_amp 0.1 (Mermel 2011)");
            Assert.That(OncologyTools.IsFocalAmplification(
                    new CopyNumberArmSegmentItem("11q", 0, 980_000, 1_000_000, 1.0)).IsFocalAmplification,
                Is.False, "ONCO-CNA-002 M3: exactly 0.98 of the arm is not strictly < 0.98 (GISTIC2)");
            Assert.That(OncologyTools.IsFocalAmplification(
                    new CopyNumberArmSegmentItem("7p", 0, 300_000, 1_000_000, 0.05)).IsFocalAmplification,
                Is.False, "ONCO-CNA-002 M4: log2 0.05 is at or below GISTIC2 t_amp 0.1");
        });
    }

    #endregion
}
