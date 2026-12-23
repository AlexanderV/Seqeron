// MCP-ONCO-001 - MCP tool `detect_focal_amplifications` (delegates to OncologyAnalyzer.DetectFocalAmplifications(IEnumerable<CopyNumberArmSegment>, FocalAmplificationThresholds?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S067 / D067 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md
// Source: Mermel et al. (2011), GISTIC2.0, Genome Biology 12(4):R41 - a segment covering more than 98% of a chromosome arm is arm-level, below that focal; broad_len_cutoff 0.98, amplitude cutoff t_amp 0.1; https://doi.org/10.1186/gb-2011-12-4-r41
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectFocalAmplificationsTests
{
    #region detect_focal_amplifications

    // S067 - schema: the segment list is required and every segment is validated as for the predicate.
    [Test]
    public void DetectFocalAmplifications_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectFocalAmplifications(Segments()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectFocalAmplifications(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectFocalAmplifications(
                new[] { new CopyNumberArmSegmentItem("17q", 0, 500_000, 0, 1.0) }));
        });
    }

    // D067 - ONCO-CNA-002 M1-M4: of the four published segments only the 17q one (0.50 of the arm, log2 1.0)
    // is a focal amplification; 8q (0.99 of the arm) and 11q (exactly 0.98) are arm-level and 7p is below
    // the amplitude cutoff.
    [Test]
    public void DetectFocalAmplifications_Binding_InvokesSuccessfully()
    {
        var focal = OncologyTools.DetectFocalAmplifications(Segments()).Segments;

        Assert.Multiple(() =>
        {
            Assert.That(focal, Has.Count.EqualTo(1),
                "ONCO-CNA-002 M1-M4: only one of the four segments is focal (Mermel et al. 2011)");
            Assert.That(focal[0].Arm, Is.EqualTo("17q"), "ONCO-CNA-002 M1: the 17q focal amplification");
        });
    }

    // ONCO-CNA-002 TestSpec M1-M4 segments, arm length 1 Mb in each row.
    private static CopyNumberArmSegmentItem[] Segments() =>
    [
        new("17q", 0, 500_000, 1_000_000, 1.0),   // M1: 0.50 of the arm, log2 1.0  -> focal
        new("8q", 0, 990_000, 1_000_000, 1.5),    // M2: 0.99 of the arm            -> arm-level
        new("11q", 0, 980_000, 1_000_000, 1.0),   // M3: exactly 0.98              -> arm-level
        new("7p", 0, 300_000, 1_000_000, 0.05),   // M4: log2 0.05 <= t_amp 0.1    -> not reported
    ];

    #endregion
}
