// MCP-ONCO-001 - MCP tool `segment_allele_specific` (delegates to OncologyAnalyzer.SegmentAlleleSpecific(IReadOnlyList<AlleleSpecificLocus>, double, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S171 / D171 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md
// Source: ASCAT ascat.aspcf (VanLoo-lab/ascat master) run in R 4.3 on the M-ASPCF-1 loci - the R-locked oracle of ONCO-ASCAT-001 M1 / M-ASPCF-1 (2 segments, logR -0.023564999999999999 / 0.60321000000000002, BAF 0.5 / 0.75129407874999998); Nilsen et al. (2012), BMC Genomics 13:591 (ASPCF dynamic programme); Van Loo et al. (2010), PNAS 107:16910; https://doi.org/10.1073/pnas.1009843107
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SegmentAlleleSpecificTests
{
    #region segment_allele_specific

    // S171 - schema: the locus list is required; a non-finite logR or a BAF outside [0, 1] violates the
    // ASPCF input contract (ONCO-ASCAT-001 M14).
    [Test]
    public void SegmentAlleleSpecific_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SegmentAlleleSpecific(AspcfTrackData.StepTrack()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SegmentAlleleSpecific(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecific(
                new[] { new AlleleSpecificLocusItem("1", 1000, double.NaN, 0.5) }),
                "ONCO-ASCAT-001 M14: a non-finite logR is rejected");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecific(
                new[] { new AlleleSpecificLocusItem("1", 1000, 0.0, 1.5) }),
                "ONCO-ASCAT-001 M14: BAF is a fraction in [0, 1]");
        });
    }

    // D171 - ONCO-ASCAT-001 M1 (F35): SegmentAlleleSpecific runs ascat.aspcf at ASCAT's default penalty 70, so on
    // the R-locked noisy step track it returns the ascat.aspcf output - one breakpoint after locus 40, logR levels
    // -0.023564999999999999 and 0.60321000000000002, the balanced half's BAF shrunk to exactly 0.5 and the
    // imbalanced half's 0.75129407874999998.
    [Test]
    public void SegmentAlleleSpecific_Binding_InvokesSuccessfully()
    {
        var segments = OncologyTools.SegmentAlleleSpecific(
            AspcfTrackData.StepTrack(), logRChangeThreshold: 0.5, minLociPerSegment: 1).Segments;

        Assert.That(segments, Has.Count.EqualTo(2), "ONCO-ASCAT-001 M1: ascat.aspcf (penalty 70) finds 2 segments");
        Assert.Multiple(() =>
        {
            Assert.That((segments[0].Start, segments[0].End, segments[0].LocusCount), Is.EqualTo((1000L, 40000L, 40)),
                "ONCO-ASCAT-001 M1: segment 1 = loci 1-40 (R run)");
            Assert.That((segments[1].Start, segments[1].End, segments[1].LocusCount), Is.EqualTo((41000L, 80000L, 40)),
                "ONCO-ASCAT-001 M1: segment 2 = loci 41-80 (R run)");
            Assert.That(segments[0].MeanLogR, Is.EqualTo(-0.023564999999999999).Within(5e-16),
                "ONCO-ASCAT-001 M1: ascat.aspcf logR level 1 (R run)");
            Assert.That(segments[1].MeanLogR, Is.EqualTo(0.60321000000000002).Within(5e-16),
                "ONCO-ASCAT-001 M1: ascat.aspcf logR level 2 (R run)");
            Assert.That(segments[0].MeanBaf, Is.EqualTo(0.5).Within(5e-16),
                "ONCO-ASCAT-001 M1: the balanced half's BAF is shrunk to exactly 0.5 (ASCAT)");
            Assert.That(segments[1].MeanBaf, Is.EqualTo(0.75129407874999998).Within(5e-16),
                "ONCO-ASCAT-001 M1: ascat.aspcf BAF level 2 (R run)");
        });
    }

    // D171 / ONCO-ASCAT-001 M1b: the legacy greedy thresholds have no ASPCF meaning and are ignored, so wildly
    // different threshold arguments give the same segmentation.
    [Test]
    public void SegmentAlleleSpecific_Binding_IgnoresTheLegacyThresholds()
    {
        var tight = OncologyTools.SegmentAlleleSpecific(
            AspcfTrackData.StepTrack(), logRChangeThreshold: 0.05, bafChangeThreshold: 0.01, minLociPerSegment: 1).Segments;
        var loose = OncologyTools.SegmentAlleleSpecific(
            AspcfTrackData.StepTrack(), logRChangeThreshold: 10.0, bafChangeThreshold: 5.0, minLociPerSegment: 50).Segments;

        Assert.That(loose.Select(s => (s.Start, s.End, s.MeanLogR, s.MeanBaf)),
            Is.EqualTo(tight.Select(s => (s.Start, s.End, s.MeanLogR, s.MeanBaf))),
            "ONCO-ASCAT-001 M1b: the ignored legacy thresholds do not change the ASPCF segmentation");
    }

    #endregion
}
