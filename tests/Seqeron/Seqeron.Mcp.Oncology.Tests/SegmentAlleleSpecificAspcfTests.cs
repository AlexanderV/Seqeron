// MCP-ONCO-001 - MCP tool `segment_allele_specific_aspcf` (delegates to OncologyAnalyzer.SegmentAlleleSpecificAspcf(IReadOnlyList<AlleleSpecificLocus>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S173 / D173 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md
// Source: ASCAT ascat.aspcf (VanLoo-lab/ascat master) run in R 4.3 on the M-ASPCF-1 loci - the R-locked oracle of ONCO-ASCAT-001 M1 / M-ASPCF-1 (2 segments, logR -0.023564999999999999 / 0.60321000000000002, BAF 0.5 / 0.75129407874999998); Nilsen et al. (2012), BMC Genomics 13:591 (ASPCF dynamic programme); Van Loo et al. (2010), PNAS 107:16910; https://doi.org/10.1073/pnas.1009843107
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SegmentAlleleSpecificAspcfTests
{
    #region segment_allele_specific_aspcf

    // S173 - schema: the locus list is required, the penalty must be positive and finite, and the seed is
    // required (TestSpec row S173 "+seed-required", case S-1, Evidence D-5 / line "5 take a required seed"):
    // with a sex model the male X non-PAR loci are re-genotyped from the R random stream, whose library
    // default is the wall clock, so the tool never leaves the seed to chance (INV-6).
    // U5 call-site correction (B34): the five calls below were written against a seed-free signature; only
    // the call syntax changed, no assertion was weakened.
    [Test]
    public void SegmentAlleleSpecificAspcf_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SegmentAlleleSpecificAspcf(AspcfTrackData.StepTrack(), penalty: 70.0, seed: 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SegmentAlleleSpecificAspcf(null!, 70.0, seed: 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAspcf(
                AspcfTrackData.StepTrack(), penalty: 0.0, seed: 1), "the ASPCF penalty gamma is positive (Nilsen 2012)");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAspcf(
                AspcfTrackData.StepTrack(), penalty: double.NaN, seed: 1));
        });
    }

    // D173 - ONCO-ASCAT-001 M-ASPCF-1: at ASCAT's default penalty 70 the noisy step track segments into loci 1-40
    // and 41-80 with logR levels -0.023564999999999999 / 0.60321000000000002 and BAF 0.5 / 0.75129407874999998
    // (ascat.aspcf run in R 4.3).
    [Test]
    public void SegmentAlleleSpecificAspcf_Binding_InvokesSuccessfully()
    {
        var segments = OncologyTools.SegmentAlleleSpecificAspcf(AspcfTrackData.StepTrack(), penalty: 70.0, seed: 1).Segments;

        Assert.That(segments, Has.Count.EqualTo(2), "ONCO-ASCAT-001 M-ASPCF-1: 2 segments (R run)");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].MeanLogR, Is.EqualTo(-0.023564999999999999).Within(5e-16),
                "ONCO-ASCAT-001 M-ASPCF-1: ascat.aspcf logR level 1");
            Assert.That(segments[1].MeanLogR, Is.EqualTo(0.60321000000000002).Within(5e-16),
                "ONCO-ASCAT-001 M-ASPCF-1: ascat.aspcf logR level 2");
            Assert.That(segments[0].MeanBaf, Is.EqualTo(0.5).Within(5e-16),
                "ONCO-ASCAT-001 M-ASPCF-1: balanced BAF shrunk to 0.5");
            Assert.That(segments[1].MeanBaf, Is.EqualTo(0.75129407874999998).Within(5e-16),
                "ONCO-ASCAT-001 M-ASPCF-1: imbalanced BAF level");
        });
    }

    // D173 / ONCO-ASCAT-001 M-ASPCF-3: a very large penalty collapses the track to a single segment
    // (Nilsen 2012: gamma penalises each additional segment).
    [Test]
    public void SegmentAlleleSpecificAspcf_Binding_LargePenaltyCollapsesToOneSegment()
    {
        Assert.That(OncologyTools.SegmentAlleleSpecificAspcf(AspcfTrackData.StepTrack(), penalty: 1e6, seed: 1).Segments,
            Has.Count.EqualTo(1),
            "ONCO-ASCAT-001 M-ASPCF-3: a large gamma makes one segment optimal (Nilsen et al. 2012)");
    }

    #endregion
}
