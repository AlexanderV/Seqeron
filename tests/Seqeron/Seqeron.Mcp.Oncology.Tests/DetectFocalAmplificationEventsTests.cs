// MCP-ONCO-001 - MCP tool `detect_focal_amplification_events` (delegates to OncologyAnalyzer.DetectFocalAmplificationEvents(ZigguratDeconstruction, FocalAmplificationThresholds?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S072 / D072 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md R1 (B24 F52)
// Source: GISTIC2 `reconstruct_genomes.m` (broadinstitute/gistic2 master 26c590bd) - of the ziggurat events,
//   the focal ones are the amplifications and amplification-over-deletion events whose arm fraction is below
//   broad_len_cutoff and whose amplitude is at least t_amp (the comparison is >=, so an event of amplitude
//   exactly t_amp is kept); https://github.com/broadinstitute/gistic2
// Source: the GISTIC2 documented defaults broad_len_cutoff = 0.98 and t_amp = 0.1; Mermel CH et al. (2011),
//   Genome Biology 12:R41; https://doi.org/10.1186/gb-2011-12-4-r41
// The deconstruction this filter is applied to is the ONCO-CNA-002 R1 Octave run of the original GISTIC2 .m
// files; the events are not produced by this library for the purpose of this test.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectFocalAmplificationEventsTests
{
    #region detect_focal_amplification_events

    // S072 - schema: the deconstruction is required and both thresholds must be finite, with the broad-length
    // cutoff a fraction in (0, 1].
    [Test]
    public void DetectFocalAmplificationEvents_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectFocalAmplificationEvents(R1Deconstruction()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectFocalAmplificationEvents(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectFocalAmplificationEvents(
                R1Deconstruction(), minLog2Ratio: double.NaN, broadLengthCutoff: 0.98));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectFocalAmplificationEvents(
                R1Deconstruction(), minLog2Ratio: 0.1, broadLengthCutoff: 0.0));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectFocalAmplificationEvents(
                R1Deconstruction(), minLog2Ratio: 0.1, broadLengthCutoff: 1.5));
        });
    }

    // D072 - ONCO-CNA-002 R1 (GISTIC2 reconstruct_genomes.m with broad_len_cutoff 0.98 and t_amp 0.1): of the
    // two events of the R1 deconstruction only the +1.0 step over markers 4-6 is focal - its arm fraction 0.3
    // is below the cutoff, while the broad +0.5 event covers the whole arm (fraction 1.0 >= 0.98).
    [Test]
    public void DetectFocalAmplificationEvents_Binding_InvokesSuccessfully()
    {
        var focal = OncologyTools.DetectFocalAmplificationEvents(R1Deconstruction()).Events;

        Assert.That(focal, Has.Count.EqualTo(1),
            "ONCO-CNA-002 R1: the GISTIC2 event filter keeps only the focal step (reconstruct_genomes.m)");
        Assert.That((focal[0].StartMarker, focal[0].EndMarker, focal[0].Amplitude, focal[0].StartLevel,
                focal[0].EndLevel),
            Is.EqualTo((4, 6, 1.0, 0.5, 1.5)),
            "ONCO-CNA-002 R1: the focal +1.0 amplification sits on the 0.5 broad level (Octave run)");
    }

    // D072 / ONCO-CNA-002 (reconstruct_genomes.m): the amplitude comparison is ">= t_amp", so an event whose
    // amplitude is exactly the threshold is kept, while a threshold just above it drops the event.
    [Test]
    public void DetectFocalAmplificationEvents_Binding_AmplitudeThresholdIsInclusive()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.DetectFocalAmplificationEvents(
                R1Deconstruction(), minLog2Ratio: 1.0, broadLengthCutoff: 0.98).Events.Select(e => e.Amplitude),
                Is.EqualTo(new[] { 1.0 }),
                "ONCO-CNA-002: amplitude 1.0 >= t_amp 1.0 is kept (GISTIC2 reconstruct_genomes.m)");
            Assert.That(OncologyTools.DetectFocalAmplificationEvents(
                R1Deconstruction(), minLog2Ratio: 1.0000001, broadLengthCutoff: 0.98).Events,
                Is.Empty,
                "ONCO-CNA-002: an amplitude below t_amp is dropped (GISTIC2 reconstruct_genomes.m)");
        });
    }

    // D072 / ONCO-CNA-002: the broad-length cutoff is the arm fraction above which an event counts as broad,
    // so raising it past 1.0 admits the whole-arm event as well.
    [Test]
    public void DetectFocalAmplificationEvents_Binding_BroadLengthCutoffSelectsTheArmFraction()
    {
        var focal = OncologyTools.DetectFocalAmplificationEvents(
            R1Deconstruction(), minLog2Ratio: 0.1, broadLengthCutoff: 1.0).Events;

        Assert.That(focal.Select(e => e.ArmFraction), Is.EqualTo(new[] { 0.29999999999999999 }),
            "ONCO-CNA-002: the whole-arm event has fraction 1.0, which is not below the cutoff 1.0 " +
            "(GISTIC2 reconstruct_genomes.m uses a strict '<')");
    }

    // The ONCO-CNA-002 R1 deconstruction, as GNU Octave 8.4 printed it from the original GISTIC2 .m files
    // ("type sample chr startMarker endMarker amplitude cn_st cn_en fract score armLevel"):
    //   0 0 1 4 6 1   0.5 1.5 0.29999999999999999 -0.9241382834507913 0
    //   0 0 1 1 10 0.5 0   0.5 1                  -9.4415314548696951 0
    private static ZigguratDeconstructionItem R1Deconstruction() =>
        new(
        [
            new ZigguratEventItem("Amplification", 0, "1", 4, 6, 1.0, 0.5, 1.5,
                0.29999999999999999, -0.9241382834507913, 0.0),
            new ZigguratEventItem("Amplification", 0, "1", 1, 10, 0.5, 0.0, 0.5,
                1.0, -9.4415314548696951, 0.0),
        ],
        SegmentCounts: [5]);

    #endregion
}
