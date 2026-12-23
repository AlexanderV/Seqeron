// MCP-ONCO-001 - MCP tool `deconstruct_ziggurat` (delegates to OncologyAnalyzer.DeconstructZiggurat(IReadOnlyList<ZigguratChromosome>, IReadOnlyList<IReadOnlyList<ZigguratSegment>>, ZigguratOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S066 / D066 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md ("GISTIC2 ziggurat deconstruction - Octave runs"), tests/TestSpecs/ONCO-CNA-002.md R1 (B24 F50-F52)
// Source: GISTIC2 (broadinstitute/gistic2 master 26c590bd, snputil cf3172b8) - deconstruct_sample.m,
//   deconstruct_chr.m, prepare_B.m, merge_adj_segs.m, atomic_zigg_deconstruction.m,
//   add_broad_levels_to_zigg.m, make_final_Qs.m; https://github.com/broadinstitute/gistic2
// Source: Mermel CH et al. (2011), Genome Biology 12:R41 (GISTIC2.0);
//   https://doi.org/10.1186/gb-2011-12-4-r41
// The expected events are the output of GNU Octave 8.4 running those ORIGINAL .m files on the same marker
// layout and segment table, printed with %.17g (ONCO-CNA-002 R1) - not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DeconstructZigguratTests
{
    // The Octave layout [10 10; 8 12]: chromosome 1 has 10 p and 10 q markers, chromosome 2 has 8 p and 12 q.
    private static ZigguratChromosomeItem[] Layout() => [new("1", 10, 10), new("2", 8, 12)];

    #region deconstruct_ziggurat

    // S066 - schema: the layout and at least one sample are required, no sample may be null, the amplitude
    // cap must be positive and the iteration count at least one.
    [Test]
    public void DeconstructZiggurat_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DeconstructZiggurat(Layout(), [InterruptedArmGain()], inputIsLog2: false));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DeconstructZiggurat(null!, [InterruptedArmGain()]));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DeconstructZiggurat(Layout(), null!));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DeconstructZiggurat(
                Layout(), [InterruptedArmGain(), null!]));
            Assert.Throws<ArgumentException>(() => OncologyTools.DeconstructZiggurat(
                Layout(), Array.Empty<ZigguratSegmentItem[]>()),
                "ONCO-CNA-002: the cohort must hold at least one sample");
            Assert.Throws<ArgumentException>(() => OncologyTools.DeconstructZiggurat(
                Layout(), [InterruptedArmGain()], cap: 0));
            Assert.Throws<ArgumentException>(() => OncologyTools.DeconstructZiggurat(
                Layout(), [InterruptedArmGain()], iterations: 0));
        });
    }

    // D066 - ONCO-CNA-002 R1 (GNU Octave 8.4 on the original GISTIC2 .m files): a 1p profile of
    // 0.5 | 1.5 | 0.5 copy-number units deconstructs into exactly two events - a focal +1.0 amplification over
    // markers 4-6 (arm fraction 0.3, score -0.9241382834507913) sitting on a broad +0.5 amplification of the
    // whole p arm (markers 1-10, fraction 1, score -9.4415314548696951).
    [Test]
    public void DeconstructZiggurat_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.DeconstructZiggurat(Layout(), [InterruptedArmGain()], inputIsLog2: false);

        Assert.That(result.Events, Has.Count.EqualTo(2), "ONCO-CNA-002 R1: event count (Octave)");
        Assert.Multiple(() =>
        {
            Assert.That((result.Events[0].Type, result.Events[0].Sample, result.Events[0].Chromosome,
                    result.Events[0].StartMarker, result.Events[0].EndMarker),
                Is.EqualTo(("Amplification", 0, "1", 4, 6)),
                "ONCO-CNA-002 R1: the focal step is the first event (Octave Qs order)");
            Assert.That((result.Events[0].Amplitude, result.Events[0].StartLevel, result.Events[0].EndLevel),
                Is.EqualTo((1.0, 0.5, 1.5)),
                "ONCO-CNA-002 R1: a +1.0 step from level 0.5 to 1.5 (Octave)");
            Assert.That(result.Events[0].ArmFraction, Is.EqualTo(0.29999999999999999),
                "ONCO-CNA-002 R1: 3 of 10 p-arm markers (GISTIC2 normalize_by_arm_length.m, Octave %.17g)");
            Assert.That(result.Events[0].Score, Is.EqualTo(-0.9241382834507913),
                "ONCO-CNA-002 R1: the focal event score (Octave, bit for bit)");
            Assert.That((result.Events[1].StartMarker, result.Events[1].EndMarker, result.Events[1].Amplitude,
                    result.Events[1].ArmFraction, result.Events[1].Score),
                Is.EqualTo((1, 10, 0.5, 1.0, -9.4415314548696951)),
                "ONCO-CNA-002 R1: the broad +0.5 event over the whole p arm (Octave)");
            Assert.That(result.Events.Select(e => e.ArmLevel), Is.EqualTo(new[] { 0.0, 0.0 }),
                "ONCO-CNA-002 R1: neither event is assigned a broad arm level (add_broad_levels_to_zigg.m)");
        });
    }

    // D066 / ONCO-CNA-002 R1: a second deconstruction iteration does not change this sample's events, as in
    // the Octave run with niters = 2.
    [Test]
    public void DeconstructZiggurat_Binding_SecondIterationIsIdempotentHere()
    {
        var once = OncologyTools.DeconstructZiggurat(Layout(), [InterruptedArmGain()], inputIsLog2: false);
        var twice = OncologyTools.DeconstructZiggurat(
            Layout(), [InterruptedArmGain()], inputIsLog2: false, iterations: 2);

        Assert.That(
            twice.Events.Select(e => (e.StartMarker, e.EndMarker, e.Amplitude, e.ArmFraction, e.Score)),
            Is.EqualTo(once.Events.Select(e => (e.StartMarker, e.EndMarker, e.Amplitude, e.ArmFraction, e.Score))),
            "ONCO-CNA-002 R1: the Octave run gives the same two events at niters 1 and niters 2");
    }

    // D066 / ONCO-CNA-002: an all-neutral cohort deconstructs into no event at all (Octave
    // perform_deconstruction returns empty Q arrays).
    [Test]
    public void DeconstructZiggurat_Binding_AllNeutralCohortHasNoEvent()
    {
        ZigguratSegmentItem[] neutral = [new("1", 1, 20, 0), new("2", 1, 4, 0), new("2", 5, 20, 0)];

        Assert.That(OncologyTools.DeconstructZiggurat(Layout(), [neutral, neutral], inputIsLog2: false).Events,
            Is.Empty,
            "ONCO-CNA-002: a flat profile has no ziggurat event (GISTIC2 perform_deconstruction)");
    }

    // ONCO-CNA-002 R1 dataset: 1p 0.5 | 1.5 | 0.5 in copy-number units above 2, the rest neutral.
    private static ZigguratSegmentItem[] InterruptedArmGain() =>
    [
        new("1", 1, 3, 0.5),
        new("1", 4, 6, 1.5),
        new("1", 7, 10, 0.5),
        new("1", 11, 20, 0),
        new("2", 1, 20, 0),
    ];

    #endregion
}
