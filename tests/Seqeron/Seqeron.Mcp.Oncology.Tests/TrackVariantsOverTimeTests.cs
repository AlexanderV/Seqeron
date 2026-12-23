// MCP-ONCO-001 - MCP tool `track_variants_over_time` (delegates to OncologyAnalyzer.TrackVariantsOverTime(IEnumerable<IEnumerable<TumorMarker>>, int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S185 / D185 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M8 / S4 (INV-5)
// Source: Reinert et al. (2019), JAMA Oncol 5(8):1124-1131 - serial post-operative plasma samples are each
//   called with the >= 2 tracked-variant rule and the earliest positive timepoint marks molecular relapse;
//   https://pubmed.ncbi.nlm.nih.gov/31070691/ (DOI:10.1001/jamaoncol.2019.0528)
// Source: quoted positivity rule, PMC9265001 Table 1 (tumour-informed ctDNA MRD review).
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
public sealed class TrackVariantsOverTimeTests
{
    #region track_variants_over_time

    // S185 - schema: the timepoint series is required, the positivity threshold and the minimum number of
    // supporting reads are positive and genome equivalents are non-negative.
    [Test]
    public void TrackVariantsOverTime_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.TrackVariantsOverTime(RisingTimeline()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.TrackVariantsOverTime(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.TrackVariantsOverTime(RisingTimeline(), positivityThreshold: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.TrackVariantsOverTime(RisingTimeline(), minSupportingReads: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.TrackVariantsOverTime(RisingTimeline(), genomeEquivalents: -1));
        });
    }

    // D185 - ONCO-MRD-001 M8: four timepoints with 0, 1, 2 and 3 detected variants are called
    // negative, negative, positive, positive and the first positive timepoint is index 2
    // (Reinert et al. 2019 serial monitoring with the >= 2 rule).
    [Test]
    public void TrackVariantsOverTime_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.TrackVariantsOverTime(RisingTimeline());

        Assert.That(result.Timepoints, Has.Count.EqualTo(4), "ONCO-MRD-001 M8: four timepoints in input order");
        Assert.Multiple(() =>
        {
            Assert.That(result.Timepoints[0].Result.Status, Is.EqualTo("Negative"),
                "ONCO-MRD-001 M8: t0 has 0 detected variants (Reinert et al. 2019)");
            Assert.That(result.Timepoints[1].Result.Status, Is.EqualTo("Negative"),
                "ONCO-MRD-001 M8: t1 has 1 detected variant, below the >= 2 rule (PMC9265001 Table 1)");
            Assert.That(result.Timepoints[2].Result.Status, Is.EqualTo("Positive"),
                "ONCO-MRD-001 M8: t2 reaches 2 detected variants");
            Assert.That(result.Timepoints[3].Result.Status, Is.EqualTo("Positive"),
                "ONCO-MRD-001 M8: t3 has 3 detected variants");
            Assert.That(result.FirstPositiveIndex, Is.EqualTo(2),
                "ONCO-MRD-001 M8: the earliest MRD-positive timepoint is index 2");
        });
    }

    // D185 / ONCO-MRD-001 S4: a timeline that never reaches the positivity threshold reports -1 as the
    // first positive index (no molecular relapse observed).
    [Test]
    public void TrackVariantsOverTime_Binding_AllNegativeTimelineReportsMinusOne()
    {
        var timeline = new[]
        {
            new[] { Marker(0, 200), Marker(0, 200) },
            new[] { Marker(3, 200), Marker(0, 200) },
        };

        Assert.That(OncologyTools.TrackVariantsOverTime(timeline).FirstPositiveIndex, Is.EqualTo(-1),
            "ONCO-MRD-001 S4: no timepoint reaches 2 detected variants => no positive timepoint");
    }

    private static TumorMarkerItem[][] RisingTimeline() =>
    [
        [Marker(0, 200), Marker(0, 200), Marker(0, 200)],
        [Marker(4, 200), Marker(0, 200), Marker(0, 200)],
        [Marker(4, 200), Marker(3, 200), Marker(0, 200)],
        [Marker(4, 200), Marker(3, 200), Marker(2, 200)],
    ];

    private static TumorMarkerItem Marker(int altReads, int totalReads) =>
        new("chr1", 100, "A", "T", altReads, totalReads);

    #endregion
}
