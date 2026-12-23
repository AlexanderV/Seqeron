// MCP-ONCO-001 - MCP tool `build_battenberg_segments` (delegates to OncologyAnalyzer.BuildBattenbergSegments(IReadOnlyList<PhasedBafSegmentedSnp>, IReadOnlyList<LogRProbe>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 110; naming rule 7 - the segmented SNPs and the segments travel JSON in, JSON out between the chain's tools)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S021 / D021 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F40), tests/TestSpecs/ONCO-ASCAT-001.md section 14 (track t1)
// Source: Wedge-lab/battenberg master (57a8f7e) R/fitcopynumber.R determine_copynumber - the segments it works on are
//   the runs of equal BAFseg within a chromosome; each segment's LogR is the mean of the logR probes inside it, with
//   is.na and infinite probes dropped (is.na(LogR) giving 0), and BAFke is the segment's phased BAFs;
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// The segment extents and logR levels below were printed with %.17g from that ORIGINAL R code sourced verbatim in
// R 4.3.3 on track t1 (ONCO-ASCAT-001 section 14), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class BuildBattenbergSegmentsTests
{
    #region build_battenberg_segments

    // S021 - schema: the segmented SNPs and the logR probes are both required, and a phased BAF or a BAFseg outside
    // [0, 1] is rejected.
    [Test]
    public void BuildBattenbergSegments_Schema_ValidatesCorrectly()
    {
        var rows = OncologyTools.SegmentPhasedBaf(PhasedBafTrackData.Track1());

        Assert.DoesNotThrow(() => OncologyTools.BuildBattenbergSegments(rows, PhasedBafTrackData.LogRTrack(rows)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BuildBattenbergSegments(
                null!, Array.Empty<LogRProbeItem>()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BuildBattenbergSegments(rows, null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.BuildBattenbergSegments(
                [new PhasedBafSegmentedSnpItem("1", 1, 0.5, 0.5, 1.5)], Array.Empty<LogRProbeItem>()),
                "ONCO-ASCAT-001: a segmented BAF is a fraction in [0, 1]");
        });
    }

    // D021 - ONCO-ASCAT-001 track t1 (determine_copynumber's segment construction run in R 4.3.3): the three BAFseg
    // runs become three segments, 2000-101000, 102000-201000 and 202000-301000, with 100 SNPs each and the logR means
    // -0.00029999999999999997, 0.15010000000000001119 and -0.19950000000000001066; an infinite probe is dropped.
    [Test]
    public void BuildBattenbergSegments_Binding_InvokesSuccessfully()
    {
        var rows = OncologyTools.SegmentPhasedBaf(PhasedBafTrackData.Track1());
        LogRProbeItem[] logR =
        [
            .. PhasedBafTrackData.LogRTrack(rows),
            new LogRProbeItem("1", 150_500, double.PositiveInfinity), // dropped by Battenberg's !is.infinite filter
        ];

        var segments = OncologyTools.BuildBattenbergSegments(rows, logR);

        Assert.That(segments, Has.Count.EqualTo(3),
            "ONCO-ASCAT-001 t1: one segment per BAFseg run (determine_copynumber in R)");
        Assert.Multiple(() =>
        {
            Assert.That(
                segments.Select(s => (s.Segment.Chromosome, s.Segment.Start, s.Segment.End, s.Segment.LocusCount)),
                Is.EqualTo(new[]
                {
                    ("1", 2_000L, 101_000L, 100), ("1", 102_000L, 201_000L, 100), ("1", 202_000L, 301_000L, 100),
                }),
                "ONCO-ASCAT-001 t1: the segment extents and SNP counts (determine_copynumber in R)");
            Assert.That(segments[0].Segment.MeanLogR, Is.EqualTo(-0.00029999999999999997).Within(1e-12),
                "ONCO-ASCAT-001 t1: LogR of segment 1 (determine_copynumber in R)");
            Assert.That(segments[1].Segment.MeanLogR, Is.EqualTo(0.15010000000000001119).Within(1e-12),
                "ONCO-ASCAT-001 t1: LogR of segment 2 - the infinite probe inside it is dropped (R 4.3.3)");
            Assert.That(segments[2].Segment.MeanLogR, Is.EqualTo(-0.19950000000000001066).Within(1e-12),
                "ONCO-ASCAT-001 t1: LogR of segment 3 (determine_copynumber in R)");
            Assert.That(segments[0].PhasedSnpBafs, Has.Count.EqualTo(100),
                "ONCO-ASCAT-001 t1: BAFke is the segment's phased BAFs (determine_copynumber in R)");
        });
    }

    // D021 / ONCO-ASCAT-001 (F40): a chromosome change always starts a new segment even at an unchanged BAFseg, a
    // segment with no usable logR probe gets logR 0 (R's is.na(LogR) branch), and BAFke is the phased BAFs.
    [Test]
    public void BuildBattenbergSegments_Binding_ChromosomeChangeAndMissingLogR()
    {
        PhasedBafSegmentedSnpItem[] rows =
        [
            new("1", 100, 0.6, 0.6, 0.65),
            new("1", 200, 0.3, 0.7, 0.65),
            new("2", 300, 0.7, 0.7, 0.65),
        ];

        var segments = OncologyTools.BuildBattenbergSegments(rows, [new LogRProbeItem("1", 150, double.NaN)]);

        Assert.That(segments, Has.Count.EqualTo(2),
            "ONCO-ASCAT-001 F40: the chromosome change starts a new segment (determine_copynumber in R)");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].Segment.MeanLogR, Is.EqualTo(0.0),
                "ONCO-ASCAT-001 F40: is.na(LogR) gives 0 (determine_copynumber in R)");
            Assert.That(segments[0].PhasedSnpBafs, Is.EqualTo(new[] { 0.6, 0.7 }),
                "ONCO-ASCAT-001 F40: BAFke = BAFphased, not the mirrored BAF (determine_copynumber in R)");
            Assert.That(
                (segments[0].Segment.Start, segments[0].Segment.End, segments[0].Segment.LocusCount),
                Is.EqualTo((100L, 200L, 2)),
                "ONCO-ASCAT-001 F40: the segment spans its own SNPs (determine_copynumber in R)");
        });
    }

    #endregion
}
