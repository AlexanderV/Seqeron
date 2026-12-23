// MCP-ONCO-001 - MCP tool `detect_loh` (delegates to OncologyAnalyzer.DetectLOH(IEnumerable<AlleleSpecificSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S073 / D073 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-LOH-001 - docs/Evidence/ONCO-LOH-001-Evidence.md, tests/TestSpecs/ONCO-LOH-001.md
// Source: scarHRD calc.hrd.R (reference implementation) - HRD-LOH counts LOH regions with minor == 0 and major != 0 whose length is strictly > 15,000,000 bp and that do not cover the whole chromosome; https://raw.githubusercontent.com/sztup/scarHRD/master/R/calc.hrd.R
// Source: Abkevich et al. (2012), Br J Cancer 107(10):1776-1782 - number of intermediate-size LOH regions; https://doi.org/10.1038/bjc.2012.451
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectLohTests
{
    #region detect_loh

    // S073 - schema: the segment list is required; overlapping segments on one chromosome are rejected
    // (a segmentation is a partition - ONCO-LOH-001 M12).
    [Test]
    public void DetectLoh_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectLoh(SevenSegmentDataset()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectLoh(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectLoh(new[]
            {
                new AlleleSpecificSegmentItem("chr1", 0, 20_000_000, 1, 0),
                new AlleleSpecificSegmentItem("chr1", 10_000_000, 30_000_000, 1, 0),
            }), "ONCO-LOH-001 M12: overlapping segments are rejected");
        });
    }

    // D073 - ONCO-LOH-001 M1 and C2: the 7-segment dataset yields score 1 and the returned region is the
    // chr1 0-20 Mb LOH segment (scarHRD calc.hrd.R).
    [Test]
    public void DetectLoh_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.DetectLoh(SevenSegmentDataset());

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(1),
                "ONCO-LOH-001 M1: one counted LOH region in the 7-segment dataset");
            Assert.That(result.Regions, Has.Count.EqualTo(1), "ONCO-LOH-001 C2: one region payload");
            Assert.That((result.Regions[0].Chromosome, result.Regions[0].Start, result.Regions[0].End),
                Is.EqualTo(("chr1", 0L, 20_000_000L)),
                "ONCO-LOH-001 C2: the region is the counted chr1 segment");
            Assert.That(result.Regions[0].Length, Is.EqualTo(20_000_000L),
                "ONCO-LOH-001: length = end - start (scarHRD calc.hrd.R)");
        });
    }

    // ONCO-LOH-001 Evidence "Test Datasets" - the synthetic 7-segment dataset (scarHRD calc.hrd rule).
    // Only the chr1 20 Mb LOH segment qualifies: minor = 0, major != 0, length > 15 Mb, and chr1 also
    // carries a non-LOH segment so the region is not whole-chromosome LOH.
    private static AlleleSpecificSegmentItem[] SevenSegmentDataset() =>
    [
        new("chr1", 0, 20_000_000, 1, 0),           // counted
        new("chr1", 20_000_000, 60_000_000, 1, 1),  // minor != 0 (het retained)
        new("chr2", 0, 10_000_000, 2, 0),           // LOH but length <= 15 Mb
        new("chr3", 0, 16_000_000, 1, 0),           // whole chr3 under LOH -> excluded
        new("chr4", 0, 30_000_000, 0, 0),           // homozygous deletion (major = 0)
        new("chr5", 0, 15_000_000, 1, 0),           // length exactly 15 Mb -> not > 15 Mb
        new("chr5", 15_000_000, 50_000_000, 1, 1),  // minor != 0
    ];

    #endregion
}
