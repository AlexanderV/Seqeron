// MCP-ONCO-001 - MCP tool `hrd_loh_score` (delegates to OncologyAnalyzer.CalculateHrdLohScore(IEnumerable<AlleleSpecificSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S119 / D119 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HRD-001 - docs/Evidence/ONCO-HRD-001-Evidence.md, tests/TestSpecs/ONCO-HRD-001.md
// Source: scarHRD calc.hrd.R (reference implementation) - HRD-LOH counts LOH regions with minor == 0 and major != 0 whose length is strictly > 15,000,000 bp and that do not cover the whole chromosome; https://raw.githubusercontent.com/sztup/scarHRD/master/R/calc.hrd.R
// Source: Abkevich et al. (2012), Br J Cancer 107(10):1776-1782 - number of intermediate-size LOH regions; https://doi.org/10.1038/bjc.2012.451
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class HrdLohScoreTests
{
    #region hrd_loh_score

    // S119 - schema: the segment list is required; an empty list scores 0; invalid segments are rejected.
    [Test]
    public void HrdLohScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.HrdLohScore(SevenSegmentDataset()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.HrdLohScore(null!));
            Assert.That(OncologyTools.HrdLohScore(Array.Empty<AlleleSpecificSegmentItem>()).Score, Is.EqualTo(0),
                "no segment, no LOH region (ONCO-LOH-001 S2)");
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdLohScore(
                new[] { new AlleleSpecificSegmentItem("chr1", 100, 50, 1, 0) }));
        });
    }

    // D119 - ONCO-LOH-001 M1: over the synthetic 7-segment dataset exactly one region satisfies the
    // scarHRD calc.hrd rule (minor == 0, major != 0, length > 15 Mb, not whole-chromosome) -> score 1.
    [Test]
    public void HrdLohScore_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.HrdLohScore(SevenSegmentDataset()).Score, Is.EqualTo(1),
            "ONCO-LOH-001 M1: only the chr1 20 Mb LOH segment qualifies (scarHRD calc.hrd.R)");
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
