// MCP-ONCO-001 - MCP tool `loh_fraction` (delegates to OncologyAnalyzer.CalculateLOHFraction(IEnumerable<AlleleSpecificSegment>, string[, bool]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S147 / D147 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-LOH-001 - docs/Evidence/ONCO-LOH-001-Evidence.md, tests/TestSpecs/ONCO-LOH-001.md
// Source: scarHRD calc.hrd.R (reference implementation) - HRD-LOH counts LOH regions with minor == 0 and major != 0 whose length is strictly > 15,000,000 bp and that do not cover the whole chromosome; https://raw.githubusercontent.com/sztup/scarHRD/master/R/calc.hrd.R
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class LohFractionTests
{
    #region loh_fraction

    // S147 - schema: the segment list and the chromosome name are required; a chromosome that is absent
    // from the segments has no covered length and therefore fraction 0 (ONCO-LOH-001 S5).
    [Test]
    public void LohFraction_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.LohFraction(Segments(), "chr1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.LohFraction(null!, "chr1"));
            Assert.Throws<ArgumentException>(() => OncologyTools.LohFraction(Segments(), ""));
            Assert.That(OncologyTools.LohFraction(Segments(), "chrX").LohFraction, Is.EqualTo(0.0),
                "ONCO-LOH-001 S5: an unknown chromosome has no covered length");
        });
    }

    // D147 - ONCO-LOH-001 M8: chr1 = (0-20 Mb, minor 0) + (20-60 Mb, minor 1) -> LOH 20 Mb of 60 Mb
    // covered = 0.3333333333 (length-weighted fraction).
    [Test]
    public void LohFraction_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.LohFraction(Segments(), "chr1").LohFraction,
                Is.EqualTo(20_000_000.0 / 60_000_000.0).Within(1e-10),
                "ONCO-LOH-001 M8: 20 Mb LOH of 60 Mb covered = 1/3");
            Assert.That(OncologyTools.LohFraction(Segments(), "chr2").LohFraction, Is.EqualTo(0.0).Within(1e-10),
                "ONCO-LOH-001 M9: a single heterozygous-retained segment has no LOH");
            Assert.That(OncologyTools.LohFraction(Segments(), "chr3").LohFraction, Is.EqualTo(1.0).Within(1e-10),
                "ONCO-LOH-001 M10: a chromosome fully under LOH has fraction 1.0");
        });
    }

    // ONCO-LOH-001 Evidence "per-chromosome LOH fraction" dataset.
    private static AlleleSpecificSegmentItem[] Segments() =>
    [
        new("chr1", 0, 20_000_000, 1, 0),
        new("chr1", 20_000_000, 60_000_000, 1, 1),
        new("chr2", 0, 50_000_000, 1, 1),
        new("chr3", 0, 40_000_000, 1, 0),
    ];

    #endregion
}
