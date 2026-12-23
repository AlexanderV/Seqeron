// MCP-ONCO-001 - MCP tool `estimate_tumor_ploidy` (delegates to OncologyAnalyzer.EstimatePloidy(IEnumerable<AlleleSpecificSegment>[, IEnumerable<int>]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S090 / D090 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PLOIDY-001 - docs/Evidence/ONCO-PLOIDY-001-Evidence.md, tests/TestSpecs/ONCO-PLOIDY-001.md
// Source: Patchwork (Genome Biology) - ploidy is the length-weighted mean total copy number over the segments; https://pmc.ncbi.nlm.nih.gov/articles/PMC4053982/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimateTumorPloidyTests
{
    #region estimate_tumor_ploidy

    // S090 - schema: the segment list is required; a probe-count list, when given, must have one entry
    // per segment; copy numbers are non-negative and start < end.
    [Test]
    public void EstimateTumorPloidy_Schema_ValidatesCorrectly()
    {
        var segments = Segments();

        Assert.DoesNotThrow(() => OncologyTools.EstimateTumorPloidy(segments));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateTumorPloidy(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateTumorPloidy(segments, new[] { 1 }),
                "one probe count per segment or none at all");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateTumorPloidy(
                new[] { new AlleleSpecificSegmentItem("chr1", 100, 100, 1, 1) }),
                "an empty interval is not a segment");
        });
    }

    // D090 - ONCO-PLOIDY-001 M1: total copy number 2 (1+1) over 100 Mb, 4 (2+2) over 100 Mb and 3 (2+1)
    // over 50 Mb -> length-weighted mean (2*100 + 4*100 + 3*50) / 250 = 750 / 250 = 3.0.
    [Test]
    public void EstimateTumorPloidy_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.EstimateTumorPloidy(Segments()).Ploidy, Is.EqualTo(3.0).Within(1e-10),
            "ONCO-PLOIDY-001 M1: length-weighted mean total copy number 750/250 = 3.0 (Patchwork definition)");
    }

    private static AlleleSpecificSegmentItem[] Segments() =>
    [
        new("chr1", 0, 100_000_000, 1, 1),
        new("chr2", 0, 100_000_000, 2, 2),
        new("chr3", 0, 50_000_000, 2, 1),
    ];

    #endregion
}
