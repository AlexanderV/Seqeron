// MCP-ONCO-001 - MCP tool `detect_hrd` (delegates to OncologyAnalyzer.DetectHRD(IEnumerable<AlleleSpecificSegment>, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S071 / D071 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HRD-001 - docs/Evidence/ONCO-HRD-001-Evidence.md, tests/TestSpecs/ONCO-HRD-001.md
// Source: Telli et al. (2016), Clin Cancer Res 22(15):3764-3773 - HRD score is the unweighted sum LOH + TAI + LST, high at the published cut-off of 42; https://pubmed.ncbi.nlm.nih.gov/26957554/ (the >42 vs >=42 inequality is unresolved between sources, Evidence OQ-3, so these tests stay far from 42)
// Source: scarHRD calc.hrd.R (reference implementation) - HRD-LOH counts LOH regions with minor == 0 and major != 0 whose length is strictly > 15,000,000 bp and that do not cover the whole chromosome; https://raw.githubusercontent.com/sztup/scarHRD/master/R/calc.hrd.R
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
public sealed class DetectHrdTests
{
    #region detect_hrd

    // S071 - schema: the segment list is required, TAI and LST counts are non-negative, segments are
    // validated (start < end, copy numbers >= 0) and overlapping segments are rejected.
    [Test]
    public void DetectHrd_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectHrd(SevenSegmentDataset(), 4, 3));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectHrd(null!, 4, 3));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectHrd(SevenSegmentDataset(), -1, 3));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectHrd(
                new[] { new AlleleSpecificSegmentItem("chr1", 0, 0, 1, 0) }, 4, 3));
        });
    }

    // D071 - ONCO-HRD-001 M11 (two-path consistency) over the ONCO-LOH-001 7-segment dataset: the LOH
    // component of that dataset is 1 (scarHRD calc.hrd), so the score is 1 + 4 + 3 = 8 and the status is
    // HRD-negative; the segment path and the component path agree.
    [Test]
    public void DetectHrd_Binding_InvokesSuccessfully()
    {
        var fromSegments = OncologyTools.DetectHrd(SevenSegmentDataset(), 4, 3);
        var fromComponents = OncologyTools.DetectHrdFromComponents(new HrdComponentsItem(1, 4, 3));

        Assert.Multiple(() =>
        {
            Assert.That(fromSegments.Components.Loh, Is.EqualTo(1),
                "ONCO-LOH-001 M1: the 7-segment dataset has exactly one counted LOH region (scarHRD calc.hrd)");
            Assert.That(fromSegments.Score, Is.EqualTo(8),
                "ONCO-HRD-001 M11: 1 + 4 + 3 = 8 (Telli et al. 2016 unweighted sum)");
            Assert.That(fromSegments.Status, Is.EqualTo("HrdNegative"),
                "ONCO-HRD-001 M11: 8 is well below the Telli 2016 cut-off of 42");
            Assert.That(fromSegments.Score, Is.EqualTo(fromComponents.Score),
                "ONCO-HRD-001 M11: the two paths through DetectHRD agree");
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
