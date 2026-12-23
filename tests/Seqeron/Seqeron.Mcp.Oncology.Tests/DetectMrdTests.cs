// MCP-ONCO-001 - MCP tool `detect_mrd` (delegates to OncologyAnalyzer.DetectMRD(IEnumerable<TumorMarker>, int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S074 / D074 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md
// Source: Reinert et al. (2019), JAMA Oncol 5(8):1124-1131 and the Natera Signatera analytical-validation white paper - a tumour-informed panel is MRD-positive when at least the positivity threshold of tracked variants is detected with at least the minimum number of supporting reads; https://pubmed.ncbi.nlm.nih.gov/31070691/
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
public sealed class DetectMrdTests
{
    #region detect_mrd

    // S074 - schema: the marker list is required, the positivity threshold and the minimum number of
    // supporting reads are positive, and the read counts of each marker are validated.
    [Test]
    public void DetectMrd_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectMrd(Markers()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectMrd(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectMrd(Markers(), positivityThreshold: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectMrd(Markers(), minSupportingReads: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.DetectMrd(new[]
            {
                new TumorMarkerItem("chr1", 100, "A", "T", 200, 100),
            }), "more plasma alt reads than total reads is impossible");
        });
    }

    // D074 - ONCO-MRD-001 M1: three tracked markers of which two carry supporting plasma reads -> the
    // sample is MRD-positive with two detected variants (Reinert et al. 2019 / Signatera rule).
    [Test]
    public void DetectMrd_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.DetectMrd(Markers());

        Assert.Multiple(() =>
        {
            Assert.That(result.Status, Is.EqualTo("Positive"),
                "ONCO-MRD-001 M1: two detected variants reach the positivity threshold (Reinert et al. 2019)");
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2), "ONCO-MRD-001 M1");
            Assert.That(result.TrackedVariantCount, Is.EqualTo(3), "ONCO-MRD-001 M1: three tracked markers");
        });
    }

    private static TumorMarkerItem[] Markers() =>
    [
        new("chr1", 100, "A", "T", 5, 10_000),
        new("chr2", 200, "C", "G", 4, 10_000),
        new("chr3", 300, "G", "A", 0, 10_000),
    ];

    #endregion
}
