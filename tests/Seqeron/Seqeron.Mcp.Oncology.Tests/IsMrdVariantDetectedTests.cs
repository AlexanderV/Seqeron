// MCP-ONCO-001 - MCP tool `is_mrd_variant_detected` (delegates to OncologyAnalyzer.IsVariantDetected(TumorMarker, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S141 / D141 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md S3 (assumption 1 of that unit)
// Source: Wan et al. (2020), Sci Transl Med 12(548):eaaz8084 - a tracked locus counts as detected when it
//   carries at least the minimum number of supporting mutant reads; the Natera Signatera white paper and
//   Reinert et al. (2019), JAMA Oncol 5(8):1124-1131 apply the >= 2 loci rule on top of this per-locus call;
//   https://www.science.org/doi/10.1126/scitranslmed.aaz8084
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
public sealed class IsMrdVariantDetectedTests
{
    #region is_mrd_variant_detected

    // S141 - schema: the marker is required, its read counts are consistent and the minimum number of
    // supporting reads is at least 1 (zero would call every locus detected).
    [Test]
    public void IsMrdVariantDetected_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsMrdVariantDetected(Marker(1, 200)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsMrdVariantDetected(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.IsMrdVariantDetected(Marker(1, 200), minSupportingReads: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.IsMrdVariantDetected(Marker(300, 200)),
                "more plasma alt reads than total reads is impossible");
        });
    }

    // D141 - ONCO-MRD-001 S3 / per-locus rule: with the default cut-off of one supporting read, one alt
    // read is detected and none is not; at a cut-off of three the boundary is inclusive (3 detected,
    // 2 not).
    [Test]
    public void IsMrdVariantDetected_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsMrdVariantDetected(Marker(1, 200)).IsDetected, Is.True,
                "ONCO-MRD-001: 1 alt read reaches the default minimum of 1 supporting read (Wan et al. 2020)");
            Assert.That(OncologyTools.IsMrdVariantDetected(Marker(0, 200)).IsDetected, Is.False,
                "ONCO-MRD-001: no alt read is not a detected locus");
            Assert.That(OncologyTools.IsMrdVariantDetected(Marker(3, 200), minSupportingReads: 3).IsDetected, Is.True,
                "ONCO-MRD-001 S3: the supporting-read cut-off is inclusive (alt 3 >= 3)");
            Assert.That(OncologyTools.IsMrdVariantDetected(Marker(2, 200), minSupportingReads: 3).IsDetected, Is.False,
                "ONCO-MRD-001 S3: 2 alt reads stay below a cut-off of 3");
        });
    }

    private static TumorMarkerItem Marker(int altReads, int totalReads) =>
        new("chr1", 100, "A", "T", altReads, totalReads);

    #endregion
}
