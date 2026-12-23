// MCP-ONCO-001 - MCP tool `is_homozygous_deletion` (delegates to OncologyAnalyzer.IsHomozygousDeletion(in CopyNumberArmSegment, IReadOnlyList<double>?, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S139 / D139 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-003 - docs/Evidence/ONCO-CNA-003-Evidence.md, tests/TestSpecs/ONCO-CNA-003.md
// Source: Cheng et al. (2017), pan-cancer homozygous deletions, Nat Commun 8:1221 (CN 0) and the cBioPortal discrete copy-number encoding (-2 = deep deletion); https://pmc.ncbi.nlm.nih.gov/articles/PMC5663922/
// Source: CNVkit cnvlib/call.py (reference implementation, opened in Evidence S7): _log2_ratio_to_absolute_pure computes ncopies = ref_copies * 2**log2_ratio; absolute_threshold uses DEL(0) <= -1.1, LOSS(1) <= -0.25, GAIN(3) > +0.2, AMP(4) > +0.7; https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsHomozygousDeletionTests
{
    #region is_homozygous_deletion

    // S139 - schema: the segment is required and validated; thresholds must be ascending.
    [Test]
    public void IsHomozygousDeletion_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsHomozygousDeletion(Segment(-2.0)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsHomozygousDeletion(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IsHomozygousDeletion(
                Segment(-2.0), thresholds: new[] { 0.2, -1.1 }));
        });
    }

    // D139 - ONCO-CNA-003 M1/M2: log2 -2.0 is CN 0 (homozygous deletion), log2 -0.5 is CN 1 (single-copy
    // loss) and is not reported.
    [Test]
    public void IsHomozygousDeletion_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsHomozygousDeletion(Segment(-2.0)).IsHomozygousDeletion, Is.True,
                "ONCO-CNA-003 M1: CNVkit <= -1.1 -> CN 0 (Cheng et al. 2017: homozygous deletion)");
            Assert.That(OncologyTools.IsHomozygousDeletion(Segment(-0.5)).IsHomozygousDeletion, Is.False,
                "ONCO-CNA-003 M2: CN 1 is a single-copy loss, not a homozygous deletion");
        });
    }

    private static CopyNumberArmSegmentItem Segment(double log2Ratio) =>
        new("9p", 0, 500_000, 1_000_000, log2Ratio);

    #endregion
}
