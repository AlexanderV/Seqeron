// MCP-ONCO-001 - MCP tool `hrd_lst_score` (delegates to OncologyAnalyzer.CalculateHrdLstScore(IEnumerable<AlleleSpecificSegment>, ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S120 / D120 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HRD-001 - docs/Evidence/ONCO-HRD-001-Evidence.md, tests/TestSpecs/ONCO-HRD-001.md M18-M21
// Source: Popova et al. (2012), Cancer Res 72(21):5454-5462 - a large-scale state transition (LST) is a break
//   between two adjacent regions of at least 10 Mb, after smoothing out segments shorter than 3 Mb;
//   https://doi.org/10.1158/0008-5472.CAN-12-1470
// Source: scarHRD `calc.lst` (reference implementation): the < 3 Mb segments are removed iteratively and the
//   neighbours re-merged, then a break is counted only when BOTH flanking regions are >= 10 Mb and lie on the
//   same chromosome arm; https://github.com/sztup/scarHRD
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class HrdLstScoreTests
{
    #region hrd_lst_score

    // S120 - schema: the segment list is required (an empty list scores 0), coordinates must not be
    // inverted, allele copy numbers are non-negative and the genome name is one of the known enum names.
    [Test]
    public void HrdLstScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.HrdLstScore(TwoLargeArmSegments()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.HrdLstScore(null!));
            Assert.That(OncologyTools.HrdLstScore(Array.Empty<AlleleSpecificSegmentItem>()).Score, Is.EqualTo(0),
                "no segment is no large-scale state transition (scarHRD calc.lst)");
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdLstScore(
                [new AlleleSpecificSegmentItem("chr1", 100, 50, 2, 1)]), "an inverted segment is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdLstScore(
                [new AlleleSpecificSegmentItem("chr1", 0, 50_000_000, -1, 0)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdLstScore(TwoLargeArmSegments(), genome: "GRCh99"));
        });
    }

    // D120 - ONCO-HRD-001 M18: two adjacent 40 Mb p-arm segments of different allele state (so they are not
    // merged) separated by less than 3 Mb form exactly one large-scale state transition
    // (Popova et al. 2012; scarHRD calc.lst).
    [Test]
    public void HrdLstScore_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.HrdLstScore(TwoLargeArmSegments()).Score, Is.EqualTo(1),
            "ONCO-HRD-001 M18: both flanking regions are >= 10 Mb on the same arm => LST = 1 (Popova et al. 2012)");
    }

    // D120 / ONCO-HRD-001 M19, M20, M21: a neighbour below 10 Mb breaks the pair, a segment below 3 Mb is
    // smoothed away and exposes the transition behind it, and a chromosome with a single segment has no
    // transition at all.
    [Test]
    public void HrdLstScore_Binding_SizeRulesOfTheTransitionCount()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.HrdLstScore(
                [
                    new AlleleSpecificSegmentItem("1", 0, 40_000_000, 2, 1),
                    new AlleleSpecificSegmentItem("1", 40_000_000, 45_000_000, 1, 1),
                    new AlleleSpecificSegmentItem("1", 45_000_000, 110_000_000, 3, 1),
                ]).Score,
                Is.EqualTo(0),
                "ONCO-HRD-001 M19: the 5 Mb middle segment is neither smoothed (>= 3 Mb) nor large (< 10 Mb), " +
                "so no pair has both sides >= 10 Mb (Popova et al. 2012)");
            Assert.That(OncologyTools.HrdLstScore(
                [
                    new AlleleSpecificSegmentItem("1", 0, 40_000_000, 2, 1),
                    new AlleleSpecificSegmentItem("1", 40_000_000, 42_000_000, 4, 0),
                    new AlleleSpecificSegmentItem("1", 42_000_000, 90_000_000, 1, 1),
                ]).Score,
                Is.EqualTo(1),
                "ONCO-HRD-001 M20: the 2 Mb segment is smoothed out (< 3 Mb), leaving two adjacent >= 10 Mb " +
                "regions (scarHRD calc.lst)");
            Assert.That(OncologyTools.HrdLstScore(
                [new AlleleSpecificSegmentItem("1", 0, 80_000_000, 2, 1)]).Score,
                Is.EqualTo(0),
                "ONCO-HRD-001 M21: a chromosome with fewer than two segments has no transition (scarHRD)");
        });
    }

    // ONCO-HRD-001 M18 dataset.
    private static AlleleSpecificSegmentItem[] TwoLargeArmSegments() =>
    [
        new("1", 0, 40_000_000, 2, 1),
        new("1", 40_000_000, 80_000_000, 1, 1),
    ];

    #endregion
}
