// MCP-ONCO-001 - MCP tool `hrd_tai_score` (delegates to OncologyAnalyzer.CalculateHrdTaiScore(IEnumerable<AlleleSpecificSegment>, ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S122 / D122 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HRD-001 - docs/Evidence/ONCO-HRD-001-Evidence.md, tests/TestSpecs/ONCO-HRD-001.md M13-M17, S7-S9
// Source: Birkbak et al. (2012), Cancer Discov 2(4):366-375 - telomeric allelic imbalance (TAI) counts the
//   allelic-imbalance regions that extend to a sub-telomere WITHOUT crossing the centromere;
//   https://doi.org/10.1158/2159-8290.CD-11-0206
// Source: scarHRD `calc.ai_new` (reference implementation): segments shorter than 1 Mb are dropped first;
//   a terminal imbalanced segment is telomeric only when it stays on one side of the centromere (AI = 2),
//   an interstitial one is not telomeric, and a whole-chromosome imbalance is AI = 3;
//   https://github.com/sztup/scarHRD
// Source: UCSC cytoBand `acen` rows (GRCh38 chr1 centromere 121,700,000-125,100,000; GRCh37 chr1 centromere
//   end 128,900,000), the centromere table the rule is evaluated against.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class HrdTaiScoreTests
{
    // GRCh38 chr1 centromere (UCSC cytoBand acen).
    private const long Chr1CentromereStart = 121_700_000L;

    #region hrd_tai_score

    // S122 - schema: the segment list is required (an empty list scores 0), coordinates must not be
    // inverted, allele copy numbers are non-negative and the genome name is one of the known enum names.
    [Test]
    public void HrdTaiScore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.HrdTaiScore(BothArmsImbalanced()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.HrdTaiScore(null!));
            Assert.That(OncologyTools.HrdTaiScore(Array.Empty<AlleleSpecificSegmentItem>()).Score, Is.EqualTo(0),
                "no segment is no telomeric allelic imbalance (scarHRD calc.ai_new)");
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdTaiScore(
                [new AlleleSpecificSegmentItem("chr1", 100, 50, 2, 1)]), "an inverted segment is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdTaiScore(
                [new AlleleSpecificSegmentItem("chr1", 0, 50_000_000, 1, -1)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.HrdTaiScore(
                BothArmsImbalanced(), genome: "GRCh99"), "the reference genome must be a known enum name");
        });
    }

    // D122 - ONCO-HRD-001 M13: a chromosome whose first segment is imbalanced and ends before the centromere
    // and whose last segment is imbalanced and starts after it carries one p-telomeric and one q-telomeric
    // event -> TAI = 2 (Birkbak et al. 2012; scarHRD calc.ai_new).
    [Test]
    public void HrdTaiScore_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.HrdTaiScore(BothArmsImbalanced()).Score, Is.EqualTo(2),
            "ONCO-HRD-001 M13: both terminal imbalanced segments reach a sub-telomere without crossing the " +
            "centromere (Birkbak et al. 2012)");
    }

    // D122 / ONCO-HRD-001 M14, M15, M16: an interstitial imbalance is not telomeric, a terminal imbalanced
    // segment whose end crosses the centromere start is not telomeric (the scarHRD condition is strict), and
    // a single imbalanced segment spanning the chromosome is whole-chromosome AI, never telomeric.
    [Test]
    public void HrdTaiScore_Binding_NonTelomericImbalancesAreNotCounted()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.HrdTaiScore(
                [
                    new AlleleSpecificSegmentItem("1", 0, 50_000_000, 1, 1),
                    new AlleleSpecificSegmentItem("1", 50_000_000, 110_000_000, 3, 1),
                    new AlleleSpecificSegmentItem("1", 130_000_000, 248_956_422, 1, 1),
                ]).Score,
                Is.EqualTo(0),
                "ONCO-HRD-001 M14: an interstitial imbalance is interstitial AI, not telomeric (scarHRD calc.ai_new)");
            Assert.That(OncologyTools.HrdTaiScore(
                [
                    new AlleleSpecificSegmentItem("1", 0, 122_000_000, 2, 1),
                    new AlleleSpecificSegmentItem("1", 122_000_000, 248_956_422, 1, 1),
                ]).Score,
                Is.EqualTo(0),
                "ONCO-HRD-001 M15: a terminal imbalance whose end reaches the centromere start crosses it " +
                "(Birkbak et al. 2012: must not cross the centromere)");
            Assert.That(OncologyTools.HrdTaiScore(
                [new AlleleSpecificSegmentItem("1", 0, 248_956_422, 2, 1)]).Score,
                Is.EqualTo(0),
                "ONCO-HRD-001 M16: a single imbalanced segment is whole-chromosome AI (scarHRD AI = 3)");
        });
    }

    // D122 / ONCO-HRD-001 S9: the centromere table follows the requested reference genome - a last segment
    // starting at 130 Mb clears the hg19 chr1 centromere end (128.9 Mb) and is q-telomeric under GRCh37.
    [Test]
    public void HrdTaiScore_Binding_UsesTheRequestedGenomeCentromereTable()
    {
        var segments = new AlleleSpecificSegmentItem[]
        {
            new("1", 0, 121_000_000, 1, 1),
            new("1", 130_000_000, 249_250_621, 2, 1),
        };

        Assert.That(OncologyTools.HrdTaiScore(segments, genome: "GRCh37").Score, Is.EqualTo(1),
            "ONCO-HRD-001 S9: under GRCh37 the hg19 chr1 centromere ends at 128.9 Mb, so the last imbalanced " +
            "segment is q-telomeric (UCSC cytoBand acen)");
    }

    // ONCO-HRD-001 M13 dataset: first imbalanced segment ends before the GRCh38 chr1 centromere, the middle
    // balanced segment makes the modal total copy number 2, the last imbalanced segment starts after it.
    private static AlleleSpecificSegmentItem[] BothArmsImbalanced() =>
    [
        new("1", 0, 50_000_000, 2, 1),
        new("1", 50_000_000, Chr1CentromereStart, 1, 1),
        new("1", 230_000_000, 248_956_422, 2, 1),
    ];

    #endregion
}
