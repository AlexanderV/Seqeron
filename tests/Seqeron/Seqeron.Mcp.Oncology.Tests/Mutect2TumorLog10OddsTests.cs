// MCP-ONCO-001 - MCP tool `mutect2_tumor_log10_odds` (delegates to OncologyAnalyzer.CalculateMutect2TumorLog10Odds(int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S157 / D157 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SOMATIC-001 - docs/Evidence/ONCO-SOMATIC-001-Evidence.md, tests/TestSpecs/ONCO-SOMATIC-001.md (Mutect2 somatic-likelihoods rows)
// Source: GATK Mutect2 (broadinstitute/gatk) `SomaticLikelihoodsEngine.logEvidence` and
//   `SomaticGenotypingEngine.somaticLogOdds` - TLOD is the log10 ratio of the variational flat-prior marginal
//   likelihood of {ref, alt} against the reference-only model, over PairHMM tri-state read likelihoods
//   (epsilon/3) with the Q45 global-mismapping cap; https://github.com/broadinstitute/gatk
// Source: Benjamin et al. (2019), "Calling Somatic SNVs and Indels with Mutect2", bioRxiv 861054;
//   https://doi.org/10.1101/861054
// The expected numbers are the ONCO-SOMATIC-001 oracle (a per-read port of the GATK engine, cross-checked
// against the exact flat-prior marginal likelihood by numerical integration), not a run of this library.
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
public sealed class Mutect2TumorLog10OddsTests
{
    #region mutect2_tumor_log10_odds

    // S157 - schema: read counts are non-negative and the base quality is a Phred score (> 0).
    [Test]
    public void Mutect2TumorLog10Odds_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.Mutect2TumorLog10Odds(75, 25, 30));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2TumorLog10Odds(-1, 25, 30));
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2TumorLog10Odds(75, -1, 30));
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2TumorLog10Odds(75, 25, 0),
                "a base quality of 0 is not a Phred score GATK can use");
        });
    }

    // D157 - ONCO-SOMATIC-001 GATK somatic-likelihoods reference rows:
    //   75 ref / 25 alt at Q30 -> 61.54246801643632
    //   97 ref /  3 alt at Q30 ->  3.2295883512710644  (above the Mutect2 emission threshold 3.0)
    //   97 ref /  3 alt at Q20 ->  0.3263769386302512  (below it: base quality raises the detection bar)
    //  100 ref /  0 alt at Q30 -> -2.0042635241874462  (no alternate read: the reference-only model wins)
    //   80 ref / 20 alt at Q50 -> 67.26788516897696    (the mismatch likelihood is floored by the Q45 cap)
    [TestCase(75, 25, 30, 61.54246801643632, TestName = "Mutect2TumorLog10Odds_Binding_Gatk_25Of100AtQ30")]
    [TestCase(97, 3, 30, 3.2295883512710644, TestName = "Mutect2TumorLog10Odds_Binding_Gatk_3Of100AtQ30")]
    [TestCase(97, 3, 20, 0.3263769386302512, TestName = "Mutect2TumorLog10Odds_Binding_Gatk_3Of100AtQ20")]
    [TestCase(100, 0, 30, -2.0042635241874462, TestName = "Mutect2TumorLog10Odds_Binding_Gatk_NoAlternateRead")]
    [TestCase(80, 20, 50, 67.26788516897696, TestName = "Mutect2TumorLog10Odds_Binding_Gatk_MismappingCap")]
    public void Mutect2TumorLog10Odds_Binding_InvokesSuccessfully(int refReads, int altReads, int baseQuality, double expected)
    {
        Assert.That(OncologyTools.Mutect2TumorLog10Odds(refReads, altReads, baseQuality).Log10Odds,
            Is.EqualTo(expected).Within(1e-8),
            $"ONCO-SOMATIC-001: GATK TLOD({refReads} ref, {altReads} alt, Q{baseQuality}) (SomaticLikelihoodsEngine)");
    }

    // D157 / ONCO-SOMATIC-001 corner case: with no read at all both allele models carry the same (zero)
    // evidence, so the log odds are exactly 0 (GATK).
    [Test]
    public void Mutect2TumorLog10Odds_Binding_EmptyPileupIsZero()
    {
        Assert.That(OncologyTools.Mutect2TumorLog10Odds(0, 0, 30).Log10Odds, Is.EqualTo(0.0),
            "ONCO-SOMATIC-001: GATK gives evidence 0 to both allele sets when there are no reads");
    }

    #endregion
}
