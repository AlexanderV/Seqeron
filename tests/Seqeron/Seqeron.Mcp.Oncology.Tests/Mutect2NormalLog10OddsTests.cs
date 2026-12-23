// MCP-ONCO-001 - MCP tool `mutect2_normal_log10_odds` (delegates to OncologyAnalyzer.CalculateMutect2NormalLog10Odds(int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S156 / D156 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SOMATIC-001 - docs/Evidence/ONCO-SOMATIC-001-Evidence.md, tests/TestSpecs/ONCO-SOMATIC-001.md (Mutect2 somatic-likelihoods rows)
// Source: GATK Mutect2 (broadinstitute/gatk) `SomaticGenotypingEngine.diploidAltLogOdds` - NLOD is
//   log10 P(hom-ref) / P(germline het) in the matched normal; a variant only passes the normal filter when
//   the normal reads exclude a germline heterozygote; https://github.com/broadinstitute/gatk
// Source: Benjamin et al. (2019), "Calling Somatic SNVs and Indels with Mutect2", bioRxiv 861054
//   ("If we have no matched normal, l_n = 1"); https://doi.org/10.1101/861054
// The expected numbers are the ONCO-SOMATIC-001 oracle (a per-read port of the GATK engine), not a run of
// this library.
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
public sealed class Mutect2NormalLog10OddsTests
{
    #region mutect2_normal_log10_odds

    // S156 - schema: read counts are non-negative and the base quality is a Phred score (> 0).
    [Test]
    public void Mutect2NormalLog10Odds_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.Mutect2NormalLog10Odds(100, 0, 30));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2NormalLog10Odds(-1, 0, 30));
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2NormalLog10Odds(100, -1, 30));
            Assert.Catch<ArgumentException>(() => OncologyTools.Mutect2NormalLog10Odds(100, 0, 0));
        });
    }

    // D156 - ONCO-SOMATIC-001 GATK reference rows: a clean normal excludes a germline het
    // (100 ref / 0 alt at Q30 -> 30.088511009736504), a normal at half VAF does not
    // (50/50 -> -143.74582613754575), and the depth boundary of the Mutect2 NLOD threshold 2.2 sits between
    // 7 ref reads (2.106195770681557) and 8 ref reads (2.407080880778922) - about 0.3009 log10 units per
    // hom-ref Q30 read.
    [TestCase(100, 0, 30, 30.088511009736504, TestName = "Mutect2NormalLog10Odds_Binding_Gatk_CleanNormal")]
    [TestCase(50, 50, 30, -143.74582613754575, TestName = "Mutect2NormalLog10Odds_Binding_Gatk_GermlineHet")]
    [TestCase(97, 3, 30, 19.658450780899575, TestName = "Mutect2NormalLog10Odds_Binding_Gatk_LowNormalSupport")]
    [TestCase(7, 0, 30, 2.106195770681557, TestName = "Mutect2NormalLog10Odds_Binding_Gatk_SevenRefReads")]
    [TestCase(8, 0, 30, 2.407080880778922, TestName = "Mutect2NormalLog10Odds_Binding_Gatk_EightRefReads")]
    public void Mutect2NormalLog10Odds_Binding_InvokesSuccessfully(int refReads, int altReads, int baseQuality, double expected)
    {
        Assert.That(OncologyTools.Mutect2NormalLog10Odds(refReads, altReads, baseQuality).Log10Odds,
            Is.EqualTo(expected).Within(1e-8),
            $"ONCO-SOMATIC-001: GATK NLOD({refReads} ref, {altReads} alt, Q{baseQuality}) = log10 P(hom-ref)/P(het)");
    }

    // D156 / ONCO-SOMATIC-001 corner case: a matched normal without coverage gives NLOD 0 - hom-ref and
    // germline het are equally likely, so the allele cannot be excluded as germline (GATK).
    [Test]
    public void Mutect2NormalLog10Odds_Binding_UncoveredNormalIsZero()
    {
        Assert.That(OncologyTools.Mutect2NormalLog10Odds(0, 0, 30).Log10Odds, Is.EqualTo(0.0),
            "ONCO-SOMATIC-001: with no normal read hom-ref and het are equally likely => NLOD = 0 (GATK)");
    }

    #endregion
}
