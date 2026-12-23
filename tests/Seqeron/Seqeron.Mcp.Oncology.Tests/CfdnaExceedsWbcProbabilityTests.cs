// MCP-ONCO-001 - MCP tool `cfdna_exceeds_wbc_probability` (delegates to OncologyAnalyzer.CfDnaExceedsWbcProbability(int, int, int, int, CfDnaOriginModel?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S033 / D033 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md R2 / R3
// Source: US 11,961,589 B2 (GRAIL), the joint cfDNA-WBC model: the probability that the cfDNA allele
//   frequency exceeds k times the WBC allele frequency, a double integral over the two allele-frequency
//   posteriors with the Fig. 13 fold curve (k = 1.9 at allele frequency 0 for breast and prostate, 1.7 for
//   lung); https://patents.google.com/patent/US11961589B2/en
// Source: Razavi et al. (2019), Nat Med 25:1928-1937; https://doi.org/10.1038/s41591-019-0652-7
// The expected probabilities are the ONCO-CHIP-001 R2 quadrature oracle of that double integral and the R3
// closed form I_z(ADw + 1, ADc + 1) with z = Dw / (Dw + k * Dc), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CfdnaExceedsWbcProbabilityTests
{
    #region cfdna_exceeds_wbc_probability

    // S033 - schema: the read counts are non-negative, no alt count may exceed its depth and the origin
    // model is selected by one of the documented preset names.
    [Test]
    public void CfdnaExceedsWbcProbability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CfdnaExceedsWbcProbability(20, 4000, 6, 4000));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.CfdnaExceedsWbcProbability(-1, 4000, 6, 4000));
            Assert.Throws<ArgumentException>(() => OncologyTools.CfdnaExceedsWbcProbability(5000, 4000, 6, 4000),
                "more cfDNA alt reads than cfDNA depth is impossible");
            Assert.Throws<ArgumentException>(() => OncologyTools.CfdnaExceedsWbcProbability(20, 4000, 5000, 4000),
                "more WBC alt reads than WBC depth is impossible");
            Assert.Throws<ArgumentException>(() => OncologyTools.CfdnaExceedsWbcProbability(
                20, 4000, 6, 4000, cfDnaOriginModel: "pancreas"));
        });
    }

    // D033 - ONCO-CHIP-001 R2 (the patent's double integral evaluated with scipy quadrature, lung preset
    // k0 = 1.7): cfDNA 20/4000 against WBC 6/4000 gives 0.920591872356. With the breast/prostate default
    // (k0 = 1.9) the same counts give 0.872813765393, which is also the posterior the R1 oracle reports for
    // that row.
    [Test]
    public void CfdnaExceedsWbcProbability_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CfdnaExceedsWbcProbability(20, 4000, 6, 4000, cfDnaOriginModel: "lung").Probability,
                Is.EqualTo(0.920591872356).Within(1e-10),
                "ONCO-CHIP-001 R2: lung fold curve k0 = 1.7 (US 11,961,589 B2 Fig. 13), quadrature oracle");
            Assert.That(OncologyTools.CfdnaExceedsWbcProbability(20, 4000, 6, 4000).Probability,
                Is.EqualTo(0.872813765393).Within(1e-10),
                "ONCO-CHIP-001 R1/R2: the documented default is the breast/prostate curve k0 = 1.9");
        });
    }

    // D033 / ONCO-CHIP-001 R2: two further rows of the same quadrature oracle with the documented default
    // (breast/prostate, k0 = 1.9, no sequencing-noise term): a single cfDNA alt read in 300 reads against an
    // uncovered WBC locus gives 0.003508771930, and the shallow pair 30/50 against 2/20 gives
    // 0.896554591700.
    [TestCase(1, 300, 0, 0, 0.003508771930, TestName = "CfdnaExceedsWbcProbability_Binding_Patent_UncoveredWbcLocus")]
    [TestCase(30, 50, 2, 20, 0.896554591700, TestName = "CfdnaExceedsWbcProbability_Binding_Patent_ShallowPair")]
    public void CfdnaExceedsWbcProbability_Binding_FurtherQuadratureRows(
        int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth, double expected)
    {
        Assert.That(
            OncologyTools.CfdnaExceedsWbcProbability(cfDnaAltReads, cfDnaDepth, wbcAltReads, wbcDepth).Probability,
            Is.EqualTo(expected).Within(1e-10),
            $"ONCO-CHIP-001 R2: quadrature oracle of the joint model for cfDNA {cfDnaAltReads}/{cfDnaDepth} " +
            $"vs WBC {wbcAltReads}/{wbcDepth} (US 11,961,589 B2)");
    }

    #endregion
}
