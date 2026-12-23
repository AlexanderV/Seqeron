// MCP-ONCO-001 - MCP tool `detect_hla_loh` (delegates to OncologyAnalyzer.DetectHlaLoh(HlaAlleleCopyNumber); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S073 / D073 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md M9-M14, C1, S4, S5
// Source: McGranahan N et al. (2017), Cell 171(6):1259-1271 (LOHHLA), STAR Methods - an HLA allele with copy
//   number "< 0.5" is "subject to loss, ... indicative of LOH", and to avoid over-calling the allelic
//   imbalance must be significant at a paired Student's t-test "p < 0.01";
//   https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/
// Source: mskcc/lohhla LOHHLAscript.R (reference implementation), which applies both conditions with
//   `t.test(..., paired = TRUE)`; https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectHlaLohTests
{
    #region detect_hla_loh

    // S073 - schema: the allele copy numbers are required, must be finite (a raw LOHHLA copy number may be
    // negative, so only non-finite values are rejected) and the imbalance p value must lie in [0, 1].
    [Test]
    public void DetectHlaLoh_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectHlaLoh(CopyNumber(1.8, 0.30, 0.001)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectHlaLoh(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectHlaLoh(CopyNumber(double.NaN, 1.0, 0.001)));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectHlaLoh(CopyNumber(double.PositiveInfinity, 1.0, 0.001)));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectHlaLoh(CopyNumber(1.0, 0.30, 1.5)),
                "ONCO-HLA-001 S5: a p value outside [0, 1] is invalid");
        });
    }

    // D073 - ONCO-HLA-001 M9 (McGranahan et al. 2017): allele 2 at copy number 0.30 < 0.5 with a significant
    // imbalance (p = 0.001 < 0.01) is an HLA LOH call naming allele 2 as the lost allele.
    [Test]
    public void DetectHlaLoh_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.DetectHlaLoh(CopyNumber(1.8, 0.30, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.True,
                "ONCO-HLA-001 M9: CN 0.30 < 0.5 and p = 0.001 < 0.01 => HLA LOH (McGranahan et al. 2017)");
            Assert.That(result.LostAllele, Is.EqualTo("Allele2"),
                "ONCO-HLA-001 M9: the sub-0.5-copy allele is the lost allele");
            Assert.That(result.AllelicImbalanceSignificant, Is.True,
                "ONCO-HLA-001 M9: p = 0.001 is below the published 0.01 threshold");
        });
    }

    // D073 - ONCO-HLA-001 M10-M14, C1: the rule is symmetric in the two alleles, both thresholds are strict,
    // the significance guard blocks an over-call from copy-number noise alone, and both alleles below 0.5 is
    // a homozygous deletion rather than allele-specific LOH.
    //   M10 CN1 0.10, p 0.0005   -> LOH, Allele1
    //   M11 CN 1.10 / 0.90, p 0.30 -> no LOH, None
    //   M12 CN2 0.40, p 0.05     -> no LOH (over-calling guard), None
    //   M13 CN2 exactly 0.50     -> no LOH (threshold is strict)
    //   M14 p exactly 0.01       -> no LOH (threshold is strict)
    //   C1  CN 0.20 / 0.30       -> no LOH, Both
    [TestCase(0.10, 1.50, 0.0005, true, "Allele1", true, TestName = "DetectHlaLoh_Binding_Lohhla_Allele1Lost")]
    [TestCase(1.10, 0.90, 0.30, false, "None", false, TestName = "DetectHlaLoh_Binding_Lohhla_BothRetained")]
    [TestCase(1.60, 0.40, 0.05, false, "None", false, TestName = "DetectHlaLoh_Binding_Lohhla_OverCallingGuard")]
    [TestCase(1.50, 0.50, 0.001, false, "None", true, TestName = "DetectHlaLoh_Binding_Lohhla_CopyNumberExactlyHalf")]
    [TestCase(1.70, 0.40, 0.01, false, "None", false, TestName = "DetectHlaLoh_Binding_Lohhla_PValueExactlyThreshold")]
    [TestCase(0.20, 0.30, 0.001, false, "Both", true, TestName = "DetectHlaLoh_Binding_Lohhla_HomozygousLoss")]
    public void DetectHlaLoh_Binding_PublishedThresholds(
        double copyNumber1, double copyNumber2, double pValue, bool isLoh, string lostAllele, bool significant)
    {
        var result = OncologyTools.DetectHlaLoh(CopyNumber(copyNumber1, copyNumber2, pValue));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.EqualTo(isLoh),
                $"ONCO-HLA-001: CN {copyNumber1}/{copyNumber2} at p = {pValue} under the LOHHLA rule " +
                "(CN < 0.5 AND p < 0.01, both strict; McGranahan et al. 2017)");
            Assert.That(result.LostAllele, Is.EqualTo(lostAllele),
                "ONCO-HLA-001: both alleles below 0.5 is homozygous loss, not allele-specific LOH");
            Assert.That(result.AllelicImbalanceSignificant, Is.EqualTo(significant),
                "ONCO-HLA-001: the imbalance significance is reported independently of the LOH call");
        });
    }

    // D073 / ONCO-HLA-001 S4: LOHHLA's raw copy number of an allele without tumour reads is (rho - 1)/rho,
    // which is negative; the values here are LOHHLA's own output for the "allele 2 nearly absent" locus of
    // the ONCO-HLA-001 oracle, and such an allele is the clearest possible loss.
    [Test]
    public void DetectHlaLoh_Binding_NegativeRawCopyNumberIsLoss()
    {
        var result = OncologyTools.DetectHlaLoh(
            CopyNumber(2.4296166432912578, -0.21830823716888242, 2.5689e-39));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.True,
                "ONCO-HLA-001 S4: a negative raw copy number is below 0.5 (LOHHLA output for that locus)");
            Assert.That(result.LostAllele, Is.EqualTo("Allele2"),
                "ONCO-HLA-001 S4: allele 2 carries the negative raw copy number");
            Assert.That(result.AllelicImbalanceSignificant, Is.True,
                "ONCO-HLA-001 S4: p = 2.5689e-39 < 0.01");
        });
    }

    private static HlaAlleleCopyNumberItem CopyNumber(double copyNumber1, double copyNumber2, double pValue) =>
        new("HLA-A*02:01", copyNumber1, "HLA-A*11:01", copyNumber2, pValue);

    #endregion
}
