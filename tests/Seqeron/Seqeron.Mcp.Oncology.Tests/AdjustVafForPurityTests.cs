// MCP-ONCO-001 - MCP tool `adjust_vaf_for_purity` (delegates to OncologyAnalyzer.AdjustVAFForPurity(double, double, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S001 / D001 (M17 schema+binding, M18 delegation; S-2 optional parameter)
// Backing unit: ONCO-VAF-001 - docs/Evidence/ONCO-VAF-001-Evidence.md, tests/TestSpecs/ONCO-VAF-001.md M13-M16, M18
// Source: McGranahan et al. (2015), Sci Transl Med 7(283):283ra54 - the mutation copy number is
//   n_mut = (f / p) * [p * CN_tumour + CN_normal * (1 - p)], i.e. the observed allele fraction scaled by the
//   average number of copies the reads come from; https://doi.org/10.1126/scitranslmed.aaa1408
// Source: Tarabichi et al. (2017) / CNAqc purity inversion (the worked diploid-heterozygote example: an
//   expected VAF of 0.4 at 80 % purity inverts to a mutation copy number of 1).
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
public sealed class AdjustVafForPurityTests
{
    #region adjust_vaf_for_purity

    // S001 - schema: the allele fraction is a fraction in [0, 1], purity is in (0, 1] (purity 0 divides by
    // zero) and the ploidy / normal copy number are positive.
    [Test]
    public void AdjustVafForPurity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AdjustVafForPurity(0.40, 0.80, 2.0));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.AdjustVafForPurity(-0.1, 0.8, 2.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.AdjustVafForPurity(1.1, 0.8, 2.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.AdjustVafForPurity(0.3, 1.5, 2.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.AdjustVafForPurity(0.3, 0.0, 2.0),
                "purity 0 (pure normal) divides by zero");
            Assert.Catch<ArgumentException>(() => OncologyTools.AdjustVafForPurity(0.3, 0.8, 0.0),
                "the tumour copy number must be positive");
        });
    }

    // D001 - ONCO-VAF-001 M13-M15 (CNAqc / McGranahan inversion with the diploid normal CN_normal = 2):
    //   (0.40, 0.80, 2) -> 1.0  (the Tarabichi 2017 worked diploid-heterozygote example)
    //   (0.20, 0.50, 2) -> 0.8  = 0.2 * (2*0.5 + 0.5*2) / 0.5
    //   (0.30, 0.50, 4) -> 1.8  = 0.3 * (2*0.5 + 0.5*4) / 0.5
    [Test]
    public void AdjustVafForPurity_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.AdjustVafForPurity(0.40, 0.80, 2.0).AdjustedVaf,
                Is.EqualTo(1.0).Within(1e-10),
                "ONCO-VAF-001 M13: a diploid heterozygote at 80 % purity inverts to one mutant copy (Tarabichi 2017)");
            Assert.That(OncologyTools.AdjustVafForPurity(0.20, 0.50, 2.0).AdjustedVaf,
                Is.EqualTo(0.8).Within(1e-10),
                "ONCO-VAF-001 M14: 0.2 * (2*(1-0.5) + 0.5*2) / 0.5 = 0.8 (McGranahan et al. 2015)");
            Assert.That(OncologyTools.AdjustVafForPurity(0.30, 0.50, 4.0).AdjustedVaf,
                Is.EqualTo(1.8).Within(1e-10),
                "ONCO-VAF-001 M15: a tetraploid segment scales by three average copies -> 1.8 (CNAqc inversion)");
        });
    }

    // D001 / S-2 - ONCO-VAF-001 M18: the optional normal copy number defaults to the diploid 2, so the
    // three-argument call equals the four-argument call with normalCopyNumber 2; a male X locus
    // (CN_normal = 1) follows the same McGranahan formula: (0.5/0.6)*(0.6*1 + 1*0.4) = 0.8333333333333334 and
    // (0.3/0.7)*(0.7*3 + 1*0.3) = 1.0285714285714285.
    [Test]
    public void AdjustVafForPurity_Binding_OptionalNormalCopyNumberDefaultsToDiploid()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.AdjustVafForPurity(0.30, 0.50, 4.0, normalCopyNumber: 2.0).AdjustedVaf,
                Is.EqualTo(OncologyTools.AdjustVafForPurity(0.30, 0.50, 4.0).AdjustedVaf).Within(1e-12),
                "ONCO-VAF-001 M18 / S-2: the documented default of normalCopyNumber is the diploid 2");
            Assert.That(OncologyTools.AdjustVafForPurity(0.5, 0.6, 1.0, normalCopyNumber: 1.0).AdjustedVaf,
                Is.EqualTo(0.8333333333333334).Within(1e-10),
                "ONCO-VAF-001 M18: haploid normal (male X): (0.5/0.6)*(0.6*1 + 1*0.4) (McGranahan et al. 2015)");
            Assert.That(OncologyTools.AdjustVafForPurity(0.3, 0.7, 3.0, normalCopyNumber: 1.0).AdjustedVaf,
                Is.EqualTo(1.0285714285714285).Within(1e-10),
                "ONCO-VAF-001 M18: (0.3/0.7)*(0.7*3 + 1*0.3) = 36/35 (McGranahan et al. 2015)");
        });
    }

    #endregion
}
