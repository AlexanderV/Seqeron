// MCP-ONCO-001 - MCP tool `estimate_hla_allele_loss` (delegates to OncologyAnalyzer.EstimateHlaAlleleLoss(HlaAlleleCoverage, HlaAlleleCoverage, IReadOnlyList<HlaMismatchSite>, HlaAlleleLossOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S089 / D089 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md (LOHHLA steps 3-5)
// Source: McGranahan N et al. (2017), Cell 171(6):1259-1271 (LOHHLA), STAR Methods - logR of an allele is
//   log2(tumour depth / normal depth x library-size factor); with tumour purity rho and ploidy psi the
//   allele copy number is n1 = BAF x (psi + (2/rho - 2) x 2^logR x ... ) in the published form, which for a
//   locus of constant coverage reduces to the arithmetic written out below; LOH needs copy number < 0.5 and
//   a paired t-test p < 0.01; https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/
// Source: mskcc/lohhla LOHHLAscript.R (reference implementation) - `copyNum_withBAFBin`,
//   `copyNum_withoutBAF`, `PVal_unique`, and R's `t.test`, which returns no p value when the paired
//   differences are constant; https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
// The locus below is the fully determined worked example of ONCO-HLA-001: with rho = 1, psi = 2 and library
// factor 1, constant depths T1/N1 = 60/40 and T2/N2 = 20/40 give logR = log2(80/80) = 0 for the bin,
// BAF = 60/(60 + 20) = 0.75, so n1 = 0.75 x 2 = 1.5 and n2 = 0.25 x 2 = 0.5; the per-site differences are
// constant, so the paired t-test has no p value and no LOH call is made.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimateHlaAlleleLossTests
{
    #region estimate_hla_allele_loss

    // S089 - schema: both coverages and the mismatch-site list are required, a position may not appear twice
    // in one allele's coverage, depths are non-negative, and purity and ploidy (when given) are positive.
    [Test]
    public void EstimateHlaAlleleLoss_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateHlaAlleleLoss(
            ConstantCoverage("HLA-A*02:01", 60), ConstantCoverage("HLA-A*11:01", 20), MismatchSites(),
            tumorPurity: 1.0, tumorPloidy: 2.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateHlaAlleleLoss(
                null!, ConstantCoverage("HLA-A*11:01", 20), MismatchSites()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateHlaAlleleLoss(
                ConstantCoverage("HLA-A*02:01", 60), ConstantCoverage("HLA-A*11:01", 20), null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateHlaAlleleLoss(
                new HlaAlleleCoverageItem("x", [new HlaPositionDepthItem(1, -1, 40)], []),
                ConstantCoverage("HLA-A*11:01", 20), MismatchSites()),
                "a negative depth is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateHlaAlleleLoss(
                new HlaAlleleCoverageItem("x",
                    [new HlaPositionDepthItem(1, 1, 40), new HlaPositionDepthItem(1, 2, 40)], []),
                ConstantCoverage("HLA-A*11:01", 20), MismatchSites()),
                "a position may not appear twice in one allele's coverage");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateHlaAlleleLoss(
                ConstantCoverage("HLA-A*02:01", 60), ConstantCoverage("HLA-A*11:01", 20), MismatchSites(),
                tumorPurity: 0.0, tumorPloidy: 2.0));
        });
    }

    // D089 - ONCO-HLA-001 worked example (LOHHLA formulas, McGranahan et al. 2017): tumour/normal depths of
    // 60/40 against 20/40 over a 60-base locus at purity 1 and ploidy 2 give allele copy numbers 1.5 and 0.5;
    // because the paired per-site differences are constant, R's t.test (and therefore LOHHLA) returns no p
    // value, so no LOH call is made at all, and the locus is flagged as having too few mismatch sites.
    [Test]
    public void EstimateHlaAlleleLoss_Binding_InvokesSuccessfully()
    {
        var estimate = OncologyTools.EstimateHlaAlleleLoss(
            ConstantCoverage("HLA-A*02:01", 60), ConstantCoverage("HLA-A*11:01", 20), MismatchSites(),
            tumorPurity: 1.0, tumorPloidy: 2.0);

        Assert.Multiple(() =>
        {
            Assert.That(estimate.Allele1CopyNumbers.BinnedWithBaf!.CopyNumber, Is.EqualTo(1.5).Within(1e-12),
                "ONCO-HLA-001: n1 = BAF x psi = 0.75 x 2 = 1.5 at logR 0 (LOHHLA copyNum_withBAFBin)");
            Assert.That(estimate.Allele2CopyNumbers.BinnedWithBaf!.CopyNumber, Is.EqualTo(0.5).Within(1e-12),
                "ONCO-HLA-001: n2 = (1 - BAF) x psi = 0.25 x 2 = 0.5 (LOHHLA copyNum_withBAFBin)");
            Assert.That(estimate.Allele1CopyNumbers.BinnedWithBaf!.Lower, Is.Null,
                "ONCO-HLA-001: constant values give no t confidence interval (R t.test)");
            Assert.That(estimate.Allele1CopyNumbers.PerSiteWithoutBaf!.CopyNumber, Is.EqualTo(1.5).Within(1e-15),
                "ONCO-HLA-001: the per-site legacy estimate agrees for a locus of constant coverage");
            Assert.That(estimate.AllelicImbalancePValue, Is.Null,
                "ONCO-HLA-001: constant paired differences give no p value (R t.test), INV-7 null in JSON");
            Assert.That(estimate.Loh, Is.Null,
                "ONCO-HLA-001: without a p value LOHHLA makes no LOH call (McGranahan et al. 2017)");
            Assert.That(estimate.Warnings, Is.EqualTo("FewMismatchSites"),
                "ONCO-HLA-001: two mismatch sites are too few for a reliable imbalance test");
        });
    }

    // D089 / ONCO-HLA-001: without purity and ploidy LOHHLA tests the imbalance only (CopyNumLoc = FALSE),
    // so every copy-number estimate is absent and no LOH call is made.
    [Test]
    public void EstimateHlaAlleleLoss_Binding_WithoutPurityAndPloidyTestsImbalanceOnly()
    {
        var estimate = OncologyTools.EstimateHlaAlleleLoss(
            ConstantCoverage("HLA-A*02:01", 60), ConstantCoverage("HLA-A*11:01", 20), MismatchSites());

        Assert.Multiple(() =>
        {
            Assert.That(estimate.Allele1CopyNumbers.BinnedWithBaf, Is.Null,
                "ONCO-HLA-001: no purity and ploidy => no copy number (LOHHLA CopyNumLoc = FALSE)");
            Assert.That(estimate.Allele2CopyNumbers.PerSiteWithBaf, Is.Null,
                "ONCO-HLA-001: none of the four LOHHLA copy-number estimates is available");
            Assert.That(estimate.Loh, Is.Null,
                "ONCO-HLA-001: the LOH rule needs a copy number, so no call is made");
        });
    }

    // D089 / ONCO-HLA-001: loci LOHHLA cannot assess are reported with the reason - two identical alleles
    // have no mismatch site, an allele without covered positions has none, a normal depth of exactly 30 does
    // not pass the published '> 30' filter, and a mismatch site outside the covered range leaves nothing to
    // compare.
    [Test]
    public void EstimateHlaAlleleLoss_Binding_ReportsWhyALocusIsNotAssessable()
    {
        var allele1 = ConstantCoverage("HLA-A*02:01", 60);

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.EstimateHlaAlleleLoss(
                allele1, ConstantCoverage("HLA-A*11:01", 20), Array.Empty<HlaMismatchSiteItem>(),
                tumorPurity: 1.0, tumorPloidy: 2.0).Assessment,
                Is.EqualTo("NoMismatchSites"),
                "ONCO-HLA-001: without a mismatch site the two alleles cannot be told apart (homozygous case)");
            Assert.That(OncologyTools.EstimateHlaAlleleLoss(
                allele1, new HlaAlleleCoverageItem("x", [], []), MismatchSites(),
                tumorPurity: 1.0, tumorPloidy: 2.0).Assessment,
                Is.EqualTo("NoCoveredPosition"),
                "ONCO-HLA-001: an allele without covered positions cannot be assessed");
            Assert.That(OncologyTools.EstimateHlaAlleleLoss(
                allele1, new HlaAlleleCoverageItem("x", [new HlaPositionDepthItem(10, 10, 30)], []),
                MismatchSites(), tumorPurity: 1.0, tumorPloidy: 2.0).Assessment,
                Is.EqualTo("NoCoveredPosition"),
                "ONCO-HLA-001: a normal depth of exactly 30 does not pass LOHHLA's '> 30' filter");
            Assert.That(OncologyTools.EstimateHlaAlleleLoss(
                allele1, ConstantCoverage("HLA-A*11:01", 20), [new HlaMismatchSiteItem(5000, 60)],
                tumorPurity: 1.0, tumorPloidy: 2.0).Assessment,
                Is.EqualTo("NoCoveredMismatchSite"),
                "ONCO-HLA-001: a mismatch site outside the covered range leaves nothing to compare");
        });
    }

    // The ONCO-HLA-001 worked example: 60 bases of constant tumour depth against a constant normal depth
    // of 40, with no separate mismatch-site coverage track.
    private static HlaAlleleCoverageItem ConstantCoverage(string alleleName, int tumorDepth) =>
        new(alleleName,
            [.. Enumerable.Range(1, 60).Select(position => new HlaPositionDepthItem(position, tumorDepth, 40))],
            []);

    private static HlaMismatchSiteItem[] MismatchSites() => [new(10, 10), new(30, 30)];

    #endregion
}
