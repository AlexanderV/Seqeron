// MCP-ONCO-001 - MCP tool `estimate_purity` (delegates to OncologyAnalyzer.EstimatePurity(IEnumerable<PurityVariant>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S088 / D088 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md, tests/TestSpecs/ONCO-PURITY-001.md M6-M9, M12, S2
// Source: Antonello A et al. (2024), Genome Biology 25(1):38 (CNAqc) and the CNAqc vignette - the expected
//   allele frequency of a clonal mutation at multiplicity m on a segment of total copy number n is
//   v = m*pi / [CN_n*(1 - pi) + pi*n], which inverts for a diploid normal to pi = 2v / [m + v(2 - n)];
//   https://doi.org/10.1186/s13059-024-03170-5
// Source: Carter SL et al. (2012), Nat Biotechnol 30(5):413-421 (ABSOLUTE), the same purity-multiplicity
//   relation; https://doi.org/10.1038/nbt.2203
// The purities below are that published inversion written out in full (the arithmetic is in the comments),
// not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimatePurityTests
{
    #region estimate_purity

    // S088 - schema: the variant list is required and non-empty, the allele frequency is a fraction in
    // [0, 1], the multiplicity is at least 1 and no greater than the tumour total copy number, and the normal
    // copy number (default 2) must be positive.
    [Test]
    public void EstimatePurity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimatePurity([new PurityVariantItem(0.30, 1, 2)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimatePurity(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurity(Array.Empty<PurityVariantItem>()));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurity(
                [new PurityVariantItem(1.5, 1, 2)]), "an allele frequency above 1 is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurity(
                [new PurityVariantItem(0.30, 0, 2)]), "ONCO-PURITY-001 M12: the multiplicity is at least 1");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurity(
                [new PurityVariantItem(0.30, 3, 2)]),
                "ONCO-PURITY-001 M12: the multiplicity cannot exceed the total copy number");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurity(
                [new PurityVariantItem(0.30, 1, 2) { NormalCopyNumber = 0 }]),
                "ONCO-PURITY-001: a normal copy number of 0 has no allele frequency");
        });
    }

    // D088 - ONCO-PURITY-001 M6 (CNAqc): a clonal heterozygous SNV on a diploid segment (m = 1, n = 2) at
    // allele frequency 0.30 implies a tumour purity of 0.60 - the allele-specific inversion reduces to
    // pi = 2v there.
    [Test]
    public void EstimatePurity_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.EstimatePurity([new PurityVariantItem(0.30, 1, 2)]).Purity,
            Is.EqualTo(0.60).Within(1e-10),
            "ONCO-PURITY-001 M6: pi = 2*0.30 / [1 + 0.30*(2 - 2)] = 0.60 (CNAqc; Carter et al. 2012)");
    }

    // D088 / ONCO-PURITY-001 M7-M9: the CNAqc 2:1 segment (n = 3) in a pure sample peaks at allele frequency
    // 1/3 for multiplicity 1 and 2/3 for multiplicity 2, both inverting to purity 1.0; and the general case
    // pi = 0.5, m = 1, n = 4 gives v = 1/6, which inverts back to 0.5.
    [TestCase(1.0 / 3.0, 1, 3, 1.0, TestName = "EstimatePurity_Binding_Cnaqc_TwoToOneSegmentMultiplicityOne")]
    [TestCase(2.0 / 3.0, 2, 3, 1.0, TestName = "EstimatePurity_Binding_Cnaqc_TwoToOneSegmentMultiplicityTwo")]
    [TestCase(1.0 / 6.0, 1, 4, 0.5, TestName = "EstimatePurity_Binding_Cnaqc_GeneralAlleleSpecificInversion")]
    public void EstimatePurity_Binding_AlleleSpecificInversion(
        double alleleFrequency, int multiplicity, int totalCopyNumber, double expected)
    {
        Assert.That(
            OncologyTools.EstimatePurity([new PurityVariantItem(alleleFrequency, multiplicity, totalCopyNumber)]).Purity,
            Is.EqualTo(expected).Within(1e-10),
            $"ONCO-PURITY-001: pi = 2v / [m + v(2 - n)] at v = {alleleFrequency}, m = {multiplicity}, " +
            $"n = {totalCopyNumber} (CNAqc)");
    }

    // D088 / ONCO-PURITY-001 S2: with several variants the estimate is their median - per-variant purities
    // {0.60, 1.0, 0.5} have median 0.60.
    [Test]
    public void EstimatePurity_Binding_SeveralVariantsGiveTheMedian()
    {
        var purity = OncologyTools.EstimatePurity(
        [
            new PurityVariantItem(0.30, 1, 2),
            new PurityVariantItem(1.0 / 3.0, 1, 3),
            new PurityVariantItem(1.0 / 6.0, 1, 4),
        ]).Purity;

        Assert.That(purity, Is.EqualTo(0.60).Within(1e-10),
            "ONCO-PURITY-001 S2: per-variant purities {0.60, 1.0, 0.5} have median 0.60 (CNAqc)");
    }

    // D088 / ONCO-PURITY-001: on a non-PAR X segment of an XY individual the normal copy number is 1, so the
    // relation becomes v = m*pi / [(1 - pi) + pi*n] and pi = v / [m + v(1 - n)]: v = 0.6 at m = 1, n = 1
    // inverts to 0.6, and v = 0.2 at m = 1, n = 5 to 1.0.
    [TestCase(0.6, 1, 1, 0.6, TestName = "EstimatePurity_Binding_HemizygousX_SingleCopySegment")]
    [TestCase(0.5833333333333334, 2, 3, 0.7, TestName = "EstimatePurity_Binding_HemizygousX_ThreeCopySegment")]
    [TestCase(0.2, 1, 5, 1.0, TestName = "EstimatePurity_Binding_HemizygousX_FiveCopySegment")]
    public void EstimatePurity_Binding_NormalCopyNumberOne(
        double alleleFrequency, int multiplicity, int totalCopyNumber, double expected)
    {
        var variant = new PurityVariantItem(alleleFrequency, multiplicity, totalCopyNumber)
        {
            NormalCopyNumber = 1,
        };

        Assert.That(OncologyTools.EstimatePurity([variant]).Purity, Is.EqualTo(expected).Within(1e-12),
            $"ONCO-PURITY-001: pi = v / [m + v(1 - n)] at v = {alleleFrequency}, m = {multiplicity}, " +
            $"n = {totalCopyNumber} (CNAqc, CN_n = 1)");
    }

    #endregion
}
