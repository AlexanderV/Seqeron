// MCP-ONCO-001 - MCP tool `fit_subclonal_copy_number_snp_test` (delegates to OncologyAnalyzer.FitSubclonalCopyNumberWithSnpTest(IReadOnlyList<SubclonalSegmentSnpBafs>, double, double, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 106)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S107 / D107 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F39), tests/TestSpecs/ONCO-ASCAT-001.md (rows G1S28, G1S40 - G1S45, G2S15, G2S42, G3S40 - G3S42, G4S27, G4S42, G4S44)
// Source: Wedge-lab/battenberg master, R/fitcopynumber.R determine_copynumber with R/orderEdges.R - before a segment
//   is called sub-clonal its per-SNP phased BAFs are tested against the BAF the nearest clonal corner would produce
//   (one-sample t-test, siglevel 0.05), so a noisy segment that the maxdist rule alone calls sub-clonal stays clonal;
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// Every p-value, state and cell fraction below is the output of that ORIGINAL determine_copynumber sourced verbatim
// in R 4.3.3 (maxdist 0.01, siglevel 0.05, noperms 1000; 180/180 segments identical, ONCO-ASCAT-001 section F39),
// not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitSubclonalCopyNumberSnpTestTests
{
    #region fit_subclonal_copy_number_snp_test

    // S107 - schema: the segments with their phased SNP BAFs are required, every SNP BAF is in [0, 1] (a segment
    // may carry none at all - F39), the purity is in (0, 1], and the tumour ploidy is positive.
    [Test]
    public void FitSubclonalCopyNumberSnpTest_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitSubclonalCopyNumberSnpTest(
            [Segment(0.222392, 0.672857, [0.6689, 0.6759, 0.6739, 0.6709, 0.6749])], 0.8, 2.5));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitSubclonalCopyNumberSnpTest(null!, 0.8, 2.5));
            // U5 correction (B34): a segment with NO phased SNP BAF is accepted and gets pval 0, i.e. the
            // sub-clonal branch - Battenberg's determine_copynumber takes sd(BAFke) = NA for fewer than two
            // SNPs and sets pval = 0 (ONCO-ASCAT-001 Evidence F39, "< 2 SNPs => sd NA => pval 0";
            // R/fitcopynumber.R), and the backing unit documents PhasedSnpBafs as "may be empty". The
            // replaced assertion demanded an ArgumentException, which no source asks for.
            Assert.That(OncologyTools.FitSubclonalCopyNumberSnpTest(
                    [Segment(0.222392, 0.672857, [])], 0.8, 2.5).Single().PValue, Is.Zero,
                "ONCO-ASCAT-001 F39: no SNP BAF => sd NA => Battenberg pval 0");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumberSnpTest(
                [Segment(0.222392, 0.672857, [1.4])], 0.8, 2.5), "a BAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumberSnpTest(
                [Segment(0.222392, 0.672857, [0.6689])], 1.5, 2.5),
                "ONCO-ASCAT-001: the purity is in (0, 1]");
        });
    }

    // D107 - ONCO-ASCAT-001 G1S42 (Battenberg determine_copynumber run in R 4.3.3): at rho = 0.8, psi = 2.5 a segment
    // at logR 0.222392 / BAF 0.672857 whose five phased SNP BAFs sit tightly off the (2,1) level has
    // p = 2.10208586143735e-05, so it is sub-clonal: (2,0) at 0.156050245445912 beside (2,1) at 0.843949754554088.
    [Test]
    public void FitSubclonalCopyNumberSnpTest_Binding_InvokesSuccessfully()
    {
        var tested = OncologyTools.FitSubclonalCopyNumberSnpTest(
            [Segment(0.222392, 0.672857, [0.6689, 0.6759, 0.6739, 0.6709, 0.6749])], 0.8, 2.5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(tested.PValue, Is.EqualTo(2.10208586143735e-05).Within(1e-12 * 2.10208586143735e-05),
                "ONCO-ASCAT-001 G1S42: the Battenberg per-SNP t-test p-value (R 4.3.3)");
            Assert.That(tested.Fit.IsSubclonal, Is.True,
                "ONCO-ASCAT-001 G1S42: p <= siglevel 0.05, so the segment is sub-clonal (Battenberg)");
            Assert.That((tested.Fit.PrimaryState.MajorCopyNumber, tested.Fit.PrimaryState.MinorCopyNumber),
                Is.EqualTo((2, 0)), "ONCO-ASCAT-001 G1S42: nMaj1_A:nMin1_A (Battenberg in R)");
            Assert.That(tested.Fit.PrimaryState.CellFraction, Is.EqualTo(0.156050245445912).Within(1e-12),
                "ONCO-ASCAT-001 G1S42: frac1_A (Battenberg in R)");
            Assert.That((tested.Fit.SecondaryState!.MajorCopyNumber, tested.Fit.SecondaryState!.MinorCopyNumber),
                Is.EqualTo((2, 1)), "ONCO-ASCAT-001 G1S42: nMaj2_A:nMin2_A (Battenberg in R)");
            Assert.That(tested.Fit.SecondaryState!.CellFraction, Is.EqualTo(0.843949754554088).Within(1e-12),
                "ONCO-ASCAT-001 G1S42: frac2_A (Battenberg in R)");
        });
    }

    // D107 / ONCO-ASCAT-001 G1S41 (M-SUBT-2): the SAME segment level with noisy SNP BAFs gives p = 0.560904254225102,
    // so the t-test overrides the maxdist rule and keeps the segment clonal at (2,1) with fraction 1.
    [Test]
    public void FitSubclonalCopyNumberSnpTest_Binding_NoisySnpsStayClonal()
    {
        var tested = OncologyTools.FitSubclonalCopyNumberSnpTest(
            [Segment(0.222392, 0.672857, [0.5529, 0.7629, 0.5729, 0.7829, 0.6929])], 0.8, 2.5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(tested.PValue, Is.EqualTo(0.560904254225102).Within(1e-12),
                "ONCO-ASCAT-001 G1S41: the Battenberg t-test p-value (R 4.3.3)");
            Assert.That(tested.Fit.IsSubclonal, Is.False,
                "ONCO-ASCAT-001 M-SUBT-2: p > 0.05, so the t-test overrides maxdist (Battenberg)");
            Assert.That((tested.Fit.PrimaryState.MajorCopyNumber, tested.Fit.PrimaryState.MinorCopyNumber),
                Is.EqualTo((2, 1)), "ONCO-ASCAT-001 G1S41: the clonal corner (Battenberg in R)");
            Assert.That(tested.Fit.PrimaryState.CellFraction, Is.EqualTo(1.0),
                "ONCO-ASCAT-001 G1S41: a clonal segment has fraction 1 (Battenberg)");
            Assert.That(tested.Fit.SecondaryState, Is.Null,
                "MCP-ONCO-001 INV-7: no second state reaches the model as JSON null");
        });
    }

    // D107 / ONCO-ASCAT-001 G1S43, G1S44, G1S45: the degenerate t-tests of Battenberg - constant SNP BAFs (sd 0) and a
    // single SNP (sd NA) both give p = 0 and a sub-clonal call, while a segment within maxdist gives p = 1.
    [TestCase(new[] { 0.6729, 0.6729, 0.6729, 0.6729 }, 0.672857, 0.0, true, TestName = "FitSubclonalCopyNumberSnpTest_Binding_ConstantSnps")]
    [TestCase(new[] { 0.6729 }, 0.672857, 0.0, true, TestName = "FitSubclonalCopyNumberSnpTest_Binding_SingleSnp")]
    [TestCase(new[] { 0.6379, 0.6579, 0.6484 }, 0.647857, 1.0, false, TestName = "FitSubclonalCopyNumberSnpTest_Binding_WithinMaxdist")]
    public void FitSubclonalCopyNumberSnpTest_Binding_DegenerateTests(
        double[] snpBafs, double segmentBaf, double expectedPValue, bool subclonal)
    {
        var tested = OncologyTools.FitSubclonalCopyNumberSnpTest(
            [Segment(0.222392, segmentBaf, snpBafs)], 0.8, 2.5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(tested.PValue, Is.EqualTo(expectedPValue).Within(1e-12),
                "ONCO-ASCAT-001 F39: the Battenberg p-value of this degenerate case (R 4.3.3)");
            Assert.That(tested.Fit.IsSubclonal, Is.EqualTo(subclonal),
                "ONCO-ASCAT-001 F39: p <= siglevel 0.05 decides the sub-clonal call (Battenberg)");
        });
    }

    private static SubclonalSegmentSnpBafsItem Segment(double logR, double baf, double[] snpBafs) =>
        new(new AlleleSpecificSegmentSummaryItem("1", 1000, 1000L * Math.Max(snpBafs.Length, 1), Math.Max(snpBafs.Length, 1), logR, baf), snpBafs);

    #endregion
}
