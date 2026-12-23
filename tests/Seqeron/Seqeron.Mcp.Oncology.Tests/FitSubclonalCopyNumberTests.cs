// MCP-ONCO-001 - MCP tool `fit_subclonal_copy_number` (delegates to OncologyAnalyzer.FitSubclonalCopyNumber(IReadOnlyList<AlleleSpecificSegmentSummary>, double, double, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 105)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S106 / D106 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md ("Battenberg R cross-check"), tests/TestSpecs/ONCO-ASCAT-001.md M-SUB-1, M-SUB-2, M-SUB-3
// Source: Wedge-lab/battenberg master, R/fitcopynumber.R determine_copynumber with R/orderEdges.R - a segment whose
//   allele-specific level is further than maxdist (0.01) from an integer corner of the copy-number square is modelled
//   as a mixture of the two states at the ends of the NEAREST EDGE, with the cell fraction tau from the BAF mixture;
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg subclonal copy number);
//   https://doi.org/10.1016/j.cell.2012.04.023
// Every state and cell fraction below is the output of that ORIGINAL determine_copynumber sourced verbatim in R 4.3
// (402/402 random segments identical, ONCO-ASCAT-001 Evidence), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitSubclonalCopyNumberTests
{
    #region fit_subclonal_copy_number

    // S106 - schema: the segments are required, the purity and the tumour ploidy are positive (purity at most 1), the
    // ASCAT gamma is positive, and each segment carries at least one probe with a finite logR and a BAF in [0, 1].
    [Test]
    public void FitSubclonalCopyNumber_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitSubclonalCopyNumber([Segment(-0.099535673550914569, 0.55357142857142849)], 0.8, 2.5));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitSubclonalCopyNumber(null!, 0.8, 2.0));
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumber([Segment(0.0, 0.5)], 0.0, 2.0),
                "ONCO-ASCAT-001: a purity of 0 has no tumour to fit");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumber([Segment(0.0, 0.5)], 0.8, 0.0),
                "ONCO-ASCAT-001: the tumour ploidy is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumber([Segment(0.0, 0.5)], 0.8, 2.0, gamma: 0.0),
                "ONCO-ASCAT-001: the ASCAT gamma is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumber([Segment(double.NaN, 0.5)], 0.8, 2.0),
                "ONCO-ASCAT-001: a segment logR must be finite");
        });
    }

    // D106 - ONCO-ASCAT-001 M-SUB-1 (Battenberg determine_copynumber run in R 4.3): a planted mixture of 0.3*(2,1) and
    // 0.7*(1,1) at rho = 0.8, psi = 2.5 (logR -0.099535673550914569, BAF 0.55357142857142849) is called sub-clonal
    // with state 1 = (1,1) at tau = 0.70000000000000051 and state 2 = (2,1) at 0.29999999999999949.
    [Test]
    public void FitSubclonalCopyNumber_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.FitSubclonalCopyNumber(
            [Segment(-0.099535673550914569, 0.55357142857142849)], 0.8, 2.5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(fit.IsSubclonal, Is.True,
                "ONCO-ASCAT-001 M-SUB-1: further than maxdist 0.01 from a corner (Battenberg)");
            Assert.That((fit.PrimaryState.MajorCopyNumber, fit.PrimaryState.MinorCopyNumber), Is.EqualTo((1, 1)),
                "ONCO-ASCAT-001 M-SUB-1: nMaj1_A:nMin1_A = 1:1 (Battenberg determine_copynumber in R)");
            Assert.That(fit.PrimaryState.CellFraction, Is.EqualTo(0.70000000000000051).Within(1e-12),
                "ONCO-ASCAT-001 M-SUB-1: frac1_A = tau (Battenberg determine_copynumber in R)");
            Assert.That((fit.SecondaryState!.MajorCopyNumber, fit.SecondaryState!.MinorCopyNumber), Is.EqualTo((2, 1)),
                "ONCO-ASCAT-001 M-SUB-1: nMaj2_A:nMin2_A = 2:1 (Battenberg determine_copynumber in R)");
            Assert.That(fit.SecondaryState!.CellFraction, Is.EqualTo(0.29999999999999949).Within(1e-12),
                "ONCO-ASCAT-001 M-SUB-1: frac2_A = 1 - tau (Battenberg determine_copynumber in R)");
        });
    }

    // D106 / ONCO-ASCAT-001 M-SUB-2: Battenberg mixes two states that differ in ONE allele - an EDGE of the
    // copy-number square, never two diagonal corners. At rho = 1, psi = 2, logR 0 and BAF 0.7 (nA = 1.4, nB = 0.6) the
    // nearest edge is (2,0)-(2,1) with tau = 0.14285714285714241.
    [Test]
    public void FitSubclonalCopyNumber_Binding_MixesTheNearestEdgeOfTheCopyNumberSquare()
    {
        var fit = OncologyTools.FitSubclonalCopyNumber([Segment(0.0, 0.7)], 1.0, 2.0).Single();

        Assert.Multiple(() =>
        {
            Assert.That(fit.IsSubclonal, Is.True,
                "ONCO-ASCAT-001 M-SUB-2: both alleles fractional, so the segment is sub-clonal (Battenberg)");
            Assert.That((fit.PrimaryState.MajorCopyNumber, fit.PrimaryState.MinorCopyNumber), Is.EqualTo((2, 0)),
                "ONCO-ASCAT-001 M-SUB-2: nMaj1_A:nMin1_A = 2:0 (Battenberg orderEdges.R in R)");
            Assert.That(fit.PrimaryState.CellFraction, Is.EqualTo(0.14285714285714241).Within(1e-12),
                "ONCO-ASCAT-001 M-SUB-2: frac1_A, the BAF-mixture fraction (Battenberg in R)");
            Assert.That((fit.SecondaryState!.MajorCopyNumber, fit.SecondaryState!.MinorCopyNumber), Is.EqualTo((2, 1)),
                "ONCO-ASCAT-001 M-SUB-2: the other end of the same edge (Battenberg in R)");
            Assert.That(fit.PrimaryState.CellFraction + fit.SecondaryState!.CellFraction, Is.EqualTo(1.0).Within(1e-12),
                "ONCO-ASCAT-001 M-SUB-2: the two fractions of a Battenberg segment sum to 1");
        });
    }

    // D106 / ONCO-ASCAT-001 M-SUB-3: a segment within maxdist (0.01) of an integer corner collapses to that clonal
    // state with fraction 1 and no second state. The (logR, BAF) values are the ASCAT forward values of the states
    // (2,1), (2,0) and (3,1) at rho = 0.8, psi = 2.5.
    [TestCase(0.22239242133644802, 0.64285714285714279, 2, 1, TestName = "FitSubclonalCopyNumber_Binding_Clonal_2_1")]
    [TestCase(-0.26303440583379378, 0.90000000000000002, 2, 0, TestName = "FitSubclonalCopyNumber_Binding_Clonal_2_0")]
    [TestCase(0.58496250072115619, 0.72222222222222232, 3, 1, TestName = "FitSubclonalCopyNumber_Binding_Clonal_3_1")]
    public void FitSubclonalCopyNumber_Binding_IntegerSegmentIsClonal(double logR, double baf, int major, int minor)
    {
        var fit = OncologyTools.FitSubclonalCopyNumber([Segment(logR, baf)], 0.8, 2.5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(fit.IsSubclonal, Is.False,
                "ONCO-ASCAT-001 M-SUB-3: within maxdist 0.01 of a corner, so clonal (Battenberg)");
            Assert.That(fit.SecondaryState, Is.Null,
                "MCP-ONCO-001 INV-7: a clonal segment has no second state, which reaches the model as JSON null");
            Assert.That((fit.PrimaryState.MajorCopyNumber, fit.PrimaryState.MinorCopyNumber), Is.EqualTo((major, minor)),
                $"ONCO-ASCAT-001 M-SUB-3: the clonal corner {major}:{minor} (Battenberg in R)");
            Assert.That(fit.PrimaryState.CellFraction, Is.EqualTo(1.0),
                "ONCO-ASCAT-001 M-SUB-3: a clonal state is present in every tumour cell (Battenberg)");
        });
    }

    private static AlleleSpecificSegmentSummaryItem Segment(double logR, double baf) =>
        new("1", 1000, 5000, 5, logR, baf);

    #endregion
}
