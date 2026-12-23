// MCP-ONCO-001 - MCP tool `evaluate_purity_ploidy` (delegates to OncologyAnalyzer.EvaluatePurityPloidy(IReadOnlyList<AlleleSpecificSegmentSummary>, double, double, ...) - the two library overloads are folded into one tool with an optional sex model; no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 90-91, "2 overloads folded")
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S090 / D090 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md (S1, seg_raw rounding)
// Source: Van Loo P et al. (2010), PNAS 107(39):16910-16915 (ASCAT) - nA = [rho - 1 + BAF*2^(r/gamma)*(2(1-rho)+rho*psi)] /
//   rho and the mirror equation for nB, with the goodness of fit 100*(1 - d/d_max) over the probe-weighted distance to
//   the nearest integer state; https://doi.org/10.1073/pnas.1009843107
// Source: VanLoo-lab/ascat master, ASCAT/R/ascat.runAscat.R - the rho_manual / psi_manual path scores a fixed (rho, psi)
//   and the seg_raw rounding block folds a negative allele into the other and breaks the balanced odd-total tie;
//   https://github.com/VanLoo-lab/ascat
// The two rounding outcomes below were produced by running that verbatim R block (ONCO-ASCAT-001, "ASCAT R
// cross-check"); the goodness of fit of 100 % at a planted integer-copy-number genome follows from the published
// equations (d = 0 at the truth). Nothing here is read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EvaluatePurityPloidyTests
{
    private const double Rho = 0.80;
    private const double Psi = 2.2;

    #region evaluate_purity_ploidy

    // S090 - schema: the segments are required and non-empty, each carries at least one probe with a finite logR and a
    // BAF in [0, 1], the purity is in (0, 1], the ploidy is positive, and the optional sex model only accepts the
    // documented ASCAT genders (INV-6: enums are matched as exact strings).
    [Test]
    public void EvaluatePurityPloidy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EvaluatePurityPloidy(PlantedSegments(), Rho, Psi));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EvaluatePurityPloidy(null!, Rho, Psi));
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(
                Array.Empty<AlleleSpecificSegmentSummaryItem>(), Rho, Psi));
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(PlantedSegments(), 1.2, Psi),
                "ONCO-ASCAT-001: a manual purity above 1 is rejected");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(PlantedSegments(), Rho, 0.0),
                "ONCO-ASCAT-001: the ploidy psi is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(
                [new AlleleSpecificSegmentSummaryItem("1", 1000, 5000, 0, 0.0, 0.5)], Rho, Psi),
                "ONCO-ASCAT-001: a segment carries at least one probe (ASCAT weights by probe count)");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(
                [new AlleleSpecificSegmentSummaryItem("1", 1000, 5000, 5, 0.0, 1.2)], Rho, Psi),
                "ONCO-ASCAT-001: a BAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidy(
                PlantedSegments(), Rho, Psi, new AscatSexModelItem("XZ")),
                "MCP-ONCO-001 INV-6: only the documented ASCAT genders XX and XY are accepted");
        });
    }

    // D090 - ONCO-ASCAT-001 (ASCAT seg_raw rounding, verified by running the verbatim R block):
    //   a balanced segment (BAF 0.5) with an odd total at rho = 1, psi = 2 and logR = log2(1.5) gives
    //   nA = nB = 1.5, which ASCAT's limitround rule resolves to 2:1;
    //   a segment whose minor allele comes out negative (rho = 0.5, psi = 2, logR = 0, mirrored BAF 0.9 -> nA = 2.6,
    //   nB = -0.6) has the negative allele folded into the other, giving 2:0.
    [Test]
    public void EvaluatePurityPloidy_Binding_InvokesSuccessfully()
    {
        var balancedOddTotal = OncologyTools.EvaluatePurityPloidy(
            [new AlleleSpecificSegmentSummaryItem("1", 0, 1000, 10, Math.Log2(1.5), 0.5)], 1.0, 2.0);
        var negativeMinor = OncologyTools.EvaluatePurityPloidy(
            [new AlleleSpecificSegmentSummaryItem("1", 0, 1000, 10, 0.0, 0.9)], 0.5, 2.0);

        Assert.Multiple(() =>
        {
            Assert.That(
                (balancedOddTotal.Segments[0].MajorCopyNumber, balancedOddTotal.Segments[0].MinorCopyNumber),
                Is.EqualTo((2, 1)),
                "ONCO-ASCAT-001: a balanced segment with odd total 3 rounds to 2:1 (ascat.runAscat.R seg_raw)");
            Assert.That(
                (negativeMinor.Segments[0].MajorCopyNumber, negativeMinor.Segments[0].MinorCopyNumber),
                Is.EqualTo((2, 0)),
                "ONCO-ASCAT-001: nB = -0.6 is folded into nA (2.6 - 0.6 = 2), giving 2:0 " +
                "(ascat.runAscat.R seg_raw)");
        });
    }

    // D090 - ONCO-ASCAT-001 S1: at the planted (rho, psi) every segment sits exactly on an integer state, so the
    // ASCAT distance d is 0 and the goodness of fit is 100 %; at a wrong (rho, psi) it is strictly lower - the
    // objective discriminates. The manual path reports the supplied psi unchanged.
    [Test]
    public void EvaluatePurityPloidy_Binding_GoodnessOfFitDiscriminatesTheTruth()
    {
        var atTruth = OncologyTools.EvaluatePurityPloidy(PlantedSegments(), Rho, Psi);
        var atWrong = OncologyTools.EvaluatePurityPloidy(PlantedSegments(), 0.30, 1.6);

        Assert.Multiple(() =>
        {
            Assert.That(atTruth.GoodnessOfFit, Is.EqualTo(100.0).Within(1e-9),
                "ONCO-ASCAT-001 S1: d = 0 at the integer-copy-number truth gives 100 % (Van Loo et al. 2010)");
            Assert.That(atTruth.GoodnessOfFit, Is.GreaterThan(atWrong.GoodnessOfFit),
                "ONCO-ASCAT-001 S1: the ASCAT objective is higher at the true (rho, psi) than at a wrong one");
            Assert.That(atTruth.Psi, Is.EqualTo(Psi),
                "ONCO-ASCAT-001: the rho_manual / psi_manual path reports the supplied psi " +
                "(ascat.runAscat.R)");
            Assert.That(atTruth.Segments.Select(s => (s.MajorCopyNumber, s.MinorCopyNumber)), Is.EqualTo(new[]
            {
                (1, 1), (2, 0), (1, 1), (2, 1), (1, 1),
            }),
                "ONCO-ASCAT-001 S1: the planted integer states are recovered at the true (rho, psi)");
        });
    }

    // The ONCO-ASCAT-001 planted-truth genome: five single-segment chromosomes with integer states 1:1, 2:0, 1:1,
    // 2:1 and 1:1, whose logR and BAF are the exact algebraic inverse of the two published ASCAT equations at
    // rho0 = 0.80 and psi0 = 2.2 (gamma = 1):
    //   total = rho*(nA + nB) + 2*(1 - rho);  D = rho*psi + 2*(1 - rho)
    //   r = log2(total / D);  b = (rho*nB + (1 - rho)) / total
    private static AlleleSpecificSegmentSummaryItem[] PlantedSegments()
    {
        (string Chromosome, int NA, int NB)[] planted =
        [
            ("1", 1, 1), ("2", 2, 0), ("3", 1, 1), ("4", 2, 1), ("5", 1, 1),
        ];

        return [.. planted.Select(p =>
        {
            double total = Rho * (p.NA + p.NB) + 2.0 * (1.0 - Rho);
            double d = Rho * Psi + 2.0 * (1.0 - Rho);
            double r = Math.Log2(total / d);
            double b = (Rho * p.NB + (1.0 - Rho)) / total;
            return new AlleleSpecificSegmentSummaryItem(p.Chromosome, 1000L, 5000L, 5, r, b);
        })];
    }

    #endregion
}
