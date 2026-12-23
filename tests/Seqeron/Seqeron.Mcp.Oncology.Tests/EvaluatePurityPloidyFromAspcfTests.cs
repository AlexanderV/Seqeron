// MCP-ONCO-001 - MCP tool `evaluate_purity_ploidy_from_aspcf` (delegates to OncologyAnalyzer.EvaluatePurityPloidyFromAspcf(AspcfSegmentation, double, double, ...) - the two library overloads are folded into one tool with an optional sex model; no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 96-97, "2 overloads folded"; naming rule 7 - an AspcfSegmentation travels JSON in, JSON out)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S091 / D091 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md M4, S1
// Source: VanLoo-lab/ascat master, ASCAT/R/ascat.runAscat.R rho_manual / psi_manual path - a fixed (rho, psi) is
//   scored with the same objective as the grid search, reporting the integer states and 100*(1 - d/d_max);
//   https://github.com/VanLoo-lab/ascat
// Source: Van Loo P et al. (2010), PNAS 107(39):16910-16915 (ASCAT); https://doi.org/10.1073/pnas.1009843107
// The planted (logR, BAF) are the exact algebraic inverse of the two published ASCAT equations, so the integer states
// and the goodness of fit of 100 % at the planted (rho, psi) follow from the source, not from this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EvaluatePurityPloidyFromAspcfTests
{
    private const double Rho = 0.80;
    private const double Psi = 2.2;

    #region evaluate_purity_ploidy_from_aspcf

    // S091 - schema: the segmentation is required, the purity is in (0, 1], the ploidy is positive and the optional
    // sex model only accepts the documented ASCAT genders (INV-6).
    [Test]
    public void EvaluatePurityPloidyFromAspcf_Schema_ValidatesCorrectly()
    {
        var segmentation = FitPurityPloidyFromAspcfTests.PlantedSegmentation();

        Assert.DoesNotThrow(() => OncologyTools.EvaluatePurityPloidyFromAspcf(segmentation, Rho, Psi));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EvaluatePurityPloidyFromAspcf(null!, Rho, Psi));
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidyFromAspcf(segmentation, 1.2, Psi),
                "ONCO-ASCAT-001: a manual purity above 1 is rejected");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidyFromAspcf(segmentation, Rho, 0.0),
                "ONCO-ASCAT-001: the ploidy psi is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.EvaluatePurityPloidyFromAspcf(
                segmentation, Rho, Psi, sexModel: new AscatSexModelItem("XZ")),
                "MCP-ONCO-001 INV-6: only the documented ASCAT genders XX and XY are accepted");
        });
    }

    // D091 - ONCO-ASCAT-001 M4 / S1: scoring the planted segmentation at its own (rho0, psi0) = (0.80, 2.2) gives the
    // planted integer states, the supplied psi back, and a goodness of fit of 100 % because the ASCAT distance is 0.
    [Test]
    public void EvaluatePurityPloidyFromAspcf_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.EvaluatePurityPloidyFromAspcf(
            FitPurityPloidyFromAspcfTests.PlantedSegmentation(), Rho, Psi);

        Assert.Multiple(() =>
        {
            Assert.That(fit.Purity, Is.EqualTo(Rho),
                "ONCO-ASCAT-001: the rho_manual path reports the supplied rho (ascat.runAscat.R)");
            Assert.That(fit.Psi, Is.EqualTo(Psi),
                "ONCO-ASCAT-001: and the supplied psi (ascat.runAscat.R)");
            Assert.That(fit.Segments.Select(s => (s.MajorCopyNumber, s.MinorCopyNumber)),
                Is.EqualTo(new[] { (1, 1), (2, 0), (1, 1), (2, 1), (1, 1) }),
                "ONCO-ASCAT-001 M3: the planted integer states (ascat.runAscat.R seg_raw)");
            Assert.That(fit.GoodnessOfFit, Is.EqualTo(100.0).Within(1e-9),
                "ONCO-ASCAT-001 M4: d = 0 at the integer-state truth gives 100 % (Van Loo et al. 2010)");
        });
    }

    // D091 / ONCO-ASCAT-001 S1: the objective discriminates - the same segmentation scored at a wrong (rho, psi) has
    // a strictly lower goodness of fit.
    [Test]
    public void EvaluatePurityPloidyFromAspcf_Binding_GoodnessOfFitDiscriminatesTheTruth()
    {
        var segmentation = FitPurityPloidyFromAspcfTests.PlantedSegmentation();

        var atTruth = OncologyTools.EvaluatePurityPloidyFromAspcf(segmentation, Rho, Psi);
        var atWrong = OncologyTools.EvaluatePurityPloidyFromAspcf(segmentation, 0.30, 1.6);

        Assert.That(atTruth.GoodnessOfFit, Is.GreaterThan(atWrong.GoodnessOfFit),
            "ONCO-ASCAT-001 S1: the ASCAT objective is higher at the true (rho, psi) than at a wrong one");
    }

    #endregion
}
