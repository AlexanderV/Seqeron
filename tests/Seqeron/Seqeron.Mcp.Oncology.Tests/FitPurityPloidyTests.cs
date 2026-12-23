// MCP-ONCO-001 - MCP tool `fit_purity_ploidy` (delegates to OncologyAnalyzer.FitPurityPloidy(IReadOnlyList<AlleleSpecificSegmentSummary>, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S104 / D104 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md
// Source: Van Loo et al. (2010), ASCAT, PNAS 107:16910-16915 - the (rho, psi) grid search minimises the distance between the observed (logR, BAF) of each segment and the nearest integer allele-specific copy-number state; https://doi.org/10.1073/pnas.1009843107
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitPurityPloidyTests
{
    #region fit_purity_ploidy

    // S104 - schema: the segment list is required and non-empty, and the search bounds are ordered.
    [Test]
    public void FitPurityPloidy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitPurityPloidy(PlantedSegments()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitPurityPloidy(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.FitPurityPloidy(
                Array.Empty<AlleleSpecificSegmentSummaryItem>()));
        });
    }

    // D104 - ONCO-ASCAT-001 M2/M3/M4: the (logR, BAF) of the five planted segments is synthesised forward from
    // rho0 = 0.80 and psi0 = 2.2 with states (1,1), (2,0), (1,1), (2,1), (1,1), so the ASCAT grid search recovers
    // purity 0.80, ploidy 2.2, those integer states and a goodness of fit of ~100% (distance ~0).
    [Test]
    public void FitPurityPloidy_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.FitPurityPloidy(PlantedSegments());

        Assert.Multiple(() =>
        {
            Assert.That(fit.Purity, Is.EqualTo(0.80).Within(1e-6),
                "ONCO-ASCAT-001 M2: the grid search recovers the planted rho0 (Van Loo et al. 2010)");
            Assert.That(fit.Ploidy, Is.EqualTo(2.2).Within(1e-6), "ONCO-ASCAT-001 M2: the planted psi0");
            Assert.That(fit.Segments.Select(s => (s.MajorCopyNumber, s.MinorCopyNumber)),
                Is.EqualTo(new[] { (1, 1), (2, 0), (1, 1), (2, 1), (1, 1) }),
                "ONCO-ASCAT-001 M3: the planted integer (nA, nB) states");
            Assert.That(fit.GoodnessOfFit, Is.EqualTo(100.0).Within(1e-6),
                "ONCO-ASCAT-001 M4: a noise-free synthesis has distance ~0, so GoF ~100%");
        });
    }

    // ONCO-ASCAT-001 M2 dataset: each planted segment on its own chromosome, (logR, BAF) synthesised forward from
    // rho0 = 0.80 and psi0 = 2.2 by the ASCAT forward equations
    //   total = rho * (nA + nB) + 2 * (1 - rho);  D = rho * psi + 2 * (1 - rho)
    //   r = log2(total / D),  b = (rho * nB + (1 - rho)) / total
    // (Van Loo et al. 2010: the logR denominator is the sample's average total copy number, the tumour ploidy psi
    // mixed with the diploid normal, not psi alone - ascat.runAscat.R nA / nB). The MCP tool receives the resulting
    // summaries, not the planting parameters.
    private static AlleleSpecificSegmentSummaryItem[] PlantedSegments()
    {
        (string Chrom, int NA, int NB)[] planted =
        [
            ("1", 1, 1), ("2", 2, 0), ("3", 1, 1), ("4", 2, 1), ("5", 1, 1),
        ];

        const double Rho = 0.80;
        const double Psi = 2.2;

        return planted.Select((p, i) =>
        {
            double total = Rho * (p.NA + p.NB) + 2.0 * (1.0 - Rho);
            double d = Rho * Psi + 2.0 * (1.0 - Rho);
            double r = Math.Log2(total / d);
            double b = (Rho * p.NB + (1.0 - Rho)) / total;
            return new AlleleSpecificSegmentSummaryItem(p.Chrom, 1000L, 5000L, 5, r, b);
        }).ToArray();
    }

    #endregion
}
