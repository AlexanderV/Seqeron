// MCP-ONCO-001 - MCP tool `fit_purity_ploidy_from_aspcf` (delegates to OncologyAnalyzer.FitPurityPloidyFromAspcf(AspcfSegmentation, ...) - the two library overloads are folded into one tool with an optional sex model; no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 92-93, "2 overloads folded"; naming rule 7 - an AspcfSegmentation travels JSON in, JSON out)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S101 / D101 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md M2, M3, M4, S-ASPCF-2, S-ASPCF-3
// Source: Van Loo P et al. (2010), PNAS 107(39):16910-16915 (ASCAT) and VanLoo-lab/ascat ASCAT/R/ascat.runAscat.R -
//   the (rho, psi) grid search minimises the probe-weighted distance between each segment's (logR, BAF) and the
//   nearest integer allele-specific state, and reports 100*(1 - d/d_max) as the goodness of fit;
//   https://doi.org/10.1073/pnas.1009843107
// Source: VanLoo-lab/ascat ASCAT/R/ascat.aspcf.R - a chromosome with fewer than kmin = 6 heterozygous loci is a
//   single segment, so the planted genome below (5 loci per chromosome) yields one segment per planted state;
//   https://github.com/VanLoo-lab/ascat
// The planted (logR, BAF) are the exact algebraic inverse of the two published ASCAT equations, so the recovered
// purity, ploidy, integer states and the goodness of fit of 100 % follow from the source, not from this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitPurityPloidyFromAspcfTests
{
    private const double Rho = 0.80;
    private const double Psi = 2.2;

    #region fit_purity_ploidy_from_aspcf

    // S101 - schema: the segmentation is required, the search bounds are ordered with positive steps, and the
    // optional sex model only accepts the documented ASCAT genders (INV-6).
    [Test]
    public void FitPurityPloidyFromAspcf_Schema_ValidatesCorrectly()
    {
        var segmentation = PlantedSegmentation();

        Assert.DoesNotThrow(() => OncologyTools.FitPurityPloidyFromAspcf(segmentation));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitPurityPloidyFromAspcf(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.FitPurityPloidyFromAspcf(
                segmentation, purityMin: 0.9, purityMax: 0.2),
                "ONCO-ASCAT-001: the purity bounds must be ordered");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitPurityPloidyFromAspcf(
                segmentation, ploidyStep: 0.0), "ONCO-ASCAT-001: the ploidy grid step is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitPurityPloidyFromAspcf(
                segmentation, sexModel: new AscatSexModelItem("XZ")),
                "MCP-ONCO-001 INV-6: only the documented ASCAT genders XX and XY are accepted");
        });
    }

    // D101 - ONCO-ASCAT-001 M2/M3/M4: the ASPCF segmentation of the planted genome (one segment per chromosome, each
    // sitting exactly on an integer state at rho0 = 0.80 and psi0 = 2.2) is fitted back to purity 0.80, ploidy 2.2,
    // the states (1,1), (2,0), (1,1), (2,1), (1,1) and a goodness of fit of 100 %.
    [Test]
    public void FitPurityPloidyFromAspcf_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.FitPurityPloidyFromAspcf(PlantedSegmentation());

        Assert.Multiple(() =>
        {
            Assert.That(fit.Purity, Is.EqualTo(Rho).Within(1e-6),
                "ONCO-ASCAT-001 M2: the grid search recovers the planted rho0 (Van Loo et al. 2010)");
            Assert.That(fit.Ploidy, Is.EqualTo(Psi).Within(1e-6),
                "ONCO-ASCAT-001 M2: and the planted psi0, the probe-weighted mean total copy number");
            Assert.That(fit.Segments.Select(s => (s.MajorCopyNumber, s.MinorCopyNumber)),
                Is.EqualTo(new[] { (1, 1), (2, 0), (1, 1), (2, 1), (1, 1) }),
                "ONCO-ASCAT-001 M3: the planted integer (nA, nB) states (ascat.runAscat.R seg_raw)");
            Assert.That(fit.GoodnessOfFit, Is.EqualTo(100.0).Within(1e-6),
                "ONCO-ASCAT-001 M4: the distance is 0 at the integer-state truth, so GoF is 100 %");
        });
    }

    // D101 / ONCO-ASCAT-001 S-ASPCF-3: the fit runs on the segments of the segmentation, so the five planted
    // chromosomes of five loci each give five segments of five probes.
    [Test]
    public void FitPurityPloidyFromAspcf_Binding_UsesTheSegmentationsSegments()
    {
        var segmentation = PlantedSegmentation();

        Assert.Multiple(() =>
        {
            Assert.That(segmentation.Segments, Has.Count.EqualTo(5),
                "ONCO-ASCAT-001 S-ASPCF-3: a chromosome with fewer than 6 heterozygous loci is one segment " +
                "(ascat.aspcf)");
            Assert.That(OncologyTools.FitPurityPloidyFromAspcf(segmentation).Segments, Has.Count.EqualTo(5),
                "ONCO-ASCAT-001 M3: one emitted segment per planted segment (ascat.runAscat.R)");
        });
    }

    // The ONCO-ASCAT-001 planted-truth genome, segmented through the ASPCF tool the model would chain: five
    // single-segment chromosomes with integer states 1:1, 2:0, 1:1, 2:1 and 1:1, five loci each, whose (logR, BAF) is
    // the exact algebraic inverse of the published ASCAT equations at rho0 = 0.80 and psi0 = 2.2 (gamma = 1):
    //   total = rho*(nA + nB) + 2*(1 - rho);  D = rho*psi + 2*(1 - rho)
    //   r = log2(total / D);  b = (rho*nB + (1 - rho)) / total
    internal static AspcfSegmentationItem PlantedSegmentation() =>
        OncologyTools.SegmentAlleleSpecificAspcf(PlantedLoci(), penalty: 70.0, seed: 1);

    internal static AlleleSpecificLocusItem[] PlantedLoci()
    {
        (string Chromosome, int NA, int NB)[] planted =
        [
            ("1", 1, 1), ("2", 2, 0), ("3", 1, 1), ("4", 2, 1), ("5", 1, 1),
        ];

        var loci = new List<AlleleSpecificLocusItem>();
        foreach (var p in planted)
        {
            double total = Rho * (p.NA + p.NB) + 2.0 * (1.0 - Rho);
            double d = (Rho * Psi) + (2.0 * (1.0 - Rho));
            double r = Math.Log2(total / d);
            double b = ((Rho * p.NB) + (1.0 - Rho)) / total;
            for (int i = 0; i < 5; i++)
            {
                loci.Add(new AlleleSpecificLocusItem(p.Chromosome, 1000L + (i * 1000L), r, b));
            }
        }

        return [.. loci];
    }

    #endregion
}
