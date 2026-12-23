// MCP-ONCO-001 - MCP tool `fit_binomial_mixture` (delegates to OncologyAnalyzer.FitBinomialMixture(IReadOnlyList<int>, IReadOnlyList<int>, int, IReadOnlyList<int>?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 120, "seed required"; ASM-7: a wall-clock default becomes a REQUIRED integer seed at the tool)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S104 / D104 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md (section "BMix and n_bootstrap", FIN-B24 F63), tests/TestSpecs/ONCO-PURITY-001.md section 5.10
// Source: caravagnalab/BMix (R/bmixfit.R, bmixfit_EM.R, lib.R) as used by CNAqc 1.1.5 - a binomial mixture is fitted
//   for K = 1..4 components from a k-means (Hartigan-Wong, nstart = 100) start with a uniform jitter and one EM step,
//   and the fit is selected by the ICL; https://github.com/caravagnalab/BMix
// Source: Antonello A et al. (2024), Genome Biology 25(1):38 (CNAqc), which calls BMix for its mixture peaks;
//   https://doi.org/10.1186/s13059-024-03170-5
// Source: R `kmeans` stops with "more cluster centers than distinct data points" when K exceeds the number of
//   distinct frequencies, which is why BMix's runner drops those K; R 4.3.3 stats::kmeans.
// The grid shape below is the behaviour of BMix run in R recorded by the backing unit (ONCO-PURITY-001 section 5.10),
// not read off this library; the dataset-scale ICL and mean values are locked there against the R reference file
// TestData/CNAqc/cnaqc_bmix_R.txt.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitBinomialMixtureTests
{
    #region fit_binomial_mixture

    // S104 - schema / ASM-7: the seed is REQUIRED (BMix's k-means starts and jitter are random), the two read-count
    // lists are required and of equal length, an alternate count may not exceed its depth, and a depth is positive.
    [Test]
    public void FitBinomialMixture_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitBinomialMixture(
            [10, 10, 10, 30, 30, 30], [100, 100, 100, 100, 100, 100], seed: 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitBinomialMixture(null!, [10], seed: 1));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitBinomialMixture([1], null!, seed: 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.FitBinomialMixture([1, 2], [10], seed: 1),
                "ONCO-PURITY-001: one depth per alternate count");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitBinomialMixture([11], [10], seed: 1),
                "ONCO-PURITY-001: an alternate count cannot exceed its depth");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitBinomialMixture([1], [10], seed: 1, components: [0]),
                "ONCO-PURITY-001: a component count is at least 1");
        });
    }

    // D104 - ONCO-PURITY-001 section 5.10 (BMix run in R 4.3.3): with only two distinct frequencies (0.10 and 0.30 at
    // depth 100) R's kmeans stops for K = 3 and K = 4 with "more cluster centers than distinct data points", BMix's
    // runner retries and easypar drops those tasks, so the grid keeps the K = 1 and K = 2 fits and reports the
    // dropped ones as missing; the ICL then selects K = 2.
    [Test]
    public void FitBinomialMixture_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.FitBinomialMixture(
            [10, 10, 10, 30, 30, 30], [100, 100, 100, 100, 100, 100], seed: 1);

        Assert.Multiple(() =>
        {
            Assert.That(fit.Grid.Select(g => g is null), Is.EqualTo(new[]
            {
                false, false, false, false, true, true, true, true,
            }),
                "ONCO-PURITY-001 section 5.10: R kmeans drops K = 3 and K = 4 for two distinct frequencies " +
                "(BMix bmixfit)");
            Assert.That(fit.Best.Components, Is.EqualTo(2),
                "ONCO-PURITY-001 section 5.10: the ICL selects the two-component fit (BMix bmixfit)");
            Assert.That(fit.Best.Means, Has.Length.EqualTo(2),
                "ONCO-PURITY-001: a K-component fit reports K binomial means (BMix)");
            Assert.That(fit.Best.MixingProportions.Sum(), Is.EqualTo(1.0).Within(1e-12),
                "ONCO-PURITY-001: the mixing proportions of a BMix fit sum to 1");
        });
    }

    // D104 / ONCO-PURITY-001: the seed is the R `set.seed` value, so the same seed reproduces the same fit exactly -
    // the tool is deterministic in its arguments (ASM-7).
    [Test]
    public void FitBinomialMixture_Binding_SameSeedReproducesTheSameFit()
    {
        int[] alternateReads = [10, 10, 10, 30, 30, 30];
        int[] depths = [100, 100, 100, 100, 100, 100];

        var first = OncologyTools.FitBinomialMixture(alternateReads, depths, seed: 1);
        var again = OncologyTools.FitBinomialMixture(alternateReads, depths, seed: 1);

        Assert.Multiple(() =>
        {
            Assert.That(again.Best.Components, Is.EqualTo(first.Best.Components),
                "MCP-ONCO-001 ASM-7: the seed makes the fit reproducible (BMix set.seed)");
            Assert.That(again.Best.Means, Is.EqualTo(first.Best.Means),
                "MCP-ONCO-001 ASM-7: the same seed gives the same binomial means (BMix set.seed)");
            Assert.That(again.Best.Icl, Is.EqualTo(first.Best.Icl),
                "MCP-ONCO-001 ASM-7: the same seed gives the same ICL (BMix set.seed)");
        });
    }

    // D104 / ONCO-PURITY-001: the component grid is the caller's, BMix's K.Binomials - restricting it to a single K
    // leaves one fit per attempt and selects that K.
    [Test]
    public void FitBinomialMixture_Binding_ComponentGridIsTheCallersKBinomials()
    {
        var fit = OncologyTools.FitBinomialMixture(
            [10, 10, 10, 30, 30, 30], [100, 100, 100, 100, 100, 100], seed: 1, components: [1]);

        Assert.That(fit.Best.Components, Is.EqualTo(1),
            "ONCO-PURITY-001 section 5.10: with K.Binomials = 1 the ICL can only select one component (BMix)");
    }

    #endregion
}
