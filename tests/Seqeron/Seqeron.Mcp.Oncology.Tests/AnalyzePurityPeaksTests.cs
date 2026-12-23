// MCP-ONCO-001 - MCP tool `analyze_purity_peaks` (delegates to OncologyAnalyzer.AnalyzePurityPeaks(IEnumerable<PurityPeakMutation>, double, PurityPeakOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 116)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S008 / D008 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md (section "CNAqc analyze_peaks - peak-based purity QC"), tests/TestSpecs/ONCO-PURITY-001.md
// Source: Antonello A et al. (2024), Genome Biology 25(1):38 (CNAqc 1.1.5, R/equations.R expected_vaf_peak and
//   delta_vaf_karyo): the expected VAF peak of a clonal mutation at multiplicity m on karyotype Major:minor is
//     v_m = m*pi / [2(1 - pi) + pi*(Major + minor)]
//   and its matching band half-width is
//     delta_m = 2*m*epsilon / [2 + pi*(ploidy - 2)]^2
//   with epsilon the purity error; https://doi.org/10.1186/s13059-024-03170-5
// The expected peaks and bands below are those two published equations written out at purity 0.7 and the default
// epsilon = 0.05 (the arithmetic is in the comments). They do not depend on the VAF distribution, only on the
// karyotype and the purity, so they are sourced independently of the KDE peak detector; the detector itself is
// locked against CNAqc 1.1.5 run in R by the backing unit (ONCO-PURITY-001), not here.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AnalyzePurityPeaksTests
{
    #region analyze_purity_peaks

    // S008 - schema: the mutations are required, the purity is in (0, 1], a VAF is in [0, 1], the copy numbers are
    // non-negative with Major >= minor, and the CNAqc parameters (purity error, VAF tolerance, kernel adjustment,
    // minimum karyotype size) stay in their documented ranges.
    [Test]
    public void AnalyzePurityPeaks_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnalyzePurityPeaks(PlantedMutations(), 0.7));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzePurityPeaks(null!, 0.7));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzePurityPeaks(PlantedMutations(), 0.0),
                "ONCO-PURITY-001: the purity QC'd is in (0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzePurityPeaks(PlantedMutations(), 1.2));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzePurityPeaks(
                [new PurityPeakMutationItem(-0.1, 1, 1)], 0.7), "a VAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzePurityPeaks(
                PlantedMutations(), 0.7, new PurityPeakOptionsItem { PurityError = 1.0 }),
                "ONCO-PURITY-001: the purity error epsilon is below 1");
        });
    }

    // D008 - ONCO-PURITY-001 (CNAqc expected_vaf_peak / delta_vaf_karyo at purity 0.7, epsilon 0.05):
    //   1:1 (ploidy 2), m = 1: v = 0.7 / (0.6 + 1.4) = 0.35; delta = 2*0.05 / (2 + 0.7*0)^2 = 0.1/4 = 0.025
    //   2:1 (ploidy 3), m = 1: v = 0.7 / (0.6 + 2.1) = 0.7/2.7 = 0.25925925925925924;
    //                          delta = 0.1 / (2 + 0.7)^2 = 0.1/7.29 = 0.013717421124828532
    //   2:1 (ploidy 3), m = 2: v = 1.4/2.7 = 0.51851851851851849; delta = 0.2/7.29 = 0.027434842249657063
    [Test]
    public void AnalyzePurityPeaks_Binding_InvokesSuccessfully()
    {
        var analysis = OncologyTools.AnalyzePurityPeaks(PlantedMutations(), 0.7);

        Assert.Multiple(() =>
        {
            Assert.That(analysis.Purity, Is.EqualTo(0.7),
                "MCP-ONCO-001: the purity under QC is echoed back to the model");
            Assert.That(
                analysis.Karyotypes.Select(k => (k.MajorCopyNumber, k.MinorCopyNumber, k.MutationCount)),
                Is.EqualTo(new[] { (1, 1, 150), (2, 1, 150) }),
                "ONCO-PURITY-001: both planted karyotypes clear the default gate of 100 mutations " +
                "(CNAqc analyze_peaks)");
            Assert.That(Expected(analysis, 1, 1, 1), Is.EqualTo(0.35).Within(1e-12),
                "ONCO-PURITY-001: 1:1 m = 1 at purity 0.7 peaks at 0.7/2 = 0.35 (CNAqc expected_vaf_peak)");
            Assert.That(Expected(analysis, 2, 1, 1), Is.EqualTo(0.25925925925925924).Within(1e-12),
                "ONCO-PURITY-001: 2:1 m = 1 peaks at 0.7/2.7 (CNAqc expected_vaf_peak)");
            Assert.That(Expected(analysis, 2, 1, 2), Is.EqualTo(0.51851851851851849).Within(1e-12),
                "ONCO-PURITY-001: 2:1 m = 2 peaks at 1.4/2.7 (CNAqc expected_vaf_peak)");
        });
    }

    // D008 / ONCO-PURITY-001: the matching bands are CNAqc's delta_vaf_karyo at the default purity error 0.05.
    [Test]
    public void AnalyzePurityPeaks_Binding_MatchingBandsFollowCnaqcDeltaVaf()
    {
        var analysis = OncologyTools.AnalyzePurityPeaks(PlantedMutations(), 0.7);

        Assert.Multiple(() =>
        {
            Assert.That(Delta(analysis, 1, 1, 1), Is.EqualTo(0.025).Within(1e-12),
                "ONCO-PURITY-001: 1:1 band = 2*1*0.05 / (2 + 0.7*0)^2 = 0.025 (CNAqc delta_vaf_karyo)");
            Assert.That(Delta(analysis, 2, 1, 1), Is.EqualTo(0.013717421124828532).Within(1e-12),
                "ONCO-PURITY-001: 2:1 m = 1 band = 0.1/7.29 (CNAqc delta_vaf_karyo)");
            Assert.That(Delta(analysis, 2, 1, 2), Is.EqualTo(0.027434842249657063).Within(1e-12),
                "ONCO-PURITY-001: 2:1 m = 2 band = 0.2/7.29 (CNAqc delta_vaf_karyo)");
        });
    }

    // D008 / ONCO-PURITY-001: epsilon only scales the bands - halving the purity error to 0.025 halves every band
    // and leaves the expected peaks untouched (CNAqc: epsilon does not enter expected_vaf_peak).
    [Test]
    public void AnalyzePurityPeaks_Binding_PurityErrorScalesOnlyTheBands()
    {
        var analysis = OncologyTools.AnalyzePurityPeaks(
            PlantedMutations(), 0.7, new PurityPeakOptionsItem { PurityError = 0.025 });

        Assert.Multiple(() =>
        {
            Assert.That(Expected(analysis, 1, 1, 1), Is.EqualTo(0.35).Within(1e-12),
                "ONCO-PURITY-001: epsilon does not enter the expected peak (CNAqc expected_vaf_peak)");
            Assert.That(Delta(analysis, 1, 1, 1), Is.EqualTo(0.0125).Within(1e-12),
                "ONCO-PURITY-001: the band is linear in epsilon (CNAqc delta_vaf_karyo)");
        });
    }

    // D008 / ONCO-PURITY-001: the karyotype gate of CNAqc analyze_peaks is an absolute mutation count - raising it
    // above both planted karyotypes leaves nothing to analyse.
    [Test]
    public void AnalyzePurityPeaks_Binding_KaryotypeGateClosesWhenTooFewMutations()
    {
        var analysis = OncologyTools.AnalyzePurityPeaks(
            PlantedMutations(), 0.7, new PurityPeakOptionsItem { MinAbsoluteKaryotypeMutations = 200 });

        Assert.That(analysis.Karyotypes, Is.Empty,
            "ONCO-PURITY-001: 150 mutations per karyotype are below the raised gate of 200 " +
            "(CNAqc analyze_peaks)");
    }

    private static double Expected(AnalyzePurityPeaksResult analysis, int major, int minor, int multiplicity) =>
        analysis.Matches.Single(m => m.MajorCopyNumber == major && m.MinorCopyNumber == minor
            && m.Multiplicity == multiplicity).ExpectedPeak;

    private static double Delta(AnalyzePurityPeaksResult analysis, int major, int minor, int multiplicity) =>
        analysis.Matches.Single(m => m.MajorCopyNumber == major && m.MinorCopyNumber == minor
            && m.Multiplicity == multiplicity).DeltaVaf;

    // A planted mutation set at purity 0.7: 150 heterozygous 1:1 mutations around the expected peak 0.35, and 150
    // 2:1 mutations split between the m = 1 peak (0.7/2.7) and the m = 2 peak (1.4/2.7). The jitter is a fixed
    // deterministic lattice, so the input carries no randomness; only the expected peaks and bands are asserted.
    private static PurityPeakMutationItem[] PlantedMutations()
    {
        var mutations = new List<PurityPeakMutationItem>();
        for (int i = 0; i < 150; i++)
        {
            mutations.Add(new PurityPeakMutationItem(0.35 + ((i % 7) - 3) * 0.004, 1, 1));
        }

        for (int i = 0; i < 75; i++)
        {
            mutations.Add(new PurityPeakMutationItem(0.7 / 2.7 + ((i % 7) - 3) * 0.004, 2, 1));
            mutations.Add(new PurityPeakMutationItem(1.4 / 2.7 + ((i % 7) - 3) * 0.004, 2, 1));
        }

        return [.. mutations];
    }

    #endregion
}
