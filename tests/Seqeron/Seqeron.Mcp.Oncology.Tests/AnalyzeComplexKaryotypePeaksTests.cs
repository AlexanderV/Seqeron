// MCP-ONCO-001 - MCP tool `analyze_complex_karyotype_peaks` (delegates to OncologyAnalyzer.AnalyzeComplexKaryotypePeaks(IEnumerable<PurityPeakMutation>, double, PurityPeakOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 117)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S006 / D006 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md (section "CNAqc analyze_peaks_general / analyze_peaks_subclonal", FIN-B24 F62), tests/TestSpecs/ONCO-PURITY-001.md section 5.9
// Source: Antonello A et al. (2024), Genome Biology 25(1):38 (CNAqc 1.1.5, R/peak_algorithms.R
//   analyze_peaks_general and R/equations.R): for a complex clonal karyotype the expected VAF peaks are
//     v_m = m*pi / [2(1 - pi) + pi*ploidy],  m = 1 .. max(Major, minor, 1)
//   an expected peak counts as matched when |x - v_m| < epsilon for some data peak, and the karyotype passes QC
//   when at least half of its expected peaks are matched; https://doi.org/10.1186/s13059-024-03170-5
// The expected peaks below are that published equation written out at purity 0.6 (the arithmetic is in the
// comments); they depend only on the karyotype and the purity, not on the VAF distribution, so they are sourced
// independently of the KDE peak detector, which the backing unit locks against CNAqc 1.1.5 run in R.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AnalyzeComplexKaryotypePeaksTests
{
    #region analyze_complex_karyotype_peaks

    // S006 - schema: the mutations are required, the purity is in (0, 1], a VAF is a fraction, copy numbers are
    // non-negative with Major >= minor, and the purity error stays below 1.
    [Test]
    public void AnalyzeComplexKaryotypePeaks_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnalyzeComplexKaryotypePeaks(PlantedMutations(), 0.6));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzeComplexKaryotypePeaks(null!, 0.6));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeComplexKaryotypePeaks(PlantedMutations(), 0.0),
                "ONCO-PURITY-001: the purity QC'd is in (0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeComplexKaryotypePeaks(
                [new PurityPeakMutationItem(-0.1, 3, 1)], 0.6), "a VAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeComplexKaryotypePeaks(
                PlantedMutations(), 0.6, new PurityPeakOptionsItem { PurityError = 1.0 }),
                "ONCO-PURITY-001: the purity error epsilon is below 1");
        });
    }

    // D006 - ONCO-PURITY-001 (CNAqc analyze_peaks_general at purity 0.6):
    //   3:1 (ploidy 4): v_m = m*0.6 / (0.8 + 2.4) = 0.1875m for m = 1, 2, 3
    //                   -> 0.18749999999999997, 0.37499999999999994, 0.56249999999999989
    //   4:1 (ploidy 5): v_m = m*0.6 / (0.8 + 3.0) = m*0.6/3.8 for m = 1 .. 4
    //                   -> 0.15789473684210525, 0.31578947368421051, 0.47368421052631576, 0.63157894736842102
    [Test]
    public void AnalyzeComplexKaryotypePeaks_Binding_InvokesSuccessfully()
    {
        var analysis = OncologyTools.AnalyzeComplexKaryotypePeaks(PlantedMutations(), 0.6);

        Assert.Multiple(() =>
        {
            Assert.That(analysis.Ran, Is.True,
                "ONCO-PURITY-001: a complex karyotype with more than 100 mutations opens the CNAqc gate");
            Assert.That(analysis.Karyotypes.Select(k => (k.MajorCopyNumber, k.MinorCopyNumber)),
                Is.EquivalentTo(new[] { (3, 1), (4, 1) }),
                "ONCO-PURITY-001: both complex karyotypes clear the 100-mutation minimum " +
                "(CNAqc analyze_peaks_general)");
            Assert.That(Peaks(analysis, 3, 1), Is.EqualTo(new[]
            {
                0.18749999999999997, 0.37499999999999994, 0.56249999999999989,
            }).Within(1e-12),
                "ONCO-PURITY-001: 3:1 at purity 0.6 expects m*0.6/3.2 for m = 1, 2, 3 (CNAqc equations.R)");
            Assert.That(Peaks(analysis, 4, 1), Is.EqualTo(new[]
            {
                0.15789473684210525, 0.31578947368421051, 0.47368421052631576, 0.63157894736842102,
            }).Within(1e-12),
                "ONCO-PURITY-001: 4:1 at purity 0.6 expects m*0.6/3.8 for m = 1 .. 4 (CNAqc equations.R)");
        });
    }

    // D006 / ONCO-PURITY-001: the gate of CNAqc analyze_peaks is strict - a minimum above both karyotypes' counts
    // closes it, and nothing is analysed.
    [Test]
    public void AnalyzeComplexKaryotypePeaks_Binding_GateClosesWhenTooFewMutations()
    {
        var analysis = OncologyTools.AnalyzeComplexKaryotypePeaks(
            PlantedMutations(), 0.6, new PurityPeakOptionsItem { MinAbsoluteKaryotypeMutations = 200 });

        Assert.Multiple(() =>
        {
            Assert.That(analysis.Ran, Is.False,
                "ONCO-PURITY-001: 150 mutations per karyotype do not exceed a minimum of 200 " +
                "(CNAqc analyze_peaks gate)");
            Assert.That(analysis.Karyotypes, Is.Empty,
                "ONCO-PURITY-001: a closed gate analyses no karyotype");
        });
    }

    // D006 / ONCO-PURITY-001: the five simple clonal karyotypes (1:0, 1:1, 2:0, 2:1, 2:2) are never analysed here -
    // they belong to `analyze_purity_peaks` (CNAqc analyze_peaks_common), so a planted 1:1 karyotype of the same
    // size is left out of this result.
    [Test]
    public void AnalyzeComplexKaryotypePeaks_Binding_SimpleKaryotypesAreNotAnalysedHere()
    {
        PurityPeakMutationItem[] withSimple =
        [
            .. PlantedMutations(),
            .. Enumerable.Range(0, 150).Select(i => new PurityPeakMutationItem(0.3 + ((i % 7) - 3) * 0.004, 1, 1)),
        ];

        var analysis = OncologyTools.AnalyzeComplexKaryotypePeaks(withSimple, 0.6);

        Assert.That(analysis.Karyotypes.Select(k => (k.MajorCopyNumber, k.MinorCopyNumber)),
            Is.EquivalentTo(new[] { (3, 1), (4, 1) }),
            "ONCO-PURITY-001: analyze_peaks_general skips the five simple clonal karyotypes (CNAqc 1.1.5)");
    }

    private static double[] Peaks(AnalyzeComplexKaryotypePeaksResult analysis, int major, int minor) =>
        [.. analysis.ExpectedPeaks
            .Where(p => p.MajorCopyNumber == major && p.MinorCopyNumber == minor)
            .OrderBy(p => p.Multiplicity)
            .Select(p => p.ExpectedPeak)];

    // A planted mutation set at purity 0.6: 150 mutations on a 3:1 karyotype and 150 on a 4:1 karyotype, each split
    // evenly over that karyotype's expected peaks on a fixed deterministic jitter lattice (no randomness). Only the
    // expected peaks, the gate and the karyotype selection are asserted.
    private static PurityPeakMutationItem[] PlantedMutations()
    {
        var mutations = new List<PurityPeakMutationItem>();
        for (int i = 0; i < 150; i++)
        {
            double peak = (1 + (i % 3)) * 0.6 / 3.2;
            mutations.Add(new PurityPeakMutationItem(peak + ((i % 7) - 3) * 0.004, 3, 1));
        }

        for (int i = 0; i < 150; i++)
        {
            double peak = (1 + (i % 4)) * 0.6 / 3.8;
            mutations.Add(new PurityPeakMutationItem(peak + ((i % 7) - 3) * 0.004, 4, 1));
        }

        return [.. mutations];
    }

    #endregion
}
