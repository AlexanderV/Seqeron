// MCP-ONCO-001 - MCP tool `analyze_subclonal_purity_peaks` (delegates to OncologyAnalyzer.AnalyzeSubclonalPurityPeaks(IEnumerable<SubclonalPeakSegment>, double, SubclonalPeakOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 119)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S010 / D010 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md (section "CNAqc analyze_peaks_general / analyze_peaks_subclonal", FIN-B24 F62), tests/TestSpecs/ONCO-PURITY-001.md section 5.9 (S1 chr1)
// Source: Antonello A et al. (2024), Genome Biology 25(1):38 (CNAqc 1.1.5, R/peak_algorithms.R
//   analyze_peaks_subclonal and R/equations.R expectations_subclonal) - for a segment carrying two subclones each
//   candidate evolutionary model (linear or branching) predicts one VAF peak per mutation genotype, shared peaks for
//   mutations present in both subclones and private peaks for mutations in one;
//   https://doi.org/10.1186/s13059-024-03170-5
// The expected peaks below are the output of CNAqc 1.1.5 (commit 4b7cea4a) run in R 4.3.3 on the ONCO-PURITY-001 S1
// chr1 configuration (2:1 at CCF 0.6 beside 1:1, purity 0.7), recorded in that unit's R reference file
// TestData/CNAqc/cnaqc_subclonal_R.txt - they depend only on the purity, the two karyotypes and the CCF, not on the
// VAF distribution. Nothing here is read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AnalyzeSubclonalPurityPeaksTests
{
    #region analyze_subclonal_purity_peaks

    // S010 - schema: the segments are required, the purity is in (0, 1], the CCF of the first subclone is in (0, 1),
    // both subclone karyotypes must be simple clonal karyotypes (CNAqc drops the rest at init), and VAFs are
    // fractions.
    [Test]
    public void AnalyzeSubclonalPurityPeaks_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnalyzeSubclonalPurityPeaks([PlantedSegment()], 0.7));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzeSubclonalPurityPeaks(null!, 0.7));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeSubclonalPurityPeaks([PlantedSegment()], 0.0),
                "ONCO-PURITY-001: the purity QC'd is in (0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeSubclonalPurityPeaks(
                [PlantedSegment() with { Ccf = 1.0 }], 0.7),
                "ONCO-PURITY-001: the first subclone's cell fraction is in (0, 1)");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeSubclonalPurityPeaks(
                [PlantedSegment() with { MajorCopyNumber = 5, MinorCopyNumber = 3 }], 0.7),
                "ONCO-PURITY-001: both subclone karyotypes must be simple clonal karyotypes (CNAqc init)");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeSubclonalPurityPeaks(
                [PlantedSegment() with { Vafs = [1.4] }], 0.7), "a VAF is a fraction in [0, 1]");
        });
    }

    // D010 - ONCO-PURITY-001 S1 chr1 (CNAqc 1.1.5 run in R): on a segment carrying 2:1 at CCF 0.6 beside 1:1 at a
    // purity of 0.7, the branching model A1B1 -> A1A2B1 | A1B1 predicts the four peaks
    // 0.11570247933884296 and 0.17355371900826447 (private to one subclone) and 0.28925619834710742 and
    // 0.46280991735537186 (shared by both).
    [Test]
    public void AnalyzeSubclonalPurityPeaks_Binding_InvokesSuccessfully()
    {
        var segments = OncologyTools.AnalyzeSubclonalPurityPeaks([PlantedSegment()], 0.7);
        var branching = segments.Single().ExpectedPeaks.Where(p => p.Model == "Branching").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(branching.Select(p => p.ExpectedPeak), Is.EqualTo(new[]
            {
                0.11570247933884296, 0.17355371900826447, 0.28925619834710742, 0.46280991735537186,
            }).Within(1e-12),
                "ONCO-PURITY-001 S1 chr1: the branching model's expected peaks at purity 0.7 " +
                "(CNAqc expectations_subclonal, 1.1.5 run in R)");
            Assert.That(branching.Select(p => p.Shared), Is.EqualTo(new[] { false, false, true, true }),
                "ONCO-PURITY-001 S1 chr1: the first two peaks are private to a subclone, the last two shared " +
                "(CNAqc analyze_peaks_subclonal)");
        });
    }

    // D010 / ONCO-PURITY-001 S1 chr1: CNAqc scores three candidate models for this configuration - two linear
    // orderings and one branching - each identified by its genotype path.
    [Test]
    public void AnalyzeSubclonalPurityPeaks_Binding_ScoresTheCnaqcCandidateModels()
    {
        var segment = OncologyTools.AnalyzeSubclonalPurityPeaks([PlantedSegment()], 0.7).Single();

        Assert.That(segment.Rankings.Select(m => m.ModelId), Is.EquivalentTo(new[]
        {
            "A1B1 -> A1A2B1 -> A2B1",
            "A1B1 -> A1A2B1 | A1B1",
            "A1B1 -> A1B1 -> A1A2B1",
        }),
            "ONCO-PURITY-001 S1 chr1: the three candidate evolutionary models of CNAqc 1.1.5 " +
            "(analyze_peaks_subclonal)");
    }

    // D010 / ONCO-PURITY-001: the segment gate of CNAqc analyze_peaks_subclonal is strict - a segment with no more
    // mutations than the minimum is not analysed (the unit's S1 chr7, with exactly 100, is left out).
    [Test]
    public void AnalyzeSubclonalPurityPeaks_Binding_SegmentGateIsStrict()
    {
        var segment = PlantedSegment() with { Vafs = [.. PlantedSegment().Vafs.Take(100)] };

        Assert.That(OncologyTools.AnalyzeSubclonalPurityPeaks([segment], 0.7), Is.Empty,
            "ONCO-PURITY-001: exactly 100 mutations do not exceed the minimum of 100 " +
            "(CNAqc analyze_peaks_subclonal)");
    }

    // The ONCO-PURITY-001 S1 chr1 configuration: 2:1 at CCF 0.6 beside 1:1, with 180 mutations planted on the four
    // expected peaks of the branching model on a fixed deterministic jitter lattice (no randomness). Only the
    // expected peaks, their shared/private roles and the candidate models are asserted, none of which depends on the
    // VAFs.
    private static SubclonalPeakSegmentItem PlantedSegment()
    {
        double[] peaks =
        [
            0.11570247933884296, 0.17355371900826447, 0.28925619834710742, 0.46280991735537186,
        ];
        double[] vafs = [.. Enumerable.Range(0, 180)
            .Select(i => peaks[i % 4] + ((i % 7) - 3) * 0.004)];

        return new SubclonalPeakSegmentItem("chr1", 1_000_000, 60_000_000, 2, 1, 1, 1, 0.6, vafs);
    }

    #endregion
}
