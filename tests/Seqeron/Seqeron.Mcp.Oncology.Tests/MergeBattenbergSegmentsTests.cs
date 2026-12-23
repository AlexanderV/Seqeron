// MCP-ONCO-001 - MCP tool `merge_battenberg_segments` (delegates to OncologyAnalyzer.MergeBattenbergSegments(IReadOnlyList<BattenbergSegmentCall>, IReadOnlyList<PhasedBafSegmentedSnp>, IReadOnlyList<LogRProbe>, double, double, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 111; naming rule 7 - the Battenberg calls and segmented SNPs travel JSON in, JSON out between the chain's tools)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S154 / D154 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F60), tests/TestSpecs/ONCO-ASCAT-001.md section 19 (genome G1)
// Source: Wedge-lab/battenberg master (57a8f7e) R/fitcopynumber.R merge_segments (calc_nmin / calc_nmaj,
//   updateNeighbour, updateAround, checkStatus, merge_seg): two neighbouring segments are merged when they are no
//   more than 3 Mb apart, carry the same clonal solution and the same copy-number square, and a Welch t-test on their
//   logR and phased BAF (each needing more than 10 values) finds no significant difference at p < 0.05;
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// Every merged row below was printed with %.17g from those ORIGINAL R functions sourced verbatim in R 4.3.3 on genome
// G1 (ONCO-ASCAT-001 section 19), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MergeBattenbergSegmentsTests
{
    #region merge_battenberg_segments

    // S154 - schema: the calls, the segmented SNPs and the logR probes are required, the purity is in (0, 1], the
    // tumour ploidy is positive and the BAF option only accepts the three documented calc_seg_baf_option names
    // (INV-6: enums are matched as exact strings).
    [Test]
    public void MergeBattenbergSegments_Schema_ValidatesCorrectly()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();
        var calls = InitialCalls();

        Assert.DoesNotThrow(() => OncologyTools.MergeBattenbergSegments(
            calls, snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT,
            bafOption: BattenbergGenomeG1Data.BafOption));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MergeBattenbergSegments(
                null!, snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MergeBattenbergSegments(
                calls, null!, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT));
            Assert.Throws<ArgumentException>(() => OncologyTools.MergeBattenbergSegments(
                calls, snps, logR, 1.5, BattenbergGenomeG1Data.PsiT),
                "ONCO-ASCAT-001: the purity is in (0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.MergeBattenbergSegments(
                calls, snps, logR, BattenbergGenomeG1Data.Rho, 0.0),
                "ONCO-ASCAT-001: the tumour ploidy is positive");
            Assert.Throws<ArgumentException>(() => OncologyTools.MergeBattenbergSegments(
                calls, snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, bafOption: "Average"),
                "MCP-ONCO-001 INV-6: only Mean, Median and MedianUnlessExtreme are accepted");
        });
    }

    // D154 - ONCO-ASCAT-001 genome G1 (merge_segments run in R 4.3.3): the ten determine_copynumber segments collapse
    // to eight - the two chromosome-1 segments at 20000-810000 and 830000-1220000 merge because they carry the same
    // clonal 2:1 solution, and the two sub-clonal segments at 1240000-1730000 and 1750000-2190000 merge through the
    // t-test; the (2,0) pair on chromosome 2 is more than 3 Mb apart and is kept apart.
    [Test]
    public void MergeBattenbergSegments_Binding_InvokesSuccessfully()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var merge = OncologyTools.MergeBattenbergSegments(
            InitialCalls(), snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT,
            bafOption: BattenbergGenomeG1Data.BafOption);

        Assert.That(merge.Segments, Has.Count.EqualTo(8),
            "ONCO-ASCAT-001 G1: merge_segments leaves eight segments (R 4.3.3)");
        Assert.Multiple(() =>
        {
            Assert.That(merge.Segments.Select(s => (s.Chromosome, s.Start, s.End)), Is.EqualTo(new[]
            {
                ("1", 20_000L, 1_220_000L),
                ("1", 1_240_000L, 2_190_000L),
                ("1", 2_210_000L, 2_800_000L),
                ("1", 2_820_000L, 2_890_000L),
                ("1", 2_910_000L, 3_400_000L),
                ("2", 30_000L, 1_010_000L),
                ("2", 5_040_000L, 6_020_000L),
                ("2", 6_120_000L, 6_900_000L),
            }),
                "ONCO-ASCAT-001 G1: the merged extents in GenomeInfoDb seqlevel order (merge_segments in R)");
            Assert.That(merge.Segments[0].Baf, Is.EqualTo(0.62799468431472782).Within(1e-12),
                "ONCO-ASCAT-001 G1: BAF of the first merged segment (merge_segments in R)");
            Assert.That(merge.Segments[0].LogR, Is.EqualTo(0.14598358798027039).Within(1e-12),
                "ONCO-ASCAT-001 G1: LogR of the first merged segment (merge_segments in R)");
            Assert.That(merge.Segments[1].Baf, Is.EqualTo(0.66495712828636178).Within(1e-12),
                "ONCO-ASCAT-001 G1: BAF of the merged sub-clonal segment (merge_segments in R)");
            Assert.That(merge.Segments[1].LogR, Is.EqualTo(0.32379911823706192).Within(1e-12),
                "ONCO-ASCAT-001 G1: LogR of the merged sub-clonal segment (merge_segments in R)");
        });
    }

    // D154 / ONCO-ASCAT-001 G1: merge_segments keeps the first segment's clonal solution, so the merged rows carry
    // nMaj1_A:nMin1_A and frac1_A of the R output.
    [Test]
    public void MergeBattenbergSegments_Binding_KeepsTheFirstSegmentsSolution()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var merge = OncologyTools.MergeBattenbergSegments(
            InitialCalls(), snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT,
            bafOption: BattenbergGenomeG1Data.BafOption);

        Assert.Multiple(() =>
        {
            Assert.That(
                merge.Segments.Select(s => (s.Call.Fit.PrimaryState.MajorCopyNumber, s.Call.Fit.PrimaryState.MinorCopyNumber)),
                Is.EqualTo(new[] { (2, 1), (2, 1), (1, 1), (1, 0), (3, 1), (2, 0), (2, 0), (6, 1) }),
                "ONCO-ASCAT-001 G1: nMaj1_A:nMin1_A of the merged rows (merge_segments in R)");
            Assert.That(merge.Segments[1].Call.Fit.PrimaryState.CellFraction,
                Is.EqualTo(0.55421686746987697).Within(1e-12),
                "ONCO-ASCAT-001 G1: frac1_A is kept from the first of the merged segments (R 4.3.3)");
            Assert.That(merge.Segments[3].Call.Fit.PrimaryState.CellFraction,
                Is.EqualTo(0.30612244897959201).Within(1e-12),
                "ONCO-ASCAT-001 G1: frac1_A of the short sub-clonal segment (R 4.3.3)");
        });
    }

    // D154 / ONCO-ASCAT-001 G1: merge_segments also rewrites BAFseg, so the segmented SNPs it returns form one run
    // per merged segment with the merged BAF.
    [Test]
    public void MergeBattenbergSegments_Binding_RewritesTheSegmentedBaf()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var merge = OncologyTools.MergeBattenbergSegments(
            InitialCalls(), snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT,
            bafOption: BattenbergGenomeG1Data.BafOption);
        var runs = merge.SegmentedSnps
            .GroupBy(s => (s.Chromosome, s.BafSegment))
            .Select(g => (g.Key.Chromosome, Count: g.Count(), g.Key.BafSegment))
            .ToList();

        Assert.Multiple(() =>
        {
            Assert.That(runs.Select(r => r.Count), Is.EqualTo(new[] { 120, 95, 60, 8, 50, 50, 50, 40 }),
                "ONCO-ASCAT-001 G1: the SNP count of each merged BAFseg run (merge_segments in R)");
            Assert.That(runs[0].BafSegment, Is.EqualTo(0.62799468431472782).Within(1e-12),
                "ONCO-ASCAT-001 G1: BAFseg of the first merged run (merge_segments in R)");
            Assert.That(runs[1].BafSegment, Is.EqualTo(0.66495712828636178).Within(1e-12),
                "ONCO-ASCAT-001 G1: BAFseg of the merged sub-clonal run (merge_segments in R)");
        });
    }

    // The merge input is Battenberg's FIRST determine_copynumber pass over genome G1 after set.seed(2024)
    // (callSubclones step 1), reached here through the same two MCP tools the model would chain.
    private static IReadOnlyList<BattenbergSegmentCallItem> InitialCalls()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();
        return OncologyTools.FitSubclonalCopyNumberBootstrap(
            OncologyTools.BuildBattenbergSegments(snps, logR),
            BattenbergGenomeG1Data.Rho,
            BattenbergGenomeG1Data.PsiT,
            BattenbergGenomeG1Data.RSeed);
    }

    #endregion
}
