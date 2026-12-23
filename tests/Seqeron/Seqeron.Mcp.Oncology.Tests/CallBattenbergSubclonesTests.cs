// MCP-ONCO-001 - MCP tool `call_battenberg_subclones` (delegates to OncologyAnalyzer.CallBattenbergSubclones(IReadOnlyList<PhasedBafSegmentedSnp>, IReadOnlyList<LogRProbe>, double, double, int, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 113, "seed required"; ASM-7: a wall-clock default becomes a REQUIRED integer seed at the tool)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S029 / D029 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F61), tests/TestSpecs/ONCO-ASCAT-001.md section 20 (genome G1)
// Source: Wedge-lab/battenberg master (57a8f7e) R/fitcopynumber.R callSubclones - set.seed(seed), then
//   determine_copynumber, merge_segments, determine_copynumber and mask_high_cn_segments, with ONE RNG stream across
//   both determine_copynumber calls, so the final bootstrap columns depend on the draws the first call consumed;
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// Every value below was printed with %.17g from that ORIGINAL driver sourced verbatim in R 4.3.3 (R's
// Mersenne-Twister stream reproduced exactly) on genome G1, not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CallBattenbergSubclonesTests
{
    #region call_battenberg_subclones

    // S029 - schema / ASM-7: the seed is REQUIRED (the driver calls set.seed before the whole chain), the segmented
    // SNPs and the logR probes are required, the purity is in (0, 1], the tumour ploidy is positive, the permutation
    // count is positive and the BAF option only accepts the documented calc_seg_baf_option names (INV-6).
    [Test]
    public void CallBattenbergSubclones_Schema_ValidatesCorrectly()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        Assert.DoesNotThrow(() => OncologyTools.CallBattenbergSubclones(
            snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed,
            maxAllowedState: BattenbergGenomeG1Data.MaxState, bafOption: BattenbergGenomeG1Data.BafOption));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallBattenbergSubclones(
                null!, logR, 0.85, 3.1, 1));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallBattenbergSubclones(
                snps, null!, 0.85, 3.1, 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.CallBattenbergSubclones(
                snps, logR, 1.5, 3.1, 1), "ONCO-ASCAT-001: the purity is in (0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.CallBattenbergSubclones(
                snps, logR, 0.85, 3.1, 1, permutations: 0),
                "ONCO-ASCAT-001 F41: the bootstrap needs at least one permutation");
            Assert.Throws<ArgumentException>(() => OncologyTools.CallBattenbergSubclones(
                snps, logR, 0.85, 3.1, 1, bafOption: "Average"),
                "MCP-ONCO-001 INV-6: only Mean, Median and MedianUnlessExtreme are accepted");
        });
    }

    // D029 - ONCO-ASCAT-001 genome G1 (callSubclones run in R 4.3.3 after set.seed(2024)): the driver's four steps
    // leave eight merged segments, of which the 6:1 segment at chromosome 2, 6120000-6900000 is masked at
    // max_allowed_state 5 (masked_count 1, masked_size 780000).
    [Test]
    public void CallBattenbergSubclones_Binding_InvokesSuccessfully()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var result = OncologyTools.CallBattenbergSubclones(
            snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed,
            maxAllowedState: BattenbergGenomeG1Data.MaxState, bafOption: BattenbergGenomeG1Data.BafOption);

        Assert.Multiple(() =>
        {
            Assert.That(result.InitialCalls, Has.Count.EqualTo(10),
                "ONCO-ASCAT-001 G1: the first determine_copynumber finds ten segments (R 4.3.3)");
            Assert.That(result.Merge.Segments.Select(s => (s.Chromosome, s.Start, s.End)), Is.EqualTo(new[]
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
                "ONCO-ASCAT-001 G1: the merged extents of callSubclones step 2 (R 4.3.3)");
            Assert.That((result.Mask.MaskedCount, result.Mask.MaskedSize), Is.EqualTo((1, 780_000L)),
                "ONCO-ASCAT-001 G1: masked_count / masked_size of callSubclones step 5 (R 4.3.3)");
            Assert.That(result.Calls, Has.Count.EqualTo(8),
                "ONCO-ASCAT-001 G1: the final table has one row per merged segment (R 4.3.3)");
        });
    }

    // D029 - ONCO-ASCAT-001 G1: the final table's first row is the merged clonal 2:1 segment with the R values for
    // BAF, logR, p-value and total copy number, and its last row is the masked 6:1 segment whose copy numbers are NA.
    [Test]
    public void CallBattenbergSubclones_Binding_FinalTableMatchesBattenberg()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var result = OncologyTools.CallBattenbergSubclones(
            snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed,
            maxAllowedState: BattenbergGenomeG1Data.MaxState, bafOption: BattenbergGenomeG1Data.BafOption);
        var first = result.Calls[0];
        var last = result.Calls[7];

        Assert.Multiple(() =>
        {
            Assert.That(first.Baf, Is.EqualTo(0.62799468431472805).Within(1e-12),
                "ONCO-ASCAT-001 G1 final row 1: BAF (callSubclones in R)");
            Assert.That(first.Fit.Segment.MeanLogR, Is.EqualTo(0.14598358798027).Within(1e-12),
                "ONCO-ASCAT-001 G1 final row 1: LogR (callSubclones in R)");
            Assert.That(first.PValue, Is.EqualTo(1.0),
                "ONCO-ASCAT-001 G1 final row 1: pval 1 - a clonal segment (callSubclones in R)");
            Assert.That(first.TotalCopyNumber, Is.EqualTo(2.9681330471709799).Within(1e-12),
                "ONCO-ASCAT-001 G1 final row 1: ntot (callSubclones in R)");
            Assert.That((first.Fit.PrimaryState.MajorCopyNumber, first.Fit.PrimaryState.MinorCopyNumber),
                Is.EqualTo((2, 1)), "ONCO-ASCAT-001 G1 final row 1: nMaj1_A:nMin1_A (callSubclones in R)");
            Assert.That(last.TotalCopyNumber, Is.EqualTo(6.8812481338198497).Within(1e-12),
                "ONCO-ASCAT-001 G1 final row 8: ntot of the masked 6:1 segment (callSubclones in R)");
            Assert.That(last.Solutions[0].MajorCopyNumber1, Is.Null,
                "ONCO-ASCAT-001 G1 final row 8: the masked copy numbers are NA " +
                "(MCP-ONCO-001 INV-7: JSON null)");
        });
    }

    // D029 - ONCO-ASCAT-001 G1 (F41 caveat): the second determine_copynumber CONTINUES the seeded stream instead of
    // re-seeding, so the driver's bootstrap columns are the R ones and differ from a freshly seeded second pass, while
    // the cell fraction tau, which does not depend on the RNG, is identical.
    [Test]
    public void CallBattenbergSubclones_Binding_SecondPassContinuesTheSeededStream()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();

        var result = OncologyTools.CallBattenbergSubclones(
            snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed,
            maxAllowedState: BattenbergGenomeG1Data.MaxState, bafOption: BattenbergGenomeG1Data.BafOption);
        var fresh = OncologyTools.FitSubclonalCopyNumberBootstrap(
            OncologyTools.BuildBattenbergSegments(result.Merge.SegmentedSnps, logR),
            BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed);
        int subclonal = result.Calls.Select((c, i) => (Call: c, Index: i)).First(t => t.Call.Fit.IsSubclonal).Index;

        Assert.Multiple(() =>
        {
            Assert.That(fresh[subclonal].Solutions[0].Fraction1,
                Is.EqualTo(result.Calls[subclonal].Solutions[0].Fraction1),
                "ONCO-ASCAT-001 F41: tau does not depend on the RNG stream (Battenberg)");
            Assert.That(result.Calls[subclonal].Solutions[0].FractionBootstrapSd,
                Is.EqualTo(0.039088938618727802).Within(1e-12),
                "ONCO-ASCAT-001 G1 final row 2: SDfrac_A_BS of the continued stream (callSubclones in R)");
            Assert.That(fresh[subclonal].Solutions[0].FractionBootstrapSd,
                Is.Not.EqualTo(result.Calls[subclonal].Solutions[0].FractionBootstrapSd),
                "ONCO-ASCAT-001 F41: a re-seeded second pass draws different resamples (Battenberg)");
        });
    }

    #endregion
}
