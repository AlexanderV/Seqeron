// MCP-ONCO-001 - MCP tool `mask_high_copy_number_segments` (delegates to OncologyAnalyzer.MaskHighCopyNumberSegments(IReadOnlyList<BattenbergSegmentCall>, IReadOnlyList<PhasedBafSegmentedSnp>, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 112; naming rule 7 - the Battenberg calls and segmented SNPs travel JSON in, JSON out between the chain's tools)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S152 / D152 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F60), tests/TestSpecs/ONCO-ASCAT-001.md section 19 (genome G1)
// Source: Wedge-lab/battenberg master (57a8f7e) R/fitcopynumber.R mask_high_cn_segments: a segment whose copy number
//   exceeds max_allowed_state has its copy numbers set to NA and its SNPs' BAFseg to NA, and masked_count /
//   masked_size report how many segments and how many bases were masked; the SNP range is half-open at the start
//   (startpos < Position), so the segment's first SNP keeps its BAFseg; https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// The masked counts and the masked extent below are the output of that ORIGINAL R function sourced verbatim in
// R 4.3.3 on genome G1 (ONCO-ASCAT-001 section 19), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MaskHighCopyNumberSegmentsTests
{
    #region mask_high_copy_number_segments

    // S152 - schema: the calls and the segmented SNPs are required and the maximum allowed state must be positive
    // (Battenberg's default is 250).
    [Test]
    public void MaskHighCopyNumberSegments_Schema_ValidatesCorrectly()
    {
        var (calls, snps) = MergedCalls();

        Assert.DoesNotThrow(() => OncologyTools.MaskHighCopyNumberSegments(calls, snps, maxAllowedState: 5));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MaskHighCopyNumberSegments(null!, snps, 250));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MaskHighCopyNumberSegments(calls, null!, 250));
            Assert.Throws<ArgumentException>(() => OncologyTools.MaskHighCopyNumberSegments(calls, snps, 0),
                "ONCO-ASCAT-001: max_allowed_state is a positive copy number");
        });
    }

    // D152 - ONCO-ASCAT-001 genome G1 (mask_high_cn_segments run in R 4.3.3): with max_allowed_state 5 the 6:1
    // segment at chromosome 2, 6120000-6900000 is masked - masked_count 1, masked_size 780000 - and 39 of its 40 SNPs
    // lose their BAFseg, because the start of the range is half-open.
    [Test]
    public void MaskHighCopyNumberSegments_Binding_InvokesSuccessfully()
    {
        var (calls, snps) = MergedCalls();

        var mask = OncologyTools.MaskHighCopyNumberSegments(calls, snps, BattenbergGenomeG1Data.MaxState);

        Assert.Multiple(() =>
        {
            Assert.That(mask.MaskedCount, Is.EqualTo(1),
                "ONCO-ASCAT-001 G1: one segment exceeds max_allowed_state 5 (mask_high_cn_segments in R)");
            Assert.That(mask.MaskedSize, Is.EqualTo(780_000L),
                "ONCO-ASCAT-001 G1: masked_size = 6900000 - 6120000 (mask_high_cn_segments in R)");
            Assert.That(mask.SegmentedSnps.Count(s => double.IsNaN(s.BafSegment)), Is.EqualTo(39),
                "ONCO-ASCAT-001 G1: 39 of the segment's 40 SNPs lose BAFseg - startpos < Position " +
                "(mask_high_cn_segments in R)");
            Assert.That(mask.Calls.Count(c => c.IsMasked), Is.EqualTo(1),
                "ONCO-ASCAT-001 G1: exactly the 6:1 segment is flagged (mask_high_cn_segments in R)");
            Assert.That(mask.Calls.Single(c => c.IsMasked).Fit.Segment.Chromosome, Is.EqualTo("2"),
                "ONCO-ASCAT-001 G1: the masked segment is on chromosome 2 (R 4.3.3)");
            Assert.That(
                (mask.Calls.Single(c => c.IsMasked).Fit.Segment.Start, mask.Calls.Single(c => c.IsMasked).Fit.Segment.End),
                Is.EqualTo((6_120_000L, 6_900_000L)),
                "ONCO-ASCAT-001 G1: the masked extent (R 4.3.3)");
        });
    }

    // D152 / ONCO-ASCAT-001 G1: a masked call reports NA copy numbers, which INV-7 turns into JSON nulls while the
    // cell fraction column is kept.
    [Test]
    public void MaskHighCopyNumberSegments_Binding_MaskedCopyNumbersAreNull()
    {
        var (calls, snps) = MergedCalls();

        var masked = OncologyTools.MaskHighCopyNumberSegments(calls, snps, BattenbergGenomeG1Data.MaxState)
            .Calls.Single(c => c.IsMasked);

        Assert.Multiple(() =>
        {
            Assert.That(masked.Solutions[0].MajorCopyNumber1, Is.Null,
                "ONCO-ASCAT-001 G1: mask_high_cn_segments sets nMaj1_A to NA " +
                "(MCP-ONCO-001 INV-7: JSON null reaches the model)");
            Assert.That(masked.Solutions[0].MinorCopyNumber1, Is.Null,
                "ONCO-ASCAT-001 G1: and nMin1_A to NA (INV-7)");
            Assert.That(masked.Solutions[0].Fraction1, Is.EqualTo(1.0),
                "ONCO-ASCAT-001 G1: frac1_A is kept at 1 for the clonal segment (R 4.3.3)");
        });
    }

    // D152 / ONCO-ASCAT-001 G1: at Battenberg's default of 250 the 6:1 segment is well within the limit, so nothing
    // is masked.
    [Test]
    public void MaskHighCopyNumberSegments_Binding_DefaultLimitMasksNothing()
    {
        var (calls, snps) = MergedCalls();

        var mask = OncologyTools.MaskHighCopyNumberSegments(calls, snps, maxAllowedState: 250);

        Assert.Multiple(() =>
        {
            Assert.That(mask.MaskedCount, Is.Zero,
                "ONCO-ASCAT-001 G1: the 6:1 segment is kept at the default 250 (mask_high_cn_segments in R)");
            Assert.That(mask.MaskedSize, Is.Zero, "ONCO-ASCAT-001 G1: nothing masked, so masked_size is 0");
            Assert.That(mask.SegmentedSnps.Any(s => double.IsNaN(s.BafSegment)), Is.False,
                "ONCO-ASCAT-001 G1: every SNP keeps its BAFseg (R 4.3.3)");
        });
    }

    // The masking input is Battenberg's SECOND determine_copynumber pass over genome G1 (callSubclones step 4),
    // reached here through the same MCP tools the model would chain. The copy-number states of that pass do not
    // depend on the RNG stream, so a fresh seed is used for the bootstrap columns (as the backing unit does).
    private static (IReadOnlyList<BattenbergSegmentCallItem> Calls, IReadOnlyList<PhasedBafSegmentedSnpItem> Snps) MergedCalls()
    {
        var (snps, logR) = BattenbergGenomeG1Data.Generate();
        var initial = OncologyTools.FitSubclonalCopyNumberBootstrap(
            OncologyTools.BuildBattenbergSegments(snps, logR),
            BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, BattenbergGenomeG1Data.RSeed);
        var merge = OncologyTools.MergeBattenbergSegments(
            initial, snps, logR, BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT,
            bafOption: BattenbergGenomeG1Data.BafOption);
        var second = OncologyTools.FitSubclonalCopyNumberBootstrap(
            OncologyTools.BuildBattenbergSegments(merge.SegmentedSnps, logR),
            BattenbergGenomeG1Data.Rho, BattenbergGenomeG1Data.PsiT, seed: 1);

        return (second, merge.SegmentedSnps);
    }

    #endregion
}
