// MCP-ONCO-001 - MCP tool `identify_amplified_oncogenes_by_region` (delegates to OncologyAnalyzer.IdentifyAmplifiedOncogenes(IEnumerable<CopyNumberRegion>, IReadOnlyList<GeneLocus>?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S132 / D132 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md F49
// Source: GISTIC2 `genes_at.m` (broadinstitute/gistic2 master 26c590bd) with its default partial_hits = 1 - a
//   gene is reported when its locus overlaps the region at all, that is gene.start <= region.end and
//   gene.end >= region.start (closed intervals); https://github.com/broadinstitute/gistic2
// Source: Mermel CH et al. (2011), Genome Biology 12:R41 (GISTIC2.0);
//   https://doi.org/10.1186/gb-2011-12-4-r41
// Source: the panel coordinates are GENCODE v22 (GISTIC2 refgenes Gencode.v22.170324, GRCh38).
// The expected gene lists are the output of that original Octave function on the same regions
// (ONCO-CNA-002 F49), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyAmplifiedOncogenesByRegionTests
{
    #region identify_amplified_oncogenes_by_region

    // S132 - schema: the region list is required, coordinates must not be inverted, and a caller-supplied
    // gene panel (when given) must not be empty and must carry ordered loci.
    [Test]
    public void IdentifyAmplifiedOncogenesByRegion_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyAmplifiedOncogenesByRegion(
            [new CopyNumberRegionItem("17", 39_730_426, 39_800_000)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyAmplifiedOncogenesByRegion(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyAmplifiedOncogenesByRegion(
                [new CopyNumberRegionItem("17", 39_800_000, 39_730_426)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyAmplifiedOncogenesByRegion(
                [new CopyNumberRegionItem("17", 1, 2)], genePanel: []));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyAmplifiedOncogenesByRegion(
                [new CopyNumberRegionItem("17", 1, 2)],
                genePanel: [new GeneLocusItem("ERBB2", "17", 39_700_000, 39_600_000)]));
        });
    }

    // D132 - ONCO-CNA-002 F49 (GISTIC2 genes_at.m, partial_hits = 1, GENCODE v22 panel): a region is mapped
    // to every panel oncogene whose locus it touches, and one base past the locus is already outside it.
    //   17: 39,730,426-39,800,000   touches the ERBB2 end        -> ERBB2
    //   17: 39,730,427-39,800,000   one base past the ERBB2 end  -> none
    //   chr17: 39,600,000-39,687,914 touches the ERBB2 start     -> ERBB2
    //   17: 39,600,000-39,687,913    one base short of it        -> none
    //   12: 57,756,013-68,808,172   spans CDK4 and MDM2          -> MDM2, CDK4 (panel order)
    //   12: 57,756,014-68,808,171   one base inside both ends    -> none
    //   8: 127,736,000-127,740,000  inside MYC                   -> MYC
    [TestCase("17", 39_730_426L, 39_800_000L, new[] { "ERBB2" }, TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_TouchesErbb2End")]
    [TestCase("17", 39_730_427L, 39_800_000L, new string[0], TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_PastErbb2End")]
    [TestCase("chr17", 39_600_000L, 39_687_914L, new[] { "ERBB2" }, TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_TouchesErbb2Start")]
    [TestCase("17", 39_600_000L, 39_687_913L, new string[0], TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_ShortOfErbb2Start")]
    [TestCase("12", 57_756_013L, 68_808_172L, new[] { "MDM2", "CDK4" }, TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_Mdm2AndCdk4")]
    [TestCase("12", 57_756_014L, 68_808_171L, new string[0], TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_InsideBothEnds")]
    [TestCase("8", 127_736_000L, 127_740_000L, new[] { "MYC" }, TestName = "IdentifyAmplifiedOncogenesByRegion_Binding_Gistic2_InsideMyc")]
    public void IdentifyAmplifiedOncogenesByRegion_Binding_InvokesSuccessfully(
        string chromosome, long start, long end, string[] expected)
    {
        Assert.That(OncologyTools.IdentifyAmplifiedOncogenesByRegion(
            [new CopyNumberRegionItem(chromosome, start, end)]).Genes,
            Is.EqualTo(expected),
            "ONCO-CNA-002 F49: a gene is reported iff gene.start <= region.end and gene.end >= region.start " +
            "(GISTIC2 genes_at.m, partial_hits = 1; GENCODE v22 coordinates)");
    }

    // D132 / ONCO-CNA-002 F49: with locus overlap, an amplification elsewhere on 17q no longer reports
    // ERBB2, which the arm-level tool would - this is the difference the region overload exists for.
    [Test]
    public void IdentifyAmplifiedOncogenesByRegion_Binding_FocalElsewhereOnTheArmIsNotMapped()
    {
        Assert.That(OncologyTools.IdentifyAmplifiedOncogenesByRegion(
            [new CopyNumberRegionItem("17", 60_000_000, 61_000_000)]).Genes,
            Is.Empty,
            "ONCO-CNA-002 F49: 60-61 Mb on chr17 overlaps no panel oncogene locus, although it is on 17q " +
            "(GISTIC2 genes_at.m)");
    }

    // D132 / ONCO-CNA-002 F49: a caller-supplied panel replaces the built-in one and is applied with the
    // same closed-interval overlap rule.
    [Test]
    public void IdentifyAmplifiedOncogenesByRegion_Binding_CallerPanelReplacesTheBuiltInPanel()
    {
        var genes = OncologyTools.IdentifyAmplifiedOncogenesByRegion(
            [new CopyNumberRegionItem("17", 39_730_426, 39_800_000)],
            genePanel: [new GeneLocusItem("MYGENE", "17", 39_800_000, 39_900_000)]).Genes;

        Assert.That(genes, Is.EqualTo(new[] { "MYGENE" }),
            "ONCO-CNA-002 F49: the caller panel decides which loci are tested, with the same overlap rule " +
            "(GISTIC2 genes_at.m)");
    }

    #endregion
}
