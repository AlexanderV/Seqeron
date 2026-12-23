// MCP-ONCO-001 - MCP tool `identify_deleted_tumor_suppressors_by_region` (delegates to OncologyAnalyzer.IdentifyDeletedTumorSuppressors(IEnumerable<CopyNumberRegion>, IReadOnlyList<GeneLocus>?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S135a / D135a (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-003 - docs/Evidence/ONCO-CNA-003-Evidence.md, tests/TestSpecs/ONCO-CNA-003.md F49
// Source: GISTIC2 `genes_at.m` (broadinstitute/gistic2 master 26c590bd), default partial_hits = 1 - a gene is
//   reported when its locus overlaps the region at all (closed intervals);
//   https://github.com/broadinstitute/gistic2
// Source: the panel coordinates are GENCODE v22 (GISTIC2 refgenes Gencode.v22.170324, GRCh38): TP53
//   17:7,661,779-7,687,550; RB1 13:48,303,751-48,481,986; CDKN2A 9:21,967,753-21,995,301;
//   PTEN 10:87,863,113-87,971,930; BRCA1 17:43,044,295-43,125,483; BRCA2 13:32,315,474-32,400,266.
// Source: Cheng J et al. (2017), Nat Commun 8:1221; https://doi.org/10.1038/s41467-017-01355-0
// The expected gene lists are the output of that original Octave function on the same regions
// (ONCO-CNA-003 F49), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyDeletedTumorSuppressorsByRegionTests
{
    #region identify_deleted_tumor_suppressors_by_region

    // S135a - schema: the region list is required, coordinates must not be inverted and a caller-supplied
    // gene panel must not be empty.
    [Test]
    public void IdentifyDeletedTumorSuppressorsByRegion_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(
            [new CopyNumberRegionItem("17", 7_000_000, 50_000_000)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(
                [new CopyNumberRegionItem("17", 50_000_000, 7_000_000)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(
                [new CopyNumberRegionItem("17", 1, 2)], genePanel: []));
        });
    }

    // D135a - ONCO-CNA-003 F49 (GISTIC2 genes_at.m on the GENCODE v22 panel):
    //   17: 7,000,000-50,000,000  spans both chr17 genes           -> TP53, BRCA1 (panel order)
    //   13: 32,315,474 (one base) is exactly the BRCA2 start       -> BRCA2
    //   9: 1-21,967,752           ends one base before CDKN2A      -> none
    //   9: 1-21,967,753           reaches the CDKN2A start         -> CDKN2A
    [TestCase("17", 7_000_000L, 50_000_000L, new[] { "TP53", "BRCA1" }, TestName = "IdentifyDeletedTumorSuppressorsByRegion_Binding_Gistic2_Tp53AndBrca1")]
    [TestCase("13", 32_315_474L, 32_315_474L, new[] { "BRCA2" }, TestName = "IdentifyDeletedTumorSuppressorsByRegion_Binding_Gistic2_Brca2StartBase")]
    [TestCase("9", 1L, 21_967_752L, new string[0], TestName = "IdentifyDeletedTumorSuppressorsByRegion_Binding_Gistic2_ShortOfCdkn2a")]
    [TestCase("9", 1L, 21_967_753L, new[] { "CDKN2A" }, TestName = "IdentifyDeletedTumorSuppressorsByRegion_Binding_Gistic2_ReachesCdkn2a")]
    public void IdentifyDeletedTumorSuppressorsByRegion_Binding_InvokesSuccessfully(
        string chromosome, long start, long end, string[] expected)
    {
        Assert.That(OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(
            [new CopyNumberRegionItem(chromosome, start, end)]).Genes,
            Is.EqualTo(expected),
            "ONCO-CNA-003 F49: a gene is reported iff its locus overlaps the deleted region (closed " +
            "intervals, panel order; GISTIC2 genes_at.m on the GENCODE v22 panel)");
    }

    // D135a / ONCO-CNA-003 F49: a caller-supplied panel replaces the built-in one.
    [Test]
    public void IdentifyDeletedTumorSuppressorsByRegion_Binding_CallerPanelReplacesTheBuiltInPanel()
    {
        var genes = OncologyTools.IdentifyDeletedTumorSuppressorsByRegion(
            [new CopyNumberRegionItem("17", 7_000_000, 50_000_000)],
            genePanel: [new GeneLocusItem("MYGENE", "17", 7_000_000, 7_100_000)]).Genes;

        Assert.That(genes, Is.EqualTo(new[] { "MYGENE" }),
            "ONCO-CNA-003 F49: the caller panel decides which loci are tested (GISTIC2 genes_at.m)");
    }

    #endregion
}
