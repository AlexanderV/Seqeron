// MCP-ONCO-001 - MCP tool `identify_amplified_oncogenes_by_arm` (delegates to OncologyAnalyzer.IdentifyAmplifiedOncogenes(IEnumerable<CopyNumberArmSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S131 / D131 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md M6-M10, M12, S2, INV-4
// Source: NCBI Gene cytogenetic locations of the panel oncogenes - ERBB2 (Gene 2064) 17q12, MYC (4609)
//   8q24.21, EGFR (1956) 7p11.2, CCND1 (595) 11q13.3, MDM2 (4193) 12q15, CDK4 (1019) 12q14.1;
//   https://www.ncbi.nlm.nih.gov/gene/
// Source: Mermel CH et al. (2011), Genome Biology 12:R41 (GISTIC2.0) - focal amplifications are the input of
//   the gene mapping; https://doi.org/10.1186/gb-2011-12-4-r41
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyAmplifiedOncogenesByArmTests
{
    // Arm of fixed length 1,000,000 bp, as in the ONCO-CNA-002 datasets.
    private const long ArmLength = 1_000_000;

    #region identify_amplified_oncogenes_by_arm

    // S131 - schema: the amplification list is required, coordinates must not be inverted and the arm length
    // must be positive (it is the denominator of the GISTIC2 arm fraction).
    [Test]
    public void IdentifyAmplifiedOncogenesByArm_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyAmplifiedOncogenesByArm([Segment("17q", 0, 100_000, 1.0)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyAmplifiedOncogenesByArm(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyAmplifiedOncogenesByArm(
                [new CopyNumberArmSegmentItem("17q", 100_000, 50_000, ArmLength, 1.0)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyAmplifiedOncogenesByArm(
                [new CopyNumberArmSegmentItem("17q", 0, 100_000, 0, 1.0)]));
        });
    }

    // D131 - ONCO-CNA-002 M6-M10, S2 (NCBI Gene cytogenetic locations): each amplified arm maps to the panel
    // oncogenes it carries - 17q to ERBB2, 8q to MYC, 7p to EGFR, 11q to CCND1, 12q to both MDM2 and CDK4;
    // an arm without a panel oncogene (5q) maps to nothing.
    [TestCase("17q", new[] { "ERBB2" }, TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_17qErbb2")]
    [TestCase("8q", new[] { "MYC" }, TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_8qMyc")]
    [TestCase("7p", new[] { "EGFR" }, TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_7pEgfr")]
    [TestCase("11q", new[] { "CCND1" }, TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_11qCcnd1")]
    [TestCase("12q", new[] { "MDM2", "CDK4" }, TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_12qMdm2Cdk4")]
    [TestCase("5q", new string[0], TestName = "IdentifyAmplifiedOncogenesByArm_Binding_Ncbi_5qNoPanelGene")]
    public void IdentifyAmplifiedOncogenesByArm_Binding_InvokesSuccessfully(string arm, string[] expected)
    {
        Assert.That(OncologyTools.IdentifyAmplifiedOncogenesByArm([Segment(arm, 0, 100_000, 1.0)]).Genes,
            Is.EqualTo(expected),
            $"ONCO-CNA-002: the panel oncogenes of {arm} by their NCBI Gene cytogenetic locations");
    }

    // D131 / ONCO-CNA-002 INV-4: several amplifications on the same arm, in either letter case, report each
    // gene once, in panel order (ERBB2 before CCND1).
    [Test]
    public void IdentifyAmplifiedOncogenesByArm_Binding_ReportsEachGeneOnceInPanelOrder()
    {
        var genes = OncologyTools.IdentifyAmplifiedOncogenesByArm(
        [
            Segment("11q", 0, 100_000, 1.0),
            Segment("17Q", 0, 100_000, 1.0),
            Segment("17q", 200_000, 300_000, 2.0),
        ]).Genes;

        Assert.That(genes, Is.EqualTo(new[] { "ERBB2", "CCND1" }),
            "ONCO-CNA-002 INV-4: arm labels match case-insensitively and each gene is reported once, in " +
            "panel order (NCBI Gene: ERBB2 17q12, CCND1 11q13.3)");
    }

    private static CopyNumberArmSegmentItem Segment(string arm, long start, long end, double log2Ratio) =>
        new(arm, start, end, ArmLength, log2Ratio);

    #endregion
}
