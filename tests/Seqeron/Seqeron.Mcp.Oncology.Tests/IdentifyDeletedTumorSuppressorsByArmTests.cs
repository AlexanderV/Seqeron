// MCP-ONCO-001 - MCP tool `identify_deleted_tumor_suppressors_by_arm` (delegates to OncologyAnalyzer.IdentifyDeletedTumorSuppressors(IEnumerable<CopyNumberArmSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S134 / D134 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-003 - docs/Evidence/ONCO-CNA-003-Evidence.md, tests/TestSpecs/ONCO-CNA-003.md M9-M13, S1, S2, C4
// Source: NCBI Gene cytogenetic locations of the panel tumour suppressors - TP53 17p13.1, RB1 13q14.2,
//   BRCA2 13q13.1, CDKN2A 9p21.3, PTEN 10q23.31, BRCA1 17q21.31; https://www.ncbi.nlm.nih.gov/gene/
// Source: Cheng J et al. (2017), Nat Commun 8:1221 - pan-cancer homozygous deletions of tumour suppressors;
//   https://doi.org/10.1038/s41467-017-01355-0
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyDeletedTumorSuppressorsByArmTests
{
    private const long ArmLength = 1_000_000;

    #region identify_deleted_tumor_suppressors_by_arm

    // S134 - schema: the deletion list is required, coordinates must not be inverted and the arm length must
    // be positive.
    [Test]
    public void IdentifyDeletedTumorSuppressorsByArm_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyDeletedTumorSuppressorsByArm([Segment("17p", -2.0)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByArm(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByArm(
                [new CopyNumberArmSegmentItem("17p", 100_000, 50_000, ArmLength, -2.0)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyDeletedTumorSuppressorsByArm(
                [new CopyNumberArmSegmentItem("17p", 0, 100_000, 0, -2.0)]));
        });
    }

    // D134 - ONCO-CNA-003 M9-M13, S1 (NCBI Gene cytogenetic locations): a deleted arm maps to the panel
    // tumour suppressors it carries - 17p to TP53, 13q to both RB1 and BRCA2 in panel order, 9p to CDKN2A,
    // 10q to PTEN, 17q to BRCA1; an arm without a panel gene (1p) maps to nothing.
    [TestCase("17p", new[] { "TP53" }, TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_17pTp53")]
    [TestCase("13q", new[] { "RB1", "BRCA2" }, TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_13qRb1Brca2")]
    [TestCase("9p", new[] { "CDKN2A" }, TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_9pCdkn2a")]
    [TestCase("10q", new[] { "PTEN" }, TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_10qPten")]
    [TestCase("17q", new[] { "BRCA1" }, TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_17qBrca1")]
    [TestCase("1p", new string[0], TestName = "IdentifyDeletedTumorSuppressorsByArm_Binding_Ncbi_1pNoPanelGene")]
    public void IdentifyDeletedTumorSuppressorsByArm_Binding_InvokesSuccessfully(string arm, string[] expected)
    {
        Assert.That(OncologyTools.IdentifyDeletedTumorSuppressorsByArm([Segment(arm, -2.0)]).Genes,
            Is.EqualTo(expected),
            $"ONCO-CNA-003: the panel tumour suppressors of {arm} by their NCBI Gene cytogenetic locations");
    }

    // D134 / ONCO-CNA-003 S2: repeated deletions on the same arm report each gene once, in panel order.
    [Test]
    public void IdentifyDeletedTumorSuppressorsByArm_Binding_ReportsEachGeneOnce()
    {
        Assert.That(OncologyTools.IdentifyDeletedTumorSuppressorsByArm(
            [Segment("13q", -2.0), Segment("13q", -1.5)]).Genes,
            Is.EqualTo(new[] { "RB1", "BRCA2" }),
            "ONCO-CNA-003 S2: 13q carries RB1 (13q14.2) and BRCA2 (13q13.1), each reported once in panel order");
    }

    private static CopyNumberArmSegmentItem Segment(string arm, double log2Ratio) =>
        new(arm, 0, 100_000, ArmLength, log2Ratio);

    #endregion
}
