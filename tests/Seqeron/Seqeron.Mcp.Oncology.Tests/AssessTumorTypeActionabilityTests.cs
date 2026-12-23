// MCP-ONCO-001 - MCP tool `assess_tumor_type_actionability` (delegates to OncologyAnalyzer.AssessTumorTypeActionability(string, string, IEnumerable<CuratedTherapyEvidence>, OncoTreeTumorType?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S016 / D016 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md (OncoKB level-combination rules)
// Source: Chakravarty D et al. (2017), JCO Precis Oncol 2017:1-16, OncoKB Therapeutic Levels of Evidence
//   (V2); https://doi.org/10.1200/PO.17.00011
// Source: the published unit tests of oncokb/oncokb @ d9ef663 (LevelUtilsTest, IndicatorUtilsTest) and the
//   oncokb-annotator README HIGHEST_LEVEL order R1 > 1 > 2 > 3A > 3B > 4 > R2;
//   https://github.com/oncokb/oncokb
// Source: OncoTree 2025_10_03 (github.com/cBioPortal/oncotree, CC BY 4.0) for the tumour-type codes.
// The expected level orders below are those OncoKB rules, not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AssessTumorTypeActionabilityTests
{
    #region assess_tumor_type_actionability

    // S016 - schema: the gene, the alteration and the evidence list are required; a curated row may not be
    // null and may not carry a level that OncoKB never curates (3B is derived by propagation only).
    [Test]
    public void AssessTumorTypeActionability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AssessTumorTypeActionability(
            "BRAF", "V600E", [Row("Level1", Melanoma, "DrugA")], Melanoma));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessTumorTypeActionability(
                "BRAF", "V600E", null!, Melanoma));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessTumorTypeActionability(
                "BRAF", "V600E", [null!], Melanoma));
            Assert.Throws<ArgumentException>(() => OncologyTools.AssessTumorTypeActionability(
                "BRAF", "V600E", [Row("Level3B", Melanoma, "DrugA")], Melanoma),
                "ONCO-ACTION-001: Level 3B is not curated, it is reached by tumour-type propagation");
        });
    }

    // D016 - ONCO-ACTION-001 (oncokb-annotator HIGHEST_LEVEL order): without a tumour type nothing is
    // propagated and every curated row keeps its own level, so rows at 4, R1 and 1 are reported in the
    // combined order R1, 1, 4.
    [Test]
    public void AssessTumorTypeActionability_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.AssessTumorTypeActionability(
            "BRAF", "V600E",
            [
                Row("Level4", Melanoma, "DrugA"),
                Row("R1", Colorectal, "DrugA"),
                Row("Level1", Nsclc, "DrugA"),
            ],
            tumorType: null);

        Assert.That(result.Therapies.Select(t => (t.Level, t.Therapy.Name)),
            Is.EqualTo(new[] { ("R1", "DrugA"), ("Level1", "DrugA"), ("Level4", "DrugA") }),
            "ONCO-ACTION-001: with no tumour type each row keeps its curated level and the therapies come " +
            "back in the HIGHEST_LEVEL order R1 > 1 > 4 (oncokb-annotator README)");
    }

    // D016 / ONCO-ACTION-001 (OncoKB FdaAlterationUtils.convertToFdaLevel, test_fda.tsv: "Level 1, 2 should
    // be mapped to FDA Level 2; 3, 4 to FDA Level 3"): the FDA level of each reported therapy follows the
    // OncoKB level it was reported at.
    [TestCase("Level1", "Level2", TestName = "AssessTumorTypeActionability_Binding_Fda_Level1")]
    [TestCase("Level2", "Level2", TestName = "AssessTumorTypeActionability_Binding_Fda_Level2")]
    [TestCase("R1", "Level2", TestName = "AssessTumorTypeActionability_Binding_Fda_R1")]
    [TestCase("Level3A", "Level3", TestName = "AssessTumorTypeActionability_Binding_Fda_Level3A")]
    [TestCase("Level4", "Level3", TestName = "AssessTumorTypeActionability_Binding_Fda_Level4")]
    [TestCase("R2", "Level3", TestName = "AssessTumorTypeActionability_Binding_Fda_R2")]
    public void AssessTumorTypeActionability_Binding_FdaLevelFollowsOncoKbLevel(string level, string fdaLevel)
    {
        var result = OncologyTools.AssessTumorTypeActionability(
            "BRAF", "V600E", [Row(level, Melanoma, "DrugA")], Melanoma);

        Assert.That(result.Therapies.Single().FdaLevel, Is.EqualTo(fdaLevel),
            $"ONCO-ACTION-001: OncoKB {level} maps to FDA {fdaLevel} (test_fda.tsv, FdaAlterationUtils)");
    }

    // D016 / ONCO-ACTION-001 (oncokb/oncokb LevelUtilsTest): one therapy curated at two levels for the same
    // tumour type is reported once, at the higher level, whatever order the drugs of a combination are
    // written in.
    [Test]
    public void AssessTumorTypeActionability_Binding_MergesOneTherapyAtItsHighestLevel()
    {
        var result = OncologyTools.AssessTumorTypeActionability(
            "BRAF", "V600E",
            [
                Row("Level1", Melanoma, "Dabrafenib+Trametinib"),
                Row("Level2", Melanoma, "Trametinib+Dabrafenib"),
            ],
            Melanoma);

        Assert.Multiple(() =>
        {
            Assert.That(result.Therapies, Has.Count.EqualTo(1),
                "ONCO-ACTION-001: the drug order inside a combination does not make a second therapy");
            Assert.That(result.Therapies[0].Level, Is.EqualTo("Level1"),
                "ONCO-ACTION-001: the merged therapy keeps the higher of the two curated levels (LevelUtilsTest)");
        });
    }

    // OncoTree 2025_10_03 codes used by the ONCO-ACTION-001 rows above.
    private static OncoTreeTumorTypeItem Melanoma { get; } =
        new("MEL", "Melanoma", "Melanoma", "Skin", "Solid");

    private static OncoTreeTumorTypeItem Colorectal { get; } =
        new("COAD", "Colon Adenocarcinoma", "Colorectal Cancer", "Bowel", "Solid");

    private static OncoTreeTumorTypeItem Nsclc { get; } =
        new("NSCLC", "Non-Small Cell Lung Cancer", "Non-Small Cell Lung Cancer", "Lung", "Solid");

    private static CuratedTherapyEvidenceItem Row(string level, OncoTreeTumorTypeItem tumorType, string therapy) =>
        new(level, [tumorType], [new CuratedTherapyItem(therapy.Split('+'))], Alterations: ["V600E"]);

    #endregion
}
