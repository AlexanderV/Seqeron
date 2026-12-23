// MCP-ONCO-001 - MCP tool `get_therapy_recommendations` (delegates to OncologyAnalyzer.GetTherapyRecommendations(VariantActionabilityInput); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S115 / D115 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md S3-S5, S7
// Source: Chakravarty D et al. (2017), JCO Precis Oncol 2017:1-16, "OncoKB: A Precision Oncology Knowledge
//   Base", Therapeutic Levels of Evidence (V2); https://doi.org/10.1200/PO.17.00011
// Source: the oncokb-annotator README HIGHEST_LEVEL order, which ranks the levels
//   LEVEL_R1 > LEVEL_1 > LEVEL_2 > LEVEL_3A > LEVEL_3B > LEVEL_4 > LEVEL_R2;
//   https://github.com/oncokb/oncokb-annotator
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class GetTherapyRecommendationsTests
{
    #region get_therapy_recommendations

    // S115 - schema: the variant is required, carries a gene and an alteration, and every therapy
    // association names a drug and one of the documented OncoKB level names.
    [Test]
    public void GetTherapyRecommendations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.GetTherapyRecommendations(
            new VariantActionabilityInputItem("GENE", "p.X1Y", [new TherapyAssociationItem("D1", "Level1")])));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.GetTherapyRecommendations(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.GetTherapyRecommendations(
                new VariantActionabilityInputItem(" ", "p.X1Y", [])));
            Assert.Throws<ArgumentException>(() => OncologyTools.GetTherapyRecommendations(
                new VariantActionabilityInputItem("GENE", "p.X1Y", [new TherapyAssociationItem("D1", "Level9")])),
                "the level must be one of the documented OncoKB level names");
        });
    }

    // D115 - ONCO-ACTION-001 S3 (oncokb-annotator README HIGHEST_LEVEL order): associations given as
    // {4, 1, 3A} are returned most actionable first, 1 then 3A then 4, so the top recommendation is the
    // Level 1 drug.
    [Test]
    public void GetTherapyRecommendations_Binding_InvokesSuccessfully()
    {
        var ordered = OncologyTools.GetTherapyRecommendations(
            new VariantActionabilityInputItem("GENE", "p.X1Y",
            [
                new TherapyAssociationItem("D4", "Level4"),
                new TherapyAssociationItem("D1", "Level1"),
                new TherapyAssociationItem("D3A", "Level3A"),
            ])).Associations;

        Assert.Multiple(() =>
        {
            Assert.That(ordered.Select(a => a.Level), Is.EqualTo(new[] { "Level1", "Level3A", "Level4" }),
                "ONCO-ACTION-001 S3: 1 > 3A > 4 (oncokb-annotator HIGHEST_LEVEL order)");
            Assert.That(ordered[0].Drug, Is.EqualTo("D1"),
                "ONCO-ACTION-001 S3: the top recommendation is the Level 1 drug (Chakravarty et al. 2017)");
        });
    }

    // D115 / ONCO-ACTION-001 S5: the single combined order interleaves resistance with sensitivity, so
    // {R2, 3A, R1, 1} comes back as R1, 1, 3A, R2 - R1 outranks Level 1 and R2 falls below Level 4.
    [Test]
    public void GetTherapyRecommendations_Binding_InterleavesResistanceAndSensitivity()
    {
        var ordered = OncologyTools.GetTherapyRecommendations(
            new VariantActionabilityInputItem("GENE", "p.X1Y",
            [
                new TherapyAssociationItem("Dr2", "R2"),
                new TherapyAssociationItem("D3A", "Level3A"),
                new TherapyAssociationItem("Dr1", "R1"),
                new TherapyAssociationItem("D1", "Level1"),
            ])).Associations;

        Assert.That(ordered.Select(a => a.Level), Is.EqualTo(new[] { "R1", "Level1", "Level3A", "R2" }),
            "ONCO-ACTION-001 S5: HIGHEST_LEVEL is R1 > 1 > 2 > 3A > 3B > 4 > R2 (oncokb-annotator README)");
    }

    // D115 / ONCO-ACTION-001 S4, S7: a variant with no association yields an empty list rather than null,
    // and associations of equal level keep the caller's order, as the oncokb-annotator columns do.
    [Test]
    public void GetTherapyRecommendations_Binding_EmptyAndStableOrder()
    {
        var associations = Enumerable.Range(0, 60)
            .Select(i => new TherapyAssociationItem($"D{i:00}", i % 2 == 0 ? "Level1" : "Level2"))
            .ToArray();

        var ordered = OncologyTools.GetTherapyRecommendations(
            new VariantActionabilityInputItem("GENE", "p.X1Y", associations)).Associations;

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.GetTherapyRecommendations(
                new VariantActionabilityInputItem("GENE", "p.X1Y", [])).Associations, Is.Empty,
                "ONCO-ACTION-001 S4: a variant without associations yields an empty recommendation list");
            Assert.That(ordered.Select(a => a.Drug), Is.EqualTo(
                associations.Where(a => a.Level == "Level1").Concat(associations.Where(a => a.Level == "Level2"))
                    .Select(a => a.Drug)),
                "ONCO-ACTION-001 S7: rows of one level keep the caller's order (oncokb-annotator columns)");
        });
    }

    #endregion
}
