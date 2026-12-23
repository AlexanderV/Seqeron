// MCP-ONCO-001 - MCP tool `classify_variant_tier` (delegates to OncologyAnalyzer.ClassifyVariantTier(CancerVariantAnnotationInput); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S051 / D051 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ANNOT-001 - docs/Evidence/ONCO-ANNOT-001-Evidence.md, tests/TestSpecs/ONCO-ANNOT-001.md
// Source: Li et al. (2017), AMP/ASCO/CAP standards and guidelines for the interpretation and reporting of sequence variants in cancer, J Mol Diagn 19(1):4-23 - Tier I strong clinical significance (evidence level A or B), Tier II potential clinical significance (level C or D), Tier III variant of unknown clinical significance, Tier IV benign or likely benign; https://doi.org/10.1016/j.jmoldx.2016.10.002
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyVariantTierTests
{
    #region classify_variant_tier

    // S051 - schema: the variant record is required, the evidence level is a case-insensitive enum name and
    // the population MAF is a fraction in [0, 1].
    [Test]
    public void ClassifyVariantTier_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyVariantTier(Variant("A", 0.0)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyVariantTier(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyVariantTier(
                new CancerVariantAnnotationInputItem("BRAF", "p.V600E", "LevelA", 0.0, true)),
                "an unknown ClinicalEvidenceLevel name must list the allowed names (INV-8)");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyVariantTier(Variant("A", 1.5)));
        });
    }

    // D051 - ONCO-ANNOT-001 M1/M3: AMP/ASCO/CAP evidence level A is Tier I (strong clinical significance) and
    // level C is Tier II (potential clinical significance).
    [Test]
    public void ClassifyVariantTier_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyVariantTier(Variant("A", 0.0)).Tier,
                Is.EqualTo("TierI_StrongClinicalSignificance"),
                "ONCO-ANNOT-001 M1: level A is Tier I (Li et al. 2017)");
            Assert.That(OncologyTools.ClassifyVariantTier(Variant("C", 0.0)).Tier,
                Is.EqualTo("TierII_PotentialClinicalSignificance"),
                "ONCO-ANNOT-001 M3: level C is Tier II (Li et al. 2017)");
        });
    }

    private static CancerVariantAnnotationInputItem Variant(string evidenceLevel, double populationMaf) =>
        new("BRAF", "p.V600E", evidenceLevel, populationMaf, true);

    #endregion
}
