// MCP-ONCO-001 - MCP tool `annotate_cancer_variants` (delegates to OncologyAnalyzer.AnnotateCancerVariants(IEnumerable<CancerVariantAnnotationInput>, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S007 / D007 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ANNOT-001 - docs/Evidence/ONCO-ANNOT-001-Evidence.md, tests/TestSpecs/ONCO-ANNOT-001.md
// Source: Li et al. (2017), AMP/ASCO/CAP standards and guidelines for the interpretation and reporting of sequence variants in cancer, J Mol Diagn 19(1):4-23 - Tier I strong clinical significance (evidence level A or B), Tier II potential clinical significance (level C or D), Tier III variant of unknown clinical significance, Tier IV benign or likely benign; https://doi.org/10.1016/j.jmoldx.2016.10.002
// Source: Li et al. (2017), AMP/ASCO/CAP, J Mol Diagn 19(1):4-23 (Tier IV: high population allele frequency) with the 1% minor-allele-frequency convention of the ACMG/AMP BA1 criterion (Richards et al. 2015, Genet Med 17(5):405-424); https://doi.org/10.1038/gim.2015.30
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AnnotateCancerVariantsTests
{
    #region annotate_cancer_variants

    // S007 - schema: the variant list is required and each record is validated as for the single-variant
    // tool.
    [Test]
    public void AnnotateCancerVariants_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnnotateCancerVariants(Batch()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnnotateCancerVariants(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnnotateCancerVariants(new[]
            {
                new CancerVariantAnnotationInputItem("BRAF", "p.V600E", "Z", 0.0, true),
            }));
        });
    }

    // D007 - ONCO-ANNOT-001 M11: a mixed batch of an evidence-level-A variant, an evidence-level-C variant, a
    // common population SNP (MAF 0.05, no cancer association) and a rare variant of unknown significance is
    // annotated as Tiers I, II, IV and III, in input order, with one annotation per input variant.
    [Test]
    public void AnnotateCancerVariants_Binding_InvokesSuccessfully()
    {
        var annotations = OncologyTools.AnnotateCancerVariants(Batch()).Annotations;

        Assert.That(annotations, Has.Count.EqualTo(4), "ONCO-ANNOT-001 M11: one annotation per input variant");
        Assert.That(annotations.Select(a => a.Tier), Is.EqualTo(new[]
        {
            "TierI_StrongClinicalSignificance",
            "TierII_PotentialClinicalSignificance",
            "TierIV_BenignOrLikelyBenign",
            "TierIII_UnknownClinicalSignificance",
        }), "ONCO-ANNOT-001 M11: Tiers I, II, IV, III in input order (Li et al. 2017)");
    }

    // ONCO-ANNOT-001 M11 dataset.
    private static CancerVariantAnnotationInputItem[] Batch() =>
    [
        new("BRAF", "p.V600E", "A", 0.0, true),       // Tier I: FDA-recognised biomarker
        new("GENE1", "p.X100Y", "C", 0.0, true),      // Tier II: level C
        new("GENE2", "p.X200Y", "None", 0.05, false), // Tier IV: common population SNP (MAF 5% >= 1% BA1)
        new("GENE3", "p.X300Y", "None", 0.0001, false), // Tier III: rare, no evidence
    ];

    #endregion
}
