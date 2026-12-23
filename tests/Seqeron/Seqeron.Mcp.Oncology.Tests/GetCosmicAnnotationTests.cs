// MCP-ONCO-001 - MCP tool `get_cosmic_annotation` (delegates to OncologyAnalyzer.GetCOSMICAnnotation(CancerVariantAnnotationInput, IReadOnlyDictionary<(string, string), string>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S114 / D114 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ANNOT-001 - docs/Evidence/ONCO-ANNOT-001-Evidence.md, tests/TestSpecs/ONCO-ANNOT-001.md
// Source: COSMIC, the Catalogue Of Somatic Mutations In Cancer (Tate et al. 2019, Nucleic Acids Res 47(D1):D941-D947) - a catalogued somatic variant carries a COSM/COSV identifier; a variant absent from the catalogue has none; https://cancer.sanger.ac.uk/cosmic
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class GetCosmicAnnotationTests
{
    #region get_cosmic_annotation

    // S114 - schema: the variant and the catalogue are required.
    [Test]
    public void GetCosmicAnnotation_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.GetCosmicAnnotation(Variant(), Catalog()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.GetCosmicAnnotation(null!, Catalog()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.GetCosmicAnnotation(Variant(), null!));
        });
    }

    // D114 - ONCO-ANNOT-001: the lookup is keyed by (gene, protein change) in the caller-supplied COSMIC
    // catalogue, so a catalogued variant returns its COSM identifier and a variant absent from the catalogue
    // returns an explicit null (INV-7: JSON null, not an empty string).
    [Test]
    public void GetCosmicAnnotation_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.GetCosmicAnnotation(Variant(), Catalog()).CosmicId, Is.EqualTo("COSM476"),
                "ONCO-ANNOT-001: BRAF p.V600E is catalogued under the caller-supplied key (COSMIC)");
            Assert.That(OncologyTools.GetCosmicAnnotation(
                    new CancerVariantAnnotationInputItem("GENE9", "p.X999Y", "None", 0.0, false), Catalog()).CosmicId,
                Is.Null,
                "ONCO-ANNOT-001 (D114): a variant absent from the catalogue has no COSMIC identifier");
        });
    }

    private static CancerVariantAnnotationInputItem Variant() => new("BRAF", "p.V600E", "A", 0.0, true);

    private static Dictionary<string, string> Catalog() => new() { ["BRAF|p.V600E"] = "COSM476" };

    #endregion
}
