// MCP-ONCO-001 - MCP tool `fusion_annotation` (delegates to OncologyAnalyzer.GetFusionAnnotation(string, string); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S110 / D110 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-002 - docs/Evidence/ONCO-FUSION-002-Evidence.md, tests/TestSpecs/ONCO-FUSION-002.md
// Source: Bruford et al. (2021), HGNC recommendations for the designation of gene fusions, Leukemia 35(11):3040-3043 - a fusion is written 5' gene, double colon, 3' gene (e.g. BCR::ABL1); https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FusionAnnotationTests
{
    #region fusion_annotation

    // S110 - schema: both gene symbols are required and non-empty.
    [Test]
    public void FusionAnnotation_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FusionAnnotation("BCR", "ABL1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.FusionAnnotation("", "ABL1"));
            Assert.Throws<ArgumentException>(() => OncologyTools.FusionAnnotation("BCR", " "));
        });
    }

    // D110 - ONCO-FUSION-002 M1/M2: the HGNC designation is "5'gene::3'gene", and the order matters.
    [Test]
    public void FusionAnnotation_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.FusionAnnotation("BCR", "ABL1").Designation, Is.EqualTo("BCR::ABL1"),
                "ONCO-FUSION-002 M1: HGNC fusion nomenclature (Bruford et al. 2021)");
            Assert.That(OncologyTools.FusionAnnotation("ABL1", "BCR").Designation, Is.EqualTo("ABL1::BCR"),
                "ONCO-FUSION-002 M2: the 5' partner comes first, so the reciprocal fusion differs");
        });
    }

    #endregion
}
