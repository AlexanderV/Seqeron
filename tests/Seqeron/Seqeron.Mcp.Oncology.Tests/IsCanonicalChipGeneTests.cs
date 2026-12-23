// MCP-ONCO-001 - MCP tool `is_canonical_chip_gene` (delegates to OncologyAnalyzer.IsCanonicalChipGene(string?, IReadOnlyCollection<string>?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S136 / D136 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md (IsCanonicalChipGene membership row)
// Source: Genovese et al. (2014), N Engl J Med 371(26):2477-2487 - "Four genes (DNMT3A, TET2, ASXL1, and
//   PPM1D) had disproportionately high numbers of somatic mutations", the canonical clonal-haematopoiesis
//   driver genes; https://doi.org/10.1056/NEJMoa1409405
// Source: Steensma et al. (2015), Blood 126(1):9-16 (CHIP definition: a somatic mutation in a gene
//   recurrently mutated in haematologic malignancies); https://doi.org/10.1182/blood-2015-03-631747
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsCanonicalChipGeneTests
{
    #region is_canonical_chip_gene

    // S136 - schema: the gene symbol is optional (a missing symbol is simply not a CHIP gene) and the
    // optional override panel replaces the built-in one, so an empty panel is rejected rather than silently
    // matching nothing.
    [Test]
    public void IsCanonicalChipGene_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsCanonicalChipGene("ASXL1"));
        Assert.DoesNotThrow(() => OncologyTools.IsCanonicalChipGene(null));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.IsCanonicalChipGene("ASXL1", chipGenes: []),
                "an empty override panel would make every gene a non-CHIP gene");
            Assert.Throws<ArgumentException>(() => OncologyTools.IsCanonicalChipGene("ASXL1", chipGenes: ["  "]),
                "a panel entry must be a gene symbol");
        });
    }

    // D136 - ONCO-CHIP-001 (Genovese et al. 2014 canonical CH driver genes): ASXL1 is a canonical gene and
    // the lookup is case-insensitive; EGFR is a solid-tumour oncogene and not a CH driver gene; a missing or
    // empty gene symbol is not a CHIP gene.
    [Test]
    public void IsCanonicalChipGene_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsCanonicalChipGene("ASXL1").IsCanonicalChipGene, Is.True,
                "ONCO-CHIP-001: ASXL1 is one of the canonical CH driver genes (Genovese et al. 2014)");
            Assert.That(OncologyTools.IsCanonicalChipGene("asxl1").IsCanonicalChipGene, Is.True,
                "ONCO-CHIP-001: gene-symbol membership is case-insensitive");
            Assert.That(OncologyTools.IsCanonicalChipGene("DNMT3A").IsCanonicalChipGene, Is.True,
                "ONCO-CHIP-001: DNMT3A is the most frequently mutated CH driver gene (Genovese et al. 2014)");
            Assert.That(OncologyTools.IsCanonicalChipGene("EGFR").IsCanonicalChipGene, Is.False,
                "ONCO-CHIP-001: EGFR is not a clonal-haematopoiesis driver gene");
            Assert.That(OncologyTools.IsCanonicalChipGene(null).IsCanonicalChipGene, Is.False,
                "ONCO-CHIP-001: a variant without a gene symbol is not a CHIP variant");
            Assert.That(OncologyTools.IsCanonicalChipGene("").IsCanonicalChipGene, Is.False,
                "ONCO-CHIP-001: an empty gene symbol is not a CHIP variant");
        });
    }

    // D136 / ONCO-CHIP-001: the caller may supply its own panel, which then decides membership instead of
    // the built-in Genovese 2014 list.
    [Test]
    public void IsCanonicalChipGene_Binding_CallerPanelReplacesTheBuiltInList()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsCanonicalChipGene("EGFR", chipGenes: ["EGFR"]).IsCanonicalChipGene, Is.True,
                "ONCO-CHIP-001: a caller-supplied panel decides membership");
            Assert.That(OncologyTools.IsCanonicalChipGene("ASXL1", chipGenes: ["EGFR"]).IsCanonicalChipGene, Is.False,
                "ONCO-CHIP-001: the caller panel replaces the built-in one, it does not extend it");
        });
    }

    #endregion
}
