// MCP-ONCO-001 - MCP tool `haploid_genome_equivalents` (delegates to OncologyAnalyzer.HaploidGenomeEquivalents(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S118 / D118 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md
// Source: Devonshire et al. (2014), cfDNA standardisation - one haploid human genome equivalent is 3.3 pg of DNA, so 1 ng = 1000/3.3 genome equivalents; https://pmc.ncbi.nlm.nih.gov/articles/PMC4182654/
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class HaploidGenomeEquivalentsTests
{
    #region haploid_genome_equivalents

    // S118 - schema: a negative cfDNA mass is out of range.
    [Test]
    public void HaploidGenomeEquivalents_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.HaploidGenomeEquivalents(1.0));
        Assert.Catch<ArgumentException>(() => OncologyTools.HaploidGenomeEquivalents(-1.0));
    }

    // D118 - ONCO-CTDNA-001 TestSpec M10: one haploid genome equivalent is 3.3 pg, so 1 ng of cfDNA is
    // 1000 / 3.3 = 303.0303... genome equivalents.
    [Test]
    public void HaploidGenomeEquivalents_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.HaploidGenomeEquivalents(1.0).GenomeEquivalents,
                Is.EqualTo(1000.0 / 3.3).Within(1e-10),
                "ONCO-CTDNA-001 M10: 1 ng / 3.3 pg per haploid genome (Devonshire et al. 2014)");
            Assert.That(OncologyTools.HaploidGenomeEquivalents(0.0).GenomeEquivalents,
                Is.EqualTo(0.0).Within(1e-12), "no cfDNA, no genome equivalents");
        });
    }

    #endregion
}
