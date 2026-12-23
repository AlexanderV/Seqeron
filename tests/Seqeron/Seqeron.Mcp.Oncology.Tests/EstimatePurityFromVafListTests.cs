// MCP-ONCO-001 - MCP tool `estimate_purity_from_vaf_list` (delegates to OncologyAnalyzer.EstimatePurityFromVAF(IEnumerable<VariantObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S089 / D089 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md, tests/TestSpecs/ONCO-PURITY-001.md
// Source: Antonello et al. (2024), CNAqc, Genome Biology 25(1):38, https://doi.org/10.1186/s13059-024-03170-5 - for a clonal heterozygous mutation in a diploid region VAF = purity / 2, i.e. purity = 2 x VAF
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimatePurityFromVafListTests
{
    #region estimate_purity_from_vaf_list

    private static VariantObservationItem At(int altReads) =>
        new("chr1", altReads, "A", "T", altReads, 100, 0, 100);

    // S089 - schema: the variant list is required and must not be empty (no VAF, no purity estimate).
    [Test]
    public void EstimatePurityFromVafList_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimatePurityFromVafList(new[] { At(10), At(15), At(30) }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimatePurityFromVafList(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurityFromVafList(Array.Empty<VariantObservationItem>()));
        });
    }

    // D089 - ONCO-PURITY-001 M4: VAFs 0.10, 0.15, 0.30 -> median VAF 0.15 -> purity 2 x 0.15 = 0.30.
    [Test]
    public void EstimatePurityFromVafList_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.EstimatePurityFromVafList(new[] { At(10), At(15), At(30) }).Purity,
            Is.EqualTo(0.30).Within(1e-10),
            "ONCO-PURITY-001 M4: median VAF 0.15 of {0.10, 0.15, 0.30}, purity = 2 x median VAF (CNAqc)");
    }

    #endregion
}
