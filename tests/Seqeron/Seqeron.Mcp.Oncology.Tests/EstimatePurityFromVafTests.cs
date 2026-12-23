// MCP-ONCO-001 - MCP tool `estimate_purity_from_vaf` (delegates to OncologyAnalyzer.EstimatePurityFromVaf(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S088 / D088 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PURITY-001 - docs/Evidence/ONCO-PURITY-001-Evidence.md, tests/TestSpecs/ONCO-PURITY-001.md
// Source: Antonello et al. (2024), CNAqc, Genome Biology 25(1):38, https://doi.org/10.1186/s13059-024-03170-5 - for a clonal heterozygous mutation in a diploid region VAF = purity / 2, i.e. purity = 2 x VAF
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimatePurityFromVafTests
{
    #region estimate_purity_from_vaf

    // S088 - schema: a VAF is a fraction in [0, 1].
    [Test]
    public void EstimatePurityFromVaf_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimatePurityFromVaf(0.30));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurityFromVaf(-0.01));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimatePurityFromVaf(1.01));
        });
    }

    // D088 - ONCO-PURITY-001 M1 (CNAqc 60% purity / 30% VAF example): for a clonal heterozygous mutation
    // in a diploid region purity = 2 x VAF, so VAF 0.30 -> purity 0.60.
    [Test]
    public void EstimatePurityFromVaf_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.EstimatePurityFromVaf(0.30).Purity, Is.EqualTo(0.60).Within(1e-10),
            "ONCO-PURITY-001 M1: rho = 2 x VAF (CNAqc, Genome Biology 25(1):38)");
    }

    #endregion
}
