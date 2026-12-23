// MCP-ONCO-001 - MCP tool `calculate_ith_maftools` (delegates to OncologyAnalyzer.CalculateITH(IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S022 / D022 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HETERO-001 - docs/Evidence/ONCO-HETERO-001-Evidence.md, tests/TestSpecs/ONCO-HETERO-001.md
// Source: Mroz & Rocco (2013), Oral Oncology 49(3):211-215 and Mroz et al. (2015), PLOS Medicine 12(2):e1001786 - MATH = 100 * MAD / median of the VAF distribution, MAD scaled by 1.4826; maftools mathScore.R; https://pubmed.ncbi.nlm.nih.gov/23079694/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CalculateIthMaftoolsTests
{
    #region calculate_ith_maftools

    // S022 - schema: the VAF list is required and VAFs are fractions in [0, 1].
    [Test]
    public void CalculateIthMaftools_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalculateIthMaftools(new[] { 0.1, 0.2, 0.3, 0.4, 0.5 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalculateIthMaftools(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateIthMaftools(new[] { 1.1 }));
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateIthMaftools(Array.Empty<double>()));
        });
    }

    // D022 - ONCO-HETERO-001 M1-M3: MATH = 100 * 1.4826 * MAD / median.
    //   {0.1..0.5}: median 0.30, MAD 0.10 -> 100 * 1.4826 * 0.10 / 0.30 = 49.42
    //   {0.2,0.4,0.6,0.8}: median 0.50, MAD 0.20 -> 59.304
    //   {0.3,0.3,0.3}: MAD 0 -> 0.0
    [Test]
    public void CalculateIthMaftools_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CalculateIthMaftools(new[] { 0.1, 0.2, 0.3, 0.4, 0.5 }).MathScore,
                Is.EqualTo(49.42).Within(1e-9),
                "ONCO-HETERO-001 M1: 100 * 1.4826 * 0.10 / 0.30 (Mroz & Rocco 2013)");
            Assert.That(OncologyTools.CalculateIthMaftools(new[] { 0.2, 0.4, 0.6, 0.8 }).MathScore,
                Is.EqualTo(59.304).Within(1e-9),
                "ONCO-HETERO-001 M2: 100 * 1.4826 * 0.20 / 0.50 (Mroz et al. 2015)");
            Assert.That(OncologyTools.CalculateIthMaftools(new[] { 0.3, 0.3, 0.3 }).MathScore,
                Is.EqualTo(0.0).Within(1e-12),
                "ONCO-HETERO-001 M3: a zero MAD gives MATH 0");
        });
    }

    #endregion
}
