// MCP-ONCO-001 - MCP tool `calculate_ith` (delegates to OncologyAnalyzer.CalculateITH(IReadOnlyList<double>, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S021 / D021 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HETERO-001 - docs/Evidence/ONCO-HETERO-001-Evidence.md, tests/TestSpecs/ONCO-HETERO-001.md
// Source: Mroz & Rocco (2013), Oral Oncology 49(3):211-215 and Mroz et al. (2015), PLOS Medicine 12(2):e1001786 - MATH = 100 * MAD / median of the VAF distribution, MAD scaled by 1.4826; maftools mathScore.R; https://pubmed.ncbi.nlm.nih.gov/23079694/
// Source: maftools mathScore.R run in R 4.3.3 as the independent oracle of ONCO-HETERO-001 M13 (bit-exact doubles); https://github.com/PoisonAlien/maftools/blob/master/R/mathScore.R
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CalculateIthTests
{
    #region calculate_ith

    // S021 - schema: the VAF list is required, the cut-off is a fraction and minMutations is positive;
    // fewer retained mutations than minMutations gives null (maftools returns NA), not an exception.
    [Test]
    public void CalculateIth_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalculateIth(new[] { 0.1, 0.2, 0.3, 0.4, 0.5 }, 0.075));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalculateIth(null!, 0.075));
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateIth(new[] { 0.1 }, -0.1));
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateIth(new[] { 0.1 }, 0.075, minMutations: 0));
        });
    }

    // D021 - ONCO-HETERO-001 M13 (maftools math.score filters, oracle = maftools mathScore.R in R 4.3.3):
    // P1, a cut-off of 0.075 retains all five VAFs of {0.1..0.5} -> 49.420000000000016;
    // P3, only four VAFs survive the filter -> null (maftools NA), exactly five -> 60.651818181818179.
    [Test]
    public void CalculateIth_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CalculateIth(new[] { 0.1, 0.2, 0.3, 0.4, 0.5 }, 0.075).MathScore,
                Is.EqualTo(49.420000000000016).Within(1e-12),
                "ONCO-HETERO-001 M13 P1: the cut-off removes nothing (maftools mathScore.R)");
            Assert.That(OncologyTools.CalculateIth(new[] { 0.05, 0.1, 0.2, 0.3, 0.4 }, 0.075).MathScore,
                Is.Null,
                "ONCO-HETERO-001 M13 P5: four retained mutations are fewer than minMutations = 5 -> NA");
        });
    }

    #endregion
}
