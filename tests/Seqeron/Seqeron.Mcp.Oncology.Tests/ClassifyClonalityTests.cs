// MCP-ONCO-001 - MCP tool `classify_clonality` (delegates to OncologyAnalyzer.ClassifyClonality(IEnumerable<ClonalityVariant>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S040 / D040 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CLONAL-001 - docs/Evidence/ONCO-CLONAL-001-Evidence.md, tests/TestSpecs/ONCO-CLONAL-001.md
// Source: Landau et al. (2013), Evolution and Impact of Subclonal Mutations in CLL, Cell 152(4):714-726 - a mutation is clonal when its CCF posterior places it at 1; https://doi.org/10.1016/j.cell.2013.01.019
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
public sealed class ClassifyClonalityTests
{
    #region classify_clonality

    // S040 - schema: the variant list is required, purity is in (0, 1] and the read counts and copy
    // numbers of each variant are validated.
    [Test]
    public void ClassifyClonality_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyClonality(new[] { new ClonalityVariantItem(300, 300, 2, 1) }, 1.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyClonality(null!, 1.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyClonality(
                new[] { new ClonalityVariantItem(300, 300, 2, 1) }, 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyClonality(
                new[] { new ClonalityVariantItem(400, 300, 2, 1) }, 1.0),
                "more alt reads than total reads is impossible");
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyClonality(
                new[] { new ClonalityVariantItem(300, 300, 2, 3) }, 1.0),
                "the multiplicity cannot exceed the local copy number");
        });
    }

    // D040 - ONCO-CLONAL-001 M1: a = 300, N = 300, q = 2, M = 1, rho = 1.0 -> Clonal with CCF 0.999486 and
    // posterior probability of clonality 1.0 (Landau et al. 2013 CCF posterior). ONCO-CLONAL-001 M3 is the
    // subclonal counterpart: a = 240, N = 1000, rho = 0.8 -> CCF 0.601297, probability 0.
    [Test]
    public void ClassifyClonality_Binding_InvokesSuccessfully()
    {
        var clonal = OncologyTools.ClassifyClonality(new[] { new ClonalityVariantItem(300, 300, 2, 1) }, 1.0);
        var subclonal = OncologyTools.ClassifyClonality(new[] { new ClonalityVariantItem(240, 1000, 2, 1) }, 0.8);

        Assert.Multiple(() =>
        {
            Assert.That(clonal.Calls[0].Status, Is.EqualTo("Clonal"), "ONCO-CLONAL-001 M1 (Landau et al. 2013)");
            Assert.That(clonal.Calls[0].Ccf, Is.EqualTo(0.999486).Within(1e-6), "ONCO-CLONAL-001 M1: CCF 0.999486");
            Assert.That(clonal.Calls[0].ProbabilityClonal, Is.EqualTo(1.0).Within(1e-6),
                "ONCO-CLONAL-001 M1: posterior probability of clonality 1.0");
            Assert.That(subclonal.Calls[0].Status, Is.EqualTo("Subclonal"), "ONCO-CLONAL-001 M3");
            Assert.That(subclonal.Calls[0].Ccf, Is.EqualTo(0.601297).Within(1e-6), "ONCO-CLONAL-001 M3: CCF 0.601297");
            Assert.That(clonal.ClonalCount, Is.EqualTo(1), "ONCO-CLONAL-001 M6: the counts partition the calls");
            Assert.That(clonal.SubclonalCount, Is.EqualTo(0), "ONCO-CLONAL-001 M6");
        });
    }

    #endregion
}
