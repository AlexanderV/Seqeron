// MCP-ONCO-001 - MCP tool `identify_clonal_mutations` (delegates to OncologyAnalyzer.IdentifyClonalMutations(IEnumerable<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S127 / D127 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CLONAL-001 - docs/Evidence/ONCO-CLONAL-001-Evidence.md, tests/TestSpecs/ONCO-CLONAL-001.md
// Source: Landau et al. (2013), Evolution and Impact of Subclonal Mutations in CLL, Cell 152(4):714-726 - a mutation is clonal when its CCF posterior places it at 1; https://doi.org/10.1016/j.cell.2013.01.019
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyClonalMutationsTests
{
    #region identify_clonal_mutations

    // S127 - schema: the CCF list is required; CCF values are fractions (capped at 1 by the CCF contract).
    [Test]
    public void IdentifyClonalMutations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyClonalMutations(new[] { 0.96, 0.95, 1.0, 0.5, 0.951 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyClonalMutations(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyClonalMutations(new[] { -0.1 }));
        });
    }

    // D127 - ONCO-CLONAL-001 M8: the clonality cut-off is strictly > 0.95, so of {0.96, 0.95, 1.0, 0.5,
    // 0.951} the clonal indices are {0, 2, 4} (0.95 itself is subclonal).
    [Test]
    public void IdentifyClonalMutations_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.IdentifyClonalMutations(new[] { 0.96, 0.95, 1.0, 0.5, 0.951 }).Indices,
            Is.EqualTo(new[] { 0, 2, 4 }),
            "ONCO-CLONAL-001 M8: strict > 0.95 clonality cut-off (Landau et al. 2013)");
    }

    #endregion
}
