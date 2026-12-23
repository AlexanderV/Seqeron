// MCP-ONCO-001 - MCP tool `passes_both_strands_filter` (delegates to OncologyAnalyzer.PassesBothStrandsFilter(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S160 / D160 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M25 (INV-14)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `BOTH_STRANDS.PASS = ALT_F > 0 & ALT_R > 0 | AF == 0`:
//   a locus passes when mutant reads are seen on both strands, or when there is no mutant read at all;
//   https://github.com/nrlab-CRUK/INVAR2
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class PassesBothStrandsFilterTests
{
    #region passes_both_strands_filter

    // S160 - schema: both strand counts are read counts, so neither may be negative.
    [Test]
    public void PassesBothStrandsFilter_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.PassesBothStrandsFilter(3, 2));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.PassesBothStrandsFilter(-1, 2));
            Assert.Throws<ArgumentException>(() => OncologyTools.PassesBothStrandsFilter(3, -1));
        });
    }

    // D160 - ONCO-MRD-001 M25: (3,2) -> true, (3,0) -> false, (0,4) -> false, (0,0) -> true
    // (INVAR2 BOTH_STRANDS.PASS).
    [Test]
    public void PassesBothStrandsFilter_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.PassesBothStrandsFilter(3, 2).PassesFilter, Is.True,
                "ONCO-MRD-001 M25: mutant reads on both strands pass (INVAR2 BOTH_STRANDS.PASS)");
            Assert.That(OncologyTools.PassesBothStrandsFilter(3, 0).PassesFilter, Is.False,
                "ONCO-MRD-001 M25: mutant reads only on the forward strand are strand-biased (INVAR2)");
            Assert.That(OncologyTools.PassesBothStrandsFilter(0, 4).PassesFilter, Is.False,
                "ONCO-MRD-001 M25: mutant reads only on the reverse strand are strand-biased (INVAR2)");
            Assert.That(OncologyTools.PassesBothStrandsFilter(0, 0).PassesFilter, Is.True,
                "ONCO-MRD-001 M25: no mutant read (AF == 0) cannot be strand-biased (INVAR2)");
        });
    }

    #endregion
}
