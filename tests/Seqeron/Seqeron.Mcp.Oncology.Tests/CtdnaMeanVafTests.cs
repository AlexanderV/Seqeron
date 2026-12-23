// MCP-ONCO-001 - MCP tool `ctdna_mean_vaf` (delegates to OncologyAnalyzer.CalculateMeanVaf(IEnumerable<VariantObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S059 / D059 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CTDNA-001 - docs/Evidence/ONCO-CTDNA-001-Evidence.md, tests/TestSpecs/ONCO-CTDNA-001.md
// Source: ONCO-CTDNA-001 TestSpec M9 - the mean VAF of the tracked reporters (Newman et al. 2014, CAPP-Seq, Nat Med 20(5):548-554; https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/)
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CtdnaMeanVafTests
{
    #region ctdna_mean_vaf

    // S059 - schema: the reporter list is required and must not be empty.
    [Test]
    public void CtdnaMeanVaf_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CtdnaMeanVaf(Reporters()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CtdnaMeanVaf(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CtdnaMeanVaf(Array.Empty<VariantObservationItem>()));
        });
    }

    // D059 - ONCO-CTDNA-001 TestSpec M9: reporters at 5/100, 30/100 and 1/100 have VAFs 0.05, 0.30 and
    // 0.01, so the mean VAF is (0.05 + 0.30 + 0.01) / 3 = 0.12.
    [Test]
    public void CtdnaMeanVaf_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.CtdnaMeanVaf(Reporters()).MeanVaf, Is.EqualTo(0.12).Within(1e-10),
            "ONCO-CTDNA-001 M9: (0.05 + 0.30 + 0.01) / 3 = 0.12");
    }

    private static VariantObservationItem[] Reporters() =>
    [
        new("chr1", 100, "A", "T", 5, 100, 0, 100),
        new("chr2", 200, "C", "G", 30, 100, 0, 100),
        new("chr3", 300, "G", "A", 1, 100, 0, 100),
    ];

    #endregion
}
