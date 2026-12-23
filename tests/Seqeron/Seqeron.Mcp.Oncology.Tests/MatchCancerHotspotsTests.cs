// MCP-ONCO-001 - MCP tool `match_cancer_hotspots` (delegates to OncologyAnalyzer.MatchCancerHotspots(GeneMutation, IReadOnlyCollection<(string, int)>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S149 / D149 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-DRIVER-001 - docs/Evidence/ONCO-DRIVER-001-Evidence.md, tests/TestSpecs/ONCO-DRIVER-001.md
// Source: Miller et al. (2017), cancer hotspots, Genome Medicine 9:4 (Chang et al. 2016, Nat Biotechnol 34:155) - a hotspot is a (gene, codon) recurrently mutated across tumours; https://www.cancerhotspots.org/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MatchCancerHotspotsTests
{
    #region match_cancer_hotspots

    // S149 - schema: the mutation and the hotspot set are required.
    [Test]
    public void MatchCancerHotspots_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.MatchCancerHotspots(
            new GeneMutationItem("BRAF", 600, "Missense"), Hotspots()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchCancerHotspots(null!, Hotspots()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchCancerHotspots(
                new GeneMutationItem("BRAF", 600, "Missense"), null!));
        });
    }

    // D149 - ONCO-DRIVER-001 M5/M6: a variant at a (gene, codon) in the hotspot set matches; one at another
    // codon of the same gene, or in another gene, does not.
    [Test]
    public void MatchCancerHotspots_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.MatchCancerHotspots(
                    new GeneMutationItem("BRAF", 600, "Missense"), Hotspots()).IsHotspot, Is.True,
                "ONCO-DRIVER-001 M5: (BRAF, 600) is in the hotspot set (Miller et al. 2017)");
            Assert.That(OncologyTools.MatchCancerHotspots(
                    new GeneMutationItem("BRAF", 601, "Missense"), Hotspots()).IsHotspot, Is.False,
                "ONCO-DRIVER-001 M6: a hotspot is a specific codon, not a gene");
            Assert.That(OncologyTools.MatchCancerHotspots(
                    new GeneMutationItem("EGFR", 600, "Missense"), Hotspots()).IsHotspot, Is.False,
                "ONCO-DRIVER-001 M6: the gene must match too");
        });
    }

    private static HotspotItem[] Hotspots() => [new("BRAF", 600), new("IDH1", 132)];

    #endregion
}
