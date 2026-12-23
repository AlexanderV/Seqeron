// MCP-ONCO-001 - MCP tool `match_known_fusions` (delegates to OncologyAnalyzer.MatchKnownFusions(FusionCall, IReadOnlyDictionary<string, string>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S150 / D150 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-002 - docs/Evidence/ONCO-FUSION-002-Evidence.md, tests/TestSpecs/ONCO-FUSION-002.md
// Source: Bruford et al. (2021), HGNC recommendations for the designation of gene fusions, Leukemia 35(11):3040-3043 - a fusion is written 5' gene, double colon, 3' gene (e.g. BCR::ABL1); https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MatchKnownFusionsTests
{
    #region match_known_fusions

    private static FusionCallItem Call() => new("EML4", "ALK", 5, 4, 9, "InFrame");

    // S150 - schema: the call and the catalogue are required.
    [Test]
    public void MatchKnownFusions_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.MatchKnownFusions(
            Call(), new Dictionary<string, string> { ["EML4::ALK"] = "NSCLC driver" }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchKnownFusions(null!, new Dictionary<string, string>()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchKnownFusions(Call(), null!));
        });
    }

    // D150 - ONCO-FUSION-002 M3/M4: the catalogue is keyed by the HGNC designation, so EML4->ALK matches
    // "EML4::ALK" and not the reciprocal key "ALK::EML4".
    [Test]
    public void MatchKnownFusions_Binding_InvokesSuccessfully()
    {
        var matched = OncologyTools.MatchKnownFusions(
            Call(), new Dictionary<string, string> { ["EML4::ALK"] = "NSCLC driver" });
        var notMatched = OncologyTools.MatchKnownFusions(
            Call(), new Dictionary<string, string> { ["ALK::EML4"] = "reciprocal" });

        Assert.Multiple(() =>
        {
            Assert.That(matched.Designation, Is.EqualTo("EML4::ALK"),
                "ONCO-FUSION-002 M3: HGNC designation of the call (Bruford et al. 2021)");
            Assert.That(matched.IsKnown, Is.True, "ONCO-FUSION-002 M3: the designation is in the catalogue");
            Assert.That(matched.Annotation, Is.EqualTo("NSCLC driver"),
                "ONCO-FUSION-002 M3: the catalogue annotation is returned unchanged");
            Assert.That(notMatched.IsKnown, Is.False,
                "ONCO-FUSION-002 M4: the reciprocal designation is a different fusion");
            Assert.That(notMatched.Annotation, Is.Null, "ONCO-FUSION-002 M4: no annotation without a match");
        });
    }

    #endregion
}
