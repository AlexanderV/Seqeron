// MCP-ONCO-001 - MCP tool `estimate_immune_infiltration` (delegates to ImmuneAnalyzer.EstimateInfiltration(IReadOnlyDictionary<string, double>, IReadOnlyList<string>?, IReadOnlyList<string>?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S082 / D082 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-IMMUNE-001 - docs/Evidence/ONCO-IMMUNE-001-Evidence.md, tests/TestSpecs/ONCO-IMMUNE-001.md
// Source: Yoshihara et al. (2013), ESTIMATE, Nat Commun 4:2612 - the immune and stromal scores are single-sample GSEA enrichment scores of the 141-gene immune and stromal signatures, and the tumour purity is cos(0.6049872018 + 0.0001467884 * ESTIMATE score); https://doi.org/10.1038/ncomms3612
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimateImmuneInfiltrationTests
{
    #region estimate_immune_infiltration

    // S082 - schema: the expression profile is required (an empty profile is legal, see D082); gene names
    // are non-empty.
    [Test]
    public void EstimateImmuneInfiltration_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateImmuneInfiltration(new Dictionary<string, double>()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateImmuneInfiltration(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateImmuneInfiltration(
                new Dictionary<string, double> { [""] = 1.0 }));
        });
    }

    // D082 - ONCO-IMMUNE-001 M1: an empty expression profile overlaps neither signature, so both single-sample
    // GSEA enrichment scores are 0, the ESTIMATE score is 0 and the reported tumour purity is the ESTIMATE
    // transform at score 0, cos(0.6049872018) (Yoshihara et al. 2013).
    //
    // NOTE (finding F-1 / OQ-6): ONCO-IMMUNE-001 reports the purity transform without the Affymetrix-platform
    // guard that the ESTIMATE paper attaches to it; the limitation side of that is asserted separately in
    // LimitationErrorTests.EstimateImmuneInfiltration_UnderStrict_DoesNotLeakTheEstimateTransformedPurity.
    [Test]
    public void EstimateImmuneInfiltration_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.EstimateImmuneInfiltration(new Dictionary<string, double>());

        Assert.Multiple(() =>
        {
            Assert.That(result.ImmuneScore, Is.EqualTo(0.0).Within(1e-12),
                "ONCO-IMMUNE-001 M1: no overlap with the 141-gene immune signature (Yoshihara et al. 2013)");
            Assert.That(result.StromalScore, Is.EqualTo(0.0).Within(1e-12),
                "ONCO-IMMUNE-001 M1: no overlap with the stromal signature");
            Assert.That(result.EstimateScore, Is.EqualTo(0.0).Within(1e-12),
                "ONCO-IMMUNE-001 M1: the ESTIMATE score is the sum of the two scores");
            Assert.That(result.TumorPurity, Is.EqualTo(Math.Cos(0.6049872018)).Within(1e-12),
                "ONCO-IMMUNE-001 M1: cos(0.6049872018 + 0.0001467884 * 0) (Yoshihara et al. 2013)");
            Assert.That(result.OverlappingImmuneGenes, Is.EqualTo(0), "ONCO-IMMUNE-001 M1: no overlapping genes");
            Assert.That(result.OverlappingStromalGenes, Is.EqualTo(0), "ONCO-IMMUNE-001 M1");
        });
    }

    #endregion
}
