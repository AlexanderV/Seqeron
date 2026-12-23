// MCP-ONCO-001 - MCP tool `detect_oxog_artifacts` (delegates to OncologyAnalyzer.DetectOxoGArtifacts(IEnumerable<ArtifactObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S076 / D076 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md
// Source: Chen et al. (2017), Science 355(6326):752-756 (8-oxoguanine damage) and Costello et al. (2013), Nucleic Acids Res 41(6):e67 - oxidative damage produces G>T (and the reverse-complement C>A) artifacts; the Damage-estimator GIV score is the ratio of alternate reads on read 1 to read 2, damaged above 1.5; https://doi.org/10.1126/science.aai8690
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectOxogArtifactsTests
{
    #region detect_oxog_artifacts

    // S076 - schema: the observation list is required.
    [Test]
    public void DetectOxogArtifacts_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectOxogArtifacts(Observations()));
        Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectOxogArtifacts(null!));
    }

    // D076 - ONCO-ARTIFACT-001 M3/M6: the tool selects the confirmed 8-oxoguanine artifacts, it does not
    // report one call per observation. The G>T observation with 200 alternate reads on read 1 and 100 on
    // read 2 has GIV 2.0, above the Damage-estimator threshold of 1.5, so it is the one call returned; the
    // A>G observation is in no artifact class and is therefore absent (classify_artifact is the tool that
    // reports a verdict for an observation of any class).
    [Test]
    public void DetectOxogArtifacts_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.DetectOxogArtifacts(Observations()).Calls;

        Assert.That(calls, Has.Count.EqualTo(1),
            "ONCO-ARTIFACT-001 M3/M5: only the confirmed OxoG observation is returned, not the A>G one");
        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Type, Is.EqualTo("OxoG"), "ONCO-ARTIFACT-001 M3 (Chen et al. 2017)");
            Assert.That(calls[0].GivScore, Is.EqualTo(2.0).Within(1e-12),
                "ONCO-ARTIFACT-001 M6: GIV = 200/100 = 2.0");
            Assert.That(calls[0].IsArtifact, Is.True, "ONCO-ARTIFACT-001 M6: GIV 2.0 > 1.5 (Damage-estimator)");
            Assert.That(calls.Select(c => c.Type), Does.Not.Contain("None"),
                "ONCO-ARTIFACT-001 M5: A>G is not an artifact class, so it is not an OxoG call");
        });
    }

    private static ArtifactObservationItem[] Observations() =>
    [
        new("G", "T", 500, 500, 150, 150, 200, 100),
        new("A", "G", 500, 500, 150, 150, 150, 150),
    ];

    #endregion
}
