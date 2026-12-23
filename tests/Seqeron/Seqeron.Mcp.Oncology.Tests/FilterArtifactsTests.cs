// MCP-ONCO-001 - MCP tool `filter_artifacts` (delegates to OncologyAnalyzer.FilterArtifacts(IEnumerable<ArtifactObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S099 / D099 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md
// Source: Do & Dobrovic (2015), Clin Chem 61(1):64-71 - formalin-fixation cytosine deamination produces C>T (and the reverse-complement G>A) artifacts; https://doi.org/10.1373/clinchem.2014.223040
// Source: Chen et al. (2017), Science 355(6326):752-756 (8-oxoguanine damage) and Costello et al. (2013), Nucleic Acids Res 41(6):e67 - oxidative damage produces G>T (and the reverse-complement C>A) artifacts; the Damage-estimator GIV score is the ratio of alternate reads on read 1 to read 2, damaged above 1.5; https://doi.org/10.1126/science.aai8690
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FilterArtifactsTests
{
    #region filter_artifacts

    // S099 - schema: the observation list is required.
    [Test]
    public void FilterArtifacts_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FilterArtifacts(Observations()));
        Assert.Throws<ArgumentNullException>(() => OncologyTools.FilterArtifacts(null!));
    }

    // D099 - ONCO-ARTIFACT-001 TestSpec M7: the strand-biased C>T FFPE observation is removed and the balanced A>G
    // observation is kept, so the filter returns a subset of its input (INV-1).
    [Test]
    public void FilterArtifacts_Binding_InvokesSuccessfully()
    {
        var kept = OncologyTools.FilterArtifacts(Observations()).Variants;

        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(1),
                "ONCO-ARTIFACT-001 M7: the FFPE-deamination artifact is removed (Do & Dobrovic 2015)");
            Assert.That((kept[0].ReferenceAllele, kept[0].AlternateAllele), Is.EqualTo(("A", "G")),
                "ONCO-ARTIFACT-001 M5: a non-artifact substitution survives the filter");
        });
    }

    private static ArtifactObservationItem[] Observations() =>
    [
        new("C", "T", 500, 500, 200, 0, 200, 5),      // strand-biased FFPE C>T, GIV 40
        new("A", "G", 500, 500, 150, 150, 150, 150),  // balanced, no artifact class
    ];

    #endregion
}
