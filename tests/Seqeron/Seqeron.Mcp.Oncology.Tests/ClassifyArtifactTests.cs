// MCP-ONCO-001 - MCP tool `classify_artifact` (delegates to OncologyAnalyzer.ClassifyArtifact(ArtifactObservation); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S036 / D036 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md
// Source: Do & Dobrovic (2015), Clin Chem 61(1):64-71 - formalin-fixation cytosine deamination produces C>T (and the reverse-complement G>A) artifacts; https://doi.org/10.1373/clinchem.2014.223040
// Source: Chen et al. (2017), Science 355(6326):752-756 (8-oxoguanine damage) and Costello et al. (2013), Nucleic Acids Res 41(6):e67 - oxidative damage produces G>T (and the reverse-complement C>A) artifacts; the Damage-estimator GIV score is the ratio of alternate reads on read 1 to read 2, damaged above 1.5; https://doi.org/10.1126/science.aai8690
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
public sealed class ClassifyArtifactTests
{
    #region classify_artifact

    // S036 - schema: the observation is required, the alleles are single bases and the read counts are
    // non-negative.
    [Test]
    public void ClassifyArtifact_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyArtifact(Observation("C", "T")));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyArtifact(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyArtifact(Observation("N", "T")));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyArtifact(
                new ArtifactObservationItem("C", "T", -1, 50, 20, 20, 20, 20)));
        });
    }

    // D036 - ONCO-ARTIFACT-001 M1-M5: C>T and G>A are FFPE deamination (Do & Dobrovic 2015), G>T and C>A are
    // oxidative damage (Chen et al. 2017), and A>G is in neither class.
    [TestCase("C", "T", "FfpeDeamination", "ONCO-ARTIFACT-001 M1: FFPE cytosine deamination (Do & Dobrovic 2015)")]
    [TestCase("G", "A", "FfpeDeamination", "ONCO-ARTIFACT-001 M2: the reverse complement of C>T")]
    [TestCase("G", "T", "OxoG", "ONCO-ARTIFACT-001 M3: 8-oxoguanine damage (Chen et al. 2017)")]
    [TestCase("C", "A", "OxoG", "ONCO-ARTIFACT-001 M4: the reverse complement of G>T")]
    [TestCase("A", "G", "None", "ONCO-ARTIFACT-001 M5: the artifact classes are specific")]
    public void ClassifyArtifact_Binding_InvokesSuccessfully(string reference, string alternate, string expected, string because)
    {
        Assert.That(OncologyTools.ClassifyArtifact(Observation(reference, alternate)).Type, Is.EqualTo(expected), because);
    }

    // D036 - ONCO-ARTIFACT-001 M6: GIV = alt reads on read 1 / alt reads on read 2 = 200 / 100 = 2.0, above the
    // Damage-estimator damaged threshold of 1.5.
    [Test]
    public void ClassifyArtifact_Binding_ReportsTheGivScore()
    {
        Assert.That(OncologyTools.ClassifyArtifact(
                new ArtifactObservationItem("G", "T", 500, 500, 150, 150, 200, 100)).GivScore,
            Is.EqualTo(2.0).Within(1e-12),
            "ONCO-ARTIFACT-001 M6: GIV = R1/R2 = 200/100 = 2.0 (> 1.5, Damage-estimator)");
    }

    private static ArtifactObservationItem Observation(string reference, string alternate) =>
        new(reference, alternate, 50, 50, 20, 20, 20, 20);

    #endregion
}
