// MCP-ONCO-001 - MCP tool `read_orientation_artifact_probability` (delegates to OncologyAnalyzer.CalculateReadOrientationArtifactProbability(ReadOrientationPrior, ReadOrientationSite); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S165 / D165 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md R5
// Source: GATK 4.6.1.0 `LearnReadOrientationModelEngine.computeResponsibilities` with `givenNotHomRef`, read as
//   `ReadOrientationFilter` does - the posterior is the larger of the two orientation-artifact states of the
//   alternate base; https://github.com/broadinstitute/gatk/tree/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/readorientation
// The expected posteriors are the ONCO-ARTIFACT-001 R5 oracle of GATK 4.6.1.0 on the priors learned from
// ReadOrientationModelData, not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ReadOrientationArtifactProbabilityTests
{
    #region read_orientation_artifact_probability

    // S165 - schema: the prior and the site are required, the site's counts are non-negative, and the
    // prior's context must be the site's context (a prior of another context cannot score it).
    [Test]
    public void ReadOrientationArtifactProbability_Schema_ValidatesCorrectly()
    {
        var priors = OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()).Priors;
        var site = new ReadOrientationSiteItem("CCG", "A", 10, 10, 0, 5);

        Assert.DoesNotThrow(() => OncologyTools.ReadOrientationArtifactProbability(priors["CCG"], site));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReadOrientationArtifactProbability(null!, site));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReadOrientationArtifactProbability(priors["CCG"], null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ReadOrientationArtifactProbability(priors["CGG"], site),
                "the prior must belong to the site's reference context");
            Assert.Throws<ArgumentException>(() => OncologyTools.ReadOrientationArtifactProbability(
                priors["CCG"], site with { RefF1R2 = -1 }));
        });
    }

    // D165 - ONCO-ARTIFACT-001 R5 (GATK 4.6.1.0 computeResponsibilities, givenNotHomRef):
    //   CCG A, [20,22,0,12]  -> 0.9994552710875153   (all alternate reads in one orientation)
    //   CCG A, [20,22,6,6]   -> 8.785444774882824E-6 (alternate reads balanced over the orientations)
    //   CGG T, [30,28,9,0]   -> 0.9992339838204157
    //   ACG T, [25,27,6,0]   -> 0.9948474380449336
    //   CCG A, [300,310,2,40]-> 0.9999784268877472
    [TestCase("CCG", "A", 20, 22, 0, 12, 0.9994552710875153, TestName = "ReadOrientationArtifactProbability_Binding_Gatk_CcgOneOrientation")]
    [TestCase("CCG", "A", 20, 22, 6, 6, 8.785444774882824E-6, TestName = "ReadOrientationArtifactProbability_Binding_Gatk_CcgBalanced")]
    [TestCase("CGG", "T", 30, 28, 9, 0, 0.9992339838204157, TestName = "ReadOrientationArtifactProbability_Binding_Gatk_Cgg")]
    [TestCase("ACG", "T", 25, 27, 6, 0, 0.9948474380449336, TestName = "ReadOrientationArtifactProbability_Binding_Gatk_Acg")]
    [TestCase("CCG", "A", 300, 310, 2, 40, 0.9999784268877472, TestName = "ReadOrientationArtifactProbability_Binding_Gatk_CcgDeep")]
    public void ReadOrientationArtifactProbability_Binding_InvokesSuccessfully(
        string context, string alternate, int refF1R2, int refF2R1, int altF1R2, int altF2R1, double expected)
    {
        var priors = OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()).Priors;

        var probability = OncologyTools.ReadOrientationArtifactProbability(
            priors[context],
            new ReadOrientationSiteItem(context, alternate, refF1R2, refF2R1, altF1R2, altF2R1)).ArtifactProbability;

        Assert.That(probability, Is.EqualTo(expected).Within(Math.Max(1e-15, expected * 1e-8)),
            $"ONCO-ARTIFACT-001 R5: GATK 4.6.1.0 orientation-artifact posterior of {context} {alternate} " +
            $"[{refF1R2},{refF2R1},{altF1R2},{altF2R1}]");
    }

    // D165 / ONCO-ARTIFACT-001 R5: a context the prior table cannot address (an N in the reference context)
    // carries no orientation evidence, so the posterior is 0 rather than an error (GATK).
    [Test]
    public void ReadOrientationArtifactProbability_Binding_UnknownContextHasNoArtifactEvidence()
    {
        var priors = OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()).Priors;

        Assert.That(OncologyTools.ReadOrientationArtifactProbability(
                priors["CCG"], new ReadOrientationSiteItem("NCG", "A", 10, 10, 0, 5)).ArtifactProbability,
            Is.Zero,
            "ONCO-ARTIFACT-001 R5: a reference context with an N is not modelled => posterior 0 (GATK)");
    }

    #endregion
}
