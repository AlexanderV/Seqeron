// MCP-ONCO-001 - MCP tool `learn_read_orientation_model` (delegates to OncologyAnalyzer.LearnReadOrientationModel(IEnumerable<ReadOrientationSite>, double, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S144 / D144 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md R4
// Source: GATK 4.6.1.0 `LearnReadOrientationModel` - an EM fit of the per-3-base-context mixture over the
//   twelve states f1r2_a..f1r2_t, f2r1_a..f2r1_t, hom_ref, germline_het, somatic_het, hom_var;
//   https://github.com/broadinstitute/gatk/tree/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/readorientation
// The expected prior tables are the ONCO-ARTIFACT-001 R4 oracle written by `gatk LearnReadOrientationModel`
// on exactly the sites of ReadOrientationModelData, not a run of this library.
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
public sealed class LearnReadOrientationModelTests
{
    // GATK state order of the prior vector (ReadOrientationState): f1r2_a..f1r2_t, f2r1_a..f2r1_t,
    // hom_ref, germline_het, somatic_het, hom_var.
    private const int F1R2G = 2;
    private const int HomRef = 8;

    #region learn_read_orientation_model

    // S144 - schema: the site list is required, the reference context is exactly three bases, the alternate
    // base differs from the middle base of the context, and the EM controls are positive.
    [Test]
    public void LearnReadOrientationModel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.LearnReadOrientationModel(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.LearnReadOrientationModel(
                [new ReadOrientationSiteItem("CC", "A", 10, 10, 0, 5)]),
                "the reference context is three bases, the site being the middle one");
            Assert.Catch<ArgumentException>(() => OncologyTools.LearnReadOrientationModel(
                [new ReadOrientationSiteItem("CCG", "C", 10, 10, 0, 5)]),
                "the alternate base must differ from the reference base");
            Assert.Catch<ArgumentException>(() => OncologyTools.LearnReadOrientationModel(
                ReadOrientationModelData.Sites(), maxIterations: 0));
        });
    }

    // D144 - ONCO-ARTIFACT-001 R4: on the GATK oracle's site table the model learns one prior per 3-base
    // context (all 64 contexts, untouched ones keeping the flat prior). For CCG the learned F1R2-to-G
    // artifact probability is 7.936507936507937E-4 and the hom-ref probability 0.8275267462034978, from 125
    // examples of which 25 carry an alternate read (`gatk LearnReadOrientationModel` 4.6.1.0).
    [Test]
    public void LearnReadOrientationModel_Binding_InvokesSuccessfully()
    {
        var priors = OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()).Priors;

        Assert.That(priors, Has.Count.EqualTo(64),
            "ONCO-ARTIFACT-001 R4: GATK keeps a prior for every 3-base reference context");
        Assert.Multiple(() =>
        {
            Assert.That(priors["CCG"].Probabilities[F1R2G], Is.EqualTo(7.936507936507937E-4).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: CCG F1R2-to-G prior (GATK 4.6.1.0 prior table)");
            Assert.That(priors["CCG"].Probabilities[HomRef], Is.EqualTo(0.8275267462034978).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: CCG hom-ref prior (GATK 4.6.1.0 prior table)");
            Assert.That(priors["CCG"].Probabilities[4], Is.EqualTo(0.14097201710589863).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: CCG F2R1-to-A prior - the artifact this context carries (GATK 4.6.1.0)");
            Assert.That((priors["CCG"].NumExamples, priors["CCG"].NumAltExamples), Is.EqualTo((125, 25)),
                "ONCO-ARTIFACT-001 R4: 125 CCG sites of which 25 carry an alternate read (GATK 4.6.1.0)");
            Assert.That(priors["ACG"].Probabilities[HomRef], Is.EqualTo(0.9058200243438904).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: ACG hom-ref prior (GATK 4.6.1.0 prior table)");
            Assert.That((priors["ACG"].NumExamples, priors["ACG"].NumAltExamples), Is.EqualTo((104, 9)),
                "ONCO-ARTIFACT-001 R4: 104 ACG sites of which 9 carry an alternate read (GATK 4.6.1.0)");
            Assert.That(priors["CGT"].Probabilities[HomRef], Is.EqualTo(0.9058200243438904).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: CGT is the reverse complement of ACG and shares its prior (GATK 4.6.1.0)");
        });
    }

    // D144 / ONCO-ARTIFACT-001 R4: a context without a single alternate record keeps the flat prior - zero
    // for the two artifacts that would point at the reference base and 0.1 for hom-ref (GATK).
    [Test]
    public void LearnReadOrientationModel_Binding_UntouchedContextKeepsTheFlatPrior()
    {
        var priors = OncologyTools.LearnReadOrientationModel(ReadOrientationModelData.Sites()).Priors;

        Assert.Multiple(() =>
        {
            Assert.That(priors["AGA"].NumExamples, Is.Zero,
                "ONCO-ARTIFACT-001 R4: the AGA sites of the table carry no alternate read, so the EM sees no example");
            Assert.That(priors["AGA"].Probabilities[F1R2G], Is.Zero,
                "ONCO-ARTIFACT-001 R4: an artifact to the reference base itself has probability 0 (GATK)");
            Assert.That(priors["AGA"].Probabilities[HomRef], Is.EqualTo(0.1).Within(1e-12),
                "ONCO-ARTIFACT-001 R4: the flat GATK prior gives hom-ref 0.1");
        });
    }

    #endregion
}
