// MCP-ONCO-001 - MCP tool `somatic_score` (delegates to OncologyAnalyzer.CalculateSomaticScore(VariantObservation); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S178 / D178 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SOMATIC-001 - docs/Evidence/ONCO-SOMATIC-001-Evidence.md, tests/TestSpecs/ONCO-SOMATIC-001.md
// Source: Saunders et al. (2012), Strelka, Bioinformatics 28(14):1811-1817, https://doi.org/10.1093/bioinformatics/bts271 (tumour/normal somatic calling)
// Source: GATK Mutect2 documentation (Benjamin et al. 2019), mutect.tex - allele fraction AF = alt reads / total reads; https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex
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
public sealed class SomaticScoreTests
{
    #region somatic_score

    // S178 - schema: the variant observation is required and its read counts are validated.
    [Test]
    public void SomaticScore_Schema_ValidatesCorrectly()
    {
        var variant = new VariantObservationItem("chr7", 140753336, "A", "T", 25, 100, 0, 100);

        Assert.DoesNotThrow(() => OncologyTools.SomaticScore(variant));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SomaticScore(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.SomaticScore(
                new VariantObservationItem("chr7", 140753336, "A", "T", 101, 100, 0, 100)));
        });
    }

    // D178 - ONCO-SOMATIC-001 M1: tumour 25/100 (VAF 0.25), normal 0/100 (VAF 0) -> somatic score 0.25,
    // the tumour-minus-normal allele-fraction evidence of the Strelka / Mutect2 somatic model.
    [Test]
    public void SomaticScore_Binding_InvokesSuccessfully()
    {
        var variant = new VariantObservationItem("chr7", 140753336, "A", "T", 25, 100, 0, 100);

        Assert.That(OncologyTools.SomaticScore(variant).SomaticScore, Is.EqualTo(0.25).Within(1e-10),
            "ONCO-SOMATIC-001 M1: tumour VAF 0.25 against a clean normal (Saunders et al. 2012)");
    }

    #endregion
}
