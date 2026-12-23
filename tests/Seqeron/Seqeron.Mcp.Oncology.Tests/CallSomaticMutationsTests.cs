// MCP-ONCO-001 - MCP tool `call_somatic_mutations` (delegates to OncologyAnalyzer.CallSomaticMutations(IEnumerable<VariantObservation>, double, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S030 / D030 (M17 schema+binding, M18 delegation)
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
public sealed class CallSomaticMutationsTests
{
    #region call_somatic_mutations

    private static VariantObservationItem Somatic => new("chr7", 140753336, "A", "T", 25, 100, 0, 100);

    private static VariantObservationItem Germline => new("chr1", 100, "C", "G", 48, 100, 50, 100);

    // S030 - schema: the variant list is required; the two VAF thresholds are fractions in [0, 1].
    [Test]
    public void CallSomaticMutations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CallSomaticMutations(new[] { Somatic }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallSomaticMutations(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallSomaticMutations(new[] { Somatic }, tumorVafThreshold: 1.5));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallSomaticMutations(new[] { Somatic }, normalVafThreshold: -0.1));
        });
    }

    // D030 - ONCO-SOMATIC-001 M1/M2: tumour 25/100 with a clean normal is Somatic with score 0.25;
    // tumour 48/100 with normal 50/100 is Germline (both allele fractions near 0.5).
    [Test]
    public void CallSomaticMutations_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.CallSomaticMutations(new[] { Somatic, Germline }).Calls;

        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(2), "every input variant is classified, order preserved");
            Assert.That(calls[0].Status, Is.EqualTo("Somatic"),
                "ONCO-SOMATIC-001 M1: tumour VAF 0.25, normal VAF 0 (Saunders et al. 2012)");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.25).Within(1e-10), "ONCO-SOMATIC-001 M1");
            Assert.That(calls[1].Status, Is.EqualTo("Germline"),
                "ONCO-SOMATIC-001 M2: a variant at ~0.5 VAF in the matched normal is germline");
        });
    }

    #endregion
}
