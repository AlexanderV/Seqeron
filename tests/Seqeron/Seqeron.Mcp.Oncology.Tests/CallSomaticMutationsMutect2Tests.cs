// MCP-ONCO-001 - MCP tool `call_somatic_mutations_mutect2` (delegates to OncologyAnalyzer.CallSomaticMutationsMutect2(IEnumerable<VariantObservation>, int, bool, double, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S031 / D031 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SOMATIC-001 - docs/Evidence/ONCO-SOMATIC-001-Evidence.md, tests/TestSpecs/ONCO-SOMATIC-001.md (Mutect2 rows)
// Source: GATK Mutect2 (broadinstitute/gatk) - a candidate is emitted when TLOD exceeds the emission
//   threshold (default 3.0) and is called somatic when the matched normal's NLOD exceeds the normal
//   threshold (default 2.2); below the NLOD threshold the allele stays a possible germline variant;
//   https://github.com/broadinstitute/gatk
// Source: Benjamin et al. (2019), "Calling Somatic SNVs and Indels with Mutect2", bioRxiv 861054;
//   https://doi.org/10.1101/861054
// The TLOD / NLOD numbers are the ONCO-SOMATIC-001 GATK oracle, not a run of this library.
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
public sealed class CallSomaticMutationsMutect2Tests
{
    #region call_somatic_mutations_mutect2

    // S031 - schema: the variant list is required, the base quality is a Phred score and the read counts of
    // every observation are consistent.
    [Test]
    public void CallSomaticMutationsMutect2_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CallSomaticMutationsMutect2(Mutect2Panel(), baseQuality: 30));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallSomaticMutationsMutect2(null!, 30));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallSomaticMutationsMutect2(Mutect2Panel(), baseQuality: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallSomaticMutationsMutect2(
                [new VariantObservationItem("chr1", 100, "A", "T", 200, 100, 0, 100)], 30),
                "more tumour alt reads than tumour total reads is impossible");
        });
    }

    // D031 - ONCO-SOMATIC-001 (GATK oracle): the four-variant panel is classified by TLOD and NLOD -
    //   tumour 25/100, normal 0/100 : TLOD 61.54246801643632 > 3, NLOD 30.088511009736504 > 2.2 -> Somatic
    //   tumour 48/100, normal 50/100: TLOD 135.9216837925928 > 3, NLOD -143.74582613754575 <= 2.2 -> Germline
    //   tumour  2/100, normal 0/100 : TLOD 1.2661263748027127 <= 3 -> NotDetected
    //   tumour 30/100, normal 3/100 : NLOD 19.658450780899575 > 2.2 -> Somatic (not a germline het)
    [Test]
    public void CallSomaticMutationsMutect2_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.CallSomaticMutationsMutect2(Mutect2Panel(), baseQuality: 30).Calls;

        Assert.That(calls, Has.Count.EqualTo(4), "ONCO-SOMATIC-001: one call per variant, in input order");
        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Status, Is.EqualTo("Somatic"),
                "ONCO-SOMATIC-001: TLOD 61.54 > 3 and NLOD 30.09 > 2.2 (GATK Mutect2 thresholds)");
            Assert.That(calls[0].TumorLog10Odds, Is.EqualTo(61.54246801643632).Within(1e-8),
                "ONCO-SOMATIC-001: GATK TLOD of 25 alt / 75 ref at Q30");
            Assert.That(calls[0].NormalLog10Odds, Is.EqualTo(30.088511009736504).Within(1e-8),
                "ONCO-SOMATIC-001: GATK NLOD of a clean 100-read normal at Q30");
            Assert.That(calls[0].TumorVaf, Is.EqualTo(0.25).Within(1e-12), "ONCO-SOMATIC-001: tumour VAF 25/100");
            Assert.That(calls[1].Status, Is.EqualTo("Germline"),
                "ONCO-SOMATIC-001: NLOD -143.75 <= 2.2 leaves the allele a germline heterozygote (GATK)");
            Assert.That(calls[2].Status, Is.EqualTo("NotDetected"),
                "ONCO-SOMATIC-001: TLOD 1.27 is below the GATK emission threshold 3.0");
            Assert.That(calls[3].Status, Is.EqualTo("Somatic"),
                "ONCO-SOMATIC-001: three alt reads in a 100-read normal still exclude a germline het (NLOD 19.66)");
        });
    }

    // D031 / ONCO-SOMATIC-001: without a matched normal Mutect2 skips the NLOD test entirely (mutect.tex:
    // "If we have no matched normal, l_n = 1"), while a matched normal of zero coverage gives NLOD 0, which
    // does not clear the 2.2 threshold, so the allele stays possibly germline. The undefined NLOD of the
    // tumour-only call reaches the model as null, never as NaN text (INV-7).
    [Test]
    public void CallSomaticMutationsMutect2_Binding_TumorOnlyVersusUncoveredNormal()
    {
        var variant = new[] { new VariantObservationItem("chr1", 100, "A", "T", 20, 100, 0, 0) };

        var tumorOnly = OncologyTools.CallSomaticMutationsMutect2(variant, 30, hasMatchedNormal: false).Calls[0];
        var uncovered = OncologyTools.CallSomaticMutationsMutect2(variant, 30, hasMatchedNormal: true).Calls[0];

        Assert.Multiple(() =>
        {
            Assert.That(tumorOnly.Status, Is.EqualTo("Somatic"),
                "ONCO-SOMATIC-001: tumour-only mode has no normal likelihood to fail (Benjamin et al. 2019)");
            Assert.That(tumorOnly.NormalLog10Odds, Is.Null,
                "INV-7: an undefined NLOD reaches the model as null, never as NaN text");
            Assert.That(uncovered.Status, Is.EqualTo("Germline"),
                "ONCO-SOMATIC-001: a matched normal without coverage gives NLOD 0 <= 2.2 (GATK)");
            Assert.That(uncovered.NormalLog10Odds, Is.EqualTo(0.0),
                "ONCO-SOMATIC-001: no normal read makes hom-ref and het equally likely");
        });
    }

    private static VariantObservationItem[] Mutect2Panel() =>
    [
        new("chr1", 100, "A", "T", 25, 100, 0, 100),
        new("chr2", 200, "C", "G", 48, 100, 50, 100),
        new("chr3", 300, "G", "A", 2, 100, 0, 100),
        new("chr4", 400, "T", "C", 30, 100, 3, 100),
    ];

    #endregion
}
