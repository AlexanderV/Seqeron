// MCP-ONCO-001 - MCP tool `call_variant_origin` (delegates to OncologyAnalyzer.CallVariantOrigin(IEnumerable<ChipVariant>, IEnumerable<WbcObservation>, double, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S032 / D032 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md (strict matched-WBC origin rows OC1-OC3)
// Source: Bolton et al. (2020), Nat Genet 52(11):1219-1226, Methods - a variant is called white-blood-cell
//   (clonal-haematopoiesis) origin when the matched WBC carries it at "a variant allele fraction of at least
//   2% and at least 10 supporting reads" AND the blood VAF is "at least twice that in the tumor or 1.5 times
//   ... if the tumor biopsy site was a lymph node"; otherwise it is tumour-derived;
//   https://doi.org/10.1038/s41588-020-00710-0
// Source: Razavi et al. (2019), Nat Med 25:1928-1937 - a cfDNA variant absent from the matched WBC stays a
//   tumour candidate even in a CH driver gene; https://doi.org/10.1038/s41591-019-0652-7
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
public sealed class CallVariantOriginTests
{
    #region call_variant_origin

    // S032 - schema: both lists are required, the VAF fold is positive and the WBC VAF floor is a fraction
    // in [0, 1] with a non-negative read floor.
    [Test]
    public void CallVariantOrigin_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CallVariantOrigin(
            [Variant("DNMT3A", 0.10)], [Wbc(0.30, 40)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallVariantOrigin(null!, [Wbc(0.30, 40)]));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallVariantOrigin([Variant("DNMT3A", 0.10)], null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallVariantOrigin(
                [Variant("DNMT3A", 0.10)], [Wbc(0.30, 40)], wbcVafFold: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallVariantOrigin(
                [Variant("DNMT3A", 0.10)], [Wbc(0.30, 40)], chipMinWbcVaf: 1.5));
            Assert.Catch<ArgumentException>(() => OncologyTools.CallVariantOrigin(
                [Variant("DNMT3A", 0.10)], [Wbc(0.30, 40)], minWbcAltReads: -1));
        });
    }

    // D032 - ONCO-CHIP-001 OC1 (Bolton et al. 2020): a tumour variant at VAF 0.10 whose matched WBC carries
    // it at VAF 0.30 with 40 supporting reads satisfies all three conditions (>= 2 % WBC VAF, >= 10 reads,
    // WBC VAF >= 2x the tumour VAF) and is called clonal-haematopoiesis origin; the call reports the matched
    // WBC evidence it used.
    [Test]
    public void CallVariantOrigin_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.CallVariantOrigin([Variant("DNMT3A", 0.10)], [Wbc(0.30, 40)]).Calls;

        Assert.That(calls, Has.Count.EqualTo(1), "ONCO-CHIP-001: one call per input variant, order preserved");
        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Origin, Is.EqualTo("Chip"),
                "ONCO-CHIP-001 OC1: WBC VAF 0.30 >= 2 %, 40 reads >= 10 and 0.30 >= 2 x 0.10 (Bolton et al. 2020)");
            Assert.That(calls[0].WbcVaf, Is.EqualTo(0.30).Within(1e-10),
                "ONCO-CHIP-001 OC1: the call reports the matched-WBC allele fraction it used");
            Assert.That(calls[0].WbcAltReads, Is.EqualTo(40),
                "ONCO-CHIP-001 OC1: the call reports the matched-WBC supporting reads it used");
        });
    }

    // D032 / ONCO-CHIP-001 OC2 (Razavi et al. 2019 / Bolton et al. 2020): a variant with no matched-WBC
    // observation at its locus is tumour-derived even in a CH driver gene at high VAF - the strict rule does
    // not fall back to the gene heuristic.
    [Test]
    public void CallVariantOrigin_Binding_AbsentFromWbcIsTumourOrigin()
    {
        var calls = OncologyTools.CallVariantOrigin(
            [Variant("DNMT3A", 0.40)], Array.Empty<WbcObservationItem>()).Calls;

        Assert.That(calls[0].Origin, Is.EqualTo("Tumor"),
            "ONCO-CHIP-001 OC2: absent from the matched WBC => tumour origin, despite the CH gene (Razavi et al. 2019)");
    }

    private static ChipVariantItem Variant(string gene, double vaf) =>
        new("1", 100, "A", "T", gene, vaf);

    private static WbcObservationItem Wbc(double vaf, int altReads) =>
        new("1", 100, "A", "T", vaf, altReads);

    #endregion
}
