// MCP-ONCO-001 - MCP tool `call_cfdna_variant_origin` (delegates to OncologyAnalyzer.CallCfDnaVariantOrigin(IEnumerable<CfDnaWbcCounts>, CfDnaOriginModel?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S028 / D028 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md R1
// Source: Razavi et al. (2019), Nat Med 25:1928-1937 (matched-WBC cfDNA filtering);
//   https://doi.org/10.1038/s41591-019-0652-7
// Source: the published Razavi 2019 analysis code ndbrown6/MSK-GRAIL-TECHVAL @ 4fa6d77, functions
//   `update_filter` + `label_bio_source`: `blood` = WBC-matched by the joint model, `bloodier` = WBC-matched
//   by the smoothed cfDNA/WBC ratio, `bloodish` = ambiguous, `germline`/`germlineish` = germline;
//   https://github.com/ndbrown6/MSK-GRAIL-TECHVAL
// Source: US 11,961,589 B2 (GRAIL), the joint cfDNA-WBC model and its gdna_params thresholds;
//   https://patents.google.com/patent/US11961589B2/en
// The expected labels, posteriors, smoothed ratios and WBC scores are the ONCO-CHIP-001 R1 oracle produced by
// those original R functions, not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CallCfdnaVariantOriginTests
{
    #region call_cfdna_variant_origin

    // S028 - schema: the count list is required, alt counts may not exceed their depth, and the origin model
    // is selected by one of the documented preset names.
    [Test]
    public void CallCfdnaVariantOrigin_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CallCfdnaVariantOrigin([Counts(250, 5000, 240, 5000)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CallCfdnaVariantOrigin(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CallCfdnaVariantOrigin([Counts(6000, 5000, 0, 5000)]),
                "more cfDNA alt reads than cfDNA depth is impossible");
            Assert.Throws<ArgumentException>(() => OncologyTools.CallCfdnaVariantOrigin([Counts(250, 5000, 6000, 5000)]),
                "more WBC alt reads than WBC depth is impossible");
            Assert.Throws<ArgumentException>(() => OncologyTools.CallCfdnaVariantOrigin(
                [Counts(250, 5000, 240, 5000)], cfDnaOriginModel: "pancreas"),
                "the origin model must be one of the documented presets (breast_prostate, lung)");
        });
    }

    // D028 - ONCO-CHIP-001 R1 (original Razavi 2019 R code, breast/prostate preset k0 = 1.9):
    //   250/5000 cfDNA vs 240/5000 WBC -> WbcMatchedJoint  (posterior 0, ratio 1.04132231404959)
    //   250/5000 cfDNA vs 100/5000 WBC -> WbcMatchedRatio  (posterior 0.979098743076, ratio 2.47058823529412)
    //   250/5000 cfDNA vs   1/5000 WBC -> Somatic          (posterior 1, ratio 84)
    //   900/2000 cfDNA vs 480/1000 WBC -> Germline         (both near 0.5)
    //    50/ 199 cfDNA vs   0/1000 WBC -> LowDepth         (below the 200-read cfDNA depth floor)
    [TestCase(250, 5000, 240, 5000, "WbcMatchedJoint", 0.000000000000, 1.04132231404959, true, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_JointMatch")]
    [TestCase(250, 5000, 100, 5000, "WbcMatchedRatio", 0.979098743076, 2.47058823529412, true, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_RatioMatch")]
    [TestCase(250, 5000, 1, 5000, "Somatic", 1.000000000000, 84.0, false, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_Somatic")]
    [TestCase(900, 2000, 480, 1000, "Germline", 0.000000000000, 0.937552281329457, false, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_Germline")]
    [TestCase(50, 199, 0, 1000, "LowDepth", 1.000000000000, 128.591133004926, false, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_LowDepth")]
    [TestCase(0, 1000, 0, 1000, "Ambiguous", 0.344827586207, 1.0, false, TestName = "CallCfdnaVariantOrigin_Binding_Razavi_Ambiguous")]
    public void CallCfdnaVariantOrigin_Binding_InvokesSuccessfully(
        int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth,
        string origin, double posterior, double smoothedRatio, bool isWbcMatched)
    {
        var call = OncologyTools.CallCfdnaVariantOrigin(
            [Counts(cfDnaAltReads, cfDnaDepth, wbcAltReads, wbcDepth)]).Calls[0];

        Assert.Multiple(() =>
        {
            Assert.That(call.Origin, Is.EqualTo(origin),
                $"ONCO-CHIP-001 R1: Razavi 2019 label_bio_source for cfDNA {cfDnaAltReads}/{cfDnaDepth} " +
                $"vs WBC {wbcAltReads}/{wbcDepth}");
            Assert.That(call.Posterior, Is.EqualTo(posterior).Within(1e-10),
                "ONCO-CHIP-001 R1: joint-model posterior of the original R code (US 11,961,589 B2 model)");
            Assert.That(call.SmoothedRatio, Is.EqualTo(smoothedRatio).Within(1e-12 * smoothedRatio),
                "ONCO-CHIP-001 R1: smoothed cfDNA/WBC allele-fraction ratio of the original R code");
            Assert.That(call.IsWbcMatched, Is.EqualTo(isWbcMatched),
                "ONCO-CHIP-001 R1: only the two WBC-matched labels mark a variant as WBC-derived (Razavi 2019)");
        });
    }

    // D028 / ONCO-CHIP-001 R1: one call per input count row, in input order.
    [Test]
    public void CallCfdnaVariantOrigin_Binding_PreservesOrderAndCount()
    {
        var calls = OncologyTools.CallCfdnaVariantOrigin(
            [Counts(250, 5000, 240, 5000), Counts(250, 5000, 1, 5000)]).Calls;

        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(2), "ONCO-CHIP-001 R1: one call per input row");
            Assert.That(calls.Select(c => c.Origin), Is.EqualTo(new[] { "WbcMatchedJoint", "Somatic" }),
                "ONCO-CHIP-001 R1: the calls keep the input order (Razavi 2019)");
        });
    }

    // The DNMT3A locus of the ONCO-CHIP-001 R1 oracle rows.
    private static CfDnaWbcCountsItem Counts(int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth) =>
        new("2", 25_234_374, "C", "T", "DNMT3A", cfDnaAltReads, cfDnaDepth, wbcAltReads, wbcDepth);

    #endregion
}
