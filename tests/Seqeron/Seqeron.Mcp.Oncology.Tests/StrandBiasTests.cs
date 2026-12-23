// MCP-ONCO-001 - MCP tool `strand_bias` (delegates to OncologyAnalyzer.CalculateStrandBias(int, int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S179 / D179 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md M8 / M9 / R1
// Source: GATK FisherStrand / StrandBiasTest (Broad Institute) - FS = -10 * log10(two-sided Fisher exact p) on
//   the 2x2 table [ref forward, ref reverse, alt forward, alt reverse]; contingency tables of more than 400
//   reads are normalised to about 200 before the test; https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java
// The expected numbers are the ONCO-ARTIFACT-001 R1 oracle printed by gatk-package-4.6.1.0-local.jar
// (FisherStrand.pValueForContingencyTable), not a run of this library.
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
public sealed class StrandBiasTests
{
    #region strand_bias

    // S179 - schema: all four cells of the strand table are read counts, so none may be negative.
    [Test]
    public void StrandBias_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.StrandBias(10, 10, 10, 10));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandBias(-1, 10, 10, 10));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandBias(10, -1, 10, 10));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandBias(10, 10, -1, 10));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandBias(10, 10, 10, -1));
        });
    }

    // D179 - ONCO-ARTIFACT-001 M8 / M9 / R1 (GATK 4.6.1.0 oracle):
    //   [10,10,10,10]       balanced      -> two-sided Fisher p = 1   -> FS = 0
    //   [20,0,0,20]         segregated    -> FS = 108.38365838736459
    //   [15,5,5,15]         partial       -> FS = 24.148182890180962
    //   [1450,345,160,212]  the worked example of the GATK StrandOddsRatio documentation -> FS = 48.62830275514996
    [TestCase(10, 10, 10, 10, 0.0, TestName = "StrandBias_Binding_Gatk_Balanced")]
    [TestCase(20, 0, 0, 20, 108.38365838736459, TestName = "StrandBias_Binding_Gatk_Segregated")]
    [TestCase(15, 5, 5, 15, 24.148182890180962, TestName = "StrandBias_Binding_Gatk_PartiallyBiased")]
    [TestCase(1450, 345, 160, 212, 48.62830275514996, TestName = "StrandBias_Binding_Gatk_DocumentationExample")]
    [TestCase(3000, 3100, 200, 20, 15.382959861543439, TestName = "StrandBias_Binding_Gatk_NormalisedLargeTable")]
    public void StrandBias_Binding_InvokesSuccessfully(int refForward, int refReverse, int altForward, int altReverse, double expected)
    {
        Assert.That(OncologyTools.StrandBias(refForward, refReverse, altForward, altReverse).Score,
            Is.EqualTo(expected).Within(1e-8),
            $"ONCO-ARTIFACT-001 R1: GATK 4.6.1.0 FisherStrand FS of [{refForward},{refReverse},{altForward},{altReverse}]");
    }

    // D179 / ONCO-ARTIFACT-001 documented corner case: a table with no reads carries no evidence of strand
    // bias, so the two-sided Fisher p is 1 and FS is 0 (GATK).
    [Test]
    public void StrandBias_Binding_EmptyTableHasNoBias()
    {
        Assert.That(OncologyTools.StrandBias(0, 0, 0, 0).Score, Is.EqualTo(0.0).Within(1e-9),
            "ONCO-ARTIFACT-001: an all-zero strand table gives Fisher p = 1 => FS = 0 (GATK FisherStrand)");
    }

    #endregion
}
