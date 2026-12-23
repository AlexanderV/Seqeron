// MCP-ONCO-001 - MCP tool `strand_odds_ratio` (delegates to OncologyAnalyzer.CalculateStrandOddsRatio(int, int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S180 / D180 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md R1
// Source: GATK StrandOddsRatio (Broad Institute) - the symmetrised log of the strand odds ratio of the 2x2
//   table with +1 pseudocounts in every cell; the documentation's worked example is the table
//   [1450, 345, 160, 212] with SOR = 0.592; https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.java
// The expected numbers are the ONCO-ARTIFACT-001 R1 oracle printed by gatk-package-4.6.1.0-local.jar
// (StrandOddsRatio.calculateSOR), not a run of this library.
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
public sealed class StrandOddsRatioTests
{
    #region strand_odds_ratio

    // S180 - schema: all four cells of the strand table are read counts, so none may be negative.
    [Test]
    public void StrandOddsRatio_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.StrandOddsRatio(10, 10, 10, 10));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandOddsRatio(-1, 1, 1, 1));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandOddsRatio(1, -1, 1, 1));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandOddsRatio(1, 1, -1, 1));
            Assert.Catch<ArgumentException>(() => OncologyTools.StrandOddsRatio(1, 1, 1, -1));
        });
    }

    // D180 - ONCO-ARTIFACT-001 R1 (GATK 4.6.1.0 StrandOddsRatio.calculateSOR):
    //   [10,10,10,10]      balanced                      -> 0.6931471805599453 (= ln 2 with the pseudocounts)
    //   [20,0,0,20]        segregated                    -> 6.089050017324094
    //   [1450,345,160,212] GATK documentation example    -> 0.5917460788454016
    //   [500,500,60,2]     one-sided alt support         -> 6.026938935301642
    //   [401,0,0,0]        no alternate read at all      -> 6.1879464992031785E-6
    [TestCase(10, 10, 10, 10, 0.6931471805599453, TestName = "StrandOddsRatio_Binding_Gatk_Balanced")]
    [TestCase(20, 0, 0, 20, 6.089050017324094, TestName = "StrandOddsRatio_Binding_Gatk_Segregated")]
    [TestCase(1450, 345, 160, 212, 0.5917460788454016, TestName = "StrandOddsRatio_Binding_Gatk_DocumentationExample")]
    [TestCase(500, 500, 60, 2, 6.026938935301642, TestName = "StrandOddsRatio_Binding_Gatk_OneSidedAltSupport")]
    [TestCase(401, 0, 0, 0, 6.1879464992031785E-6, TestName = "StrandOddsRatio_Binding_Gatk_NoAlternateRead")]
    public void StrandOddsRatio_Binding_InvokesSuccessfully(int refForward, int refReverse, int altForward, int altReverse, double expected)
    {
        Assert.That(OncologyTools.StrandOddsRatio(refForward, refReverse, altForward, altReverse).Score,
            Is.EqualTo(expected).Within(1e-9),
            $"ONCO-ARTIFACT-001 R1: GATK 4.6.1.0 SOR of [{refForward},{refReverse},{altForward},{altReverse}]");
    }

    #endregion
}
