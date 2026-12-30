using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_low_complexity_seg</c> MCP tool.
/// Expected values from DisorderPredictor's own SEG unit test
/// (DisorderPredictor_LowComplexity_Tests: 26xQ -> region [0,25] "Q-rich";
/// all-20-AA-twice -> none), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictLowComplexitySegTests
{
    [Test]
    public void PredictLowComplexitySeg_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictLowComplexitySeg(new string('Q', 26)));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictLowComplexitySeg(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictLowComplexitySeg(null!));
    }

    [Test]
    public void PredictLowComplexitySeg_Binding_InvokesSuccessfully()
    {
        // 26xQ -> one low-complexity region (entropy 0) spanning [0,25].
        var polyQ = AnalysisTools.PredictLowComplexitySeg(new string('Q', 26)).Items;
        Assert.Multiple(() =>
        {
            Assert.That(polyQ, Has.Length.EqualTo(1));
            Assert.That(polyQ[0].Start, Is.EqualTo(0));
            Assert.That(polyQ[0].End, Is.EqualTo(25));
            Assert.That(polyQ[0].Complexity, Is.EqualTo(0.0).Within(1e-12));
        });

        // All 20 amino acids twice -> maximal complexity -> no region.
        var complex = AnalysisTools.PredictLowComplexitySeg("ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY").Items;
        Assert.That(complex, Is.Empty);

        // ncbi-seg (`seg -l`): 1-20 and 81-100 (raw contigs trimmed to the two runs).
        var twoRuns = new string('Q', 20) + string.Concat(Enumerable.Repeat("ACDEFGHIKLMNPQRSTVWY", 3)) + new string('A', 20);
        Assert.That(AnalysisTools.PredictLowComplexitySeg(twoRuns).Items.Select(i => (i.Start, i.End)),
            Is.EqualTo(new[] { (0, 19), (80, 99) }));
    }

    // seg options on the 20Q-60 diverse-20A construct (ncbi-seg 0.0.20000620: `seg -l` 1-20 / 81-100;
    // `-m 61` merges the 60-residue high-complexity spacer into one segment 1-100; `-t 0` keeps the raw contigs).
    [Test]
    public void PredictLowComplexitySeg_SegOptions_MatchNcbiSeg()
    {
        var twoRuns = new string('Q', 20) + string.Concat(Enumerable.Repeat("ACDEFGHIKLMNPQRSTVWY", 3)) + new string('A', 20);
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.PredictLowComplexitySeg(twoRuns, minHighComplexityLength: 61).Items.Select(i => (i.Start, i.End)),
                Is.EqualTo(new[] { (0, 99) }));
            Assert.That(AnalysisTools.PredictLowComplexitySeg(twoRuns, maxTrim: 0).Items.Select(i => (i.Start, i.End)),
                Is.EqualTo(new[] { (0, 25), (74, 99) }));
            Assert.That(AnalysisTools.PredictLowComplexitySeg(twoRuns, maxTrim: 100, mergeOverlaps: false).Items.Select(i => (i.Start, i.End)),
                Is.EqualTo(new[] { (0, 19), (80, 99) }));
        });
    }

    [Test]
    public void PredictLowComplexitySeg_SegOptions_InvalidValues_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictLowComplexitySeg("QQQQ", triggerWindow: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictLowComplexitySeg("QQQQ", maxTrim: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictLowComplexitySeg("QQQQ", minHighComplexityLength: -1));
        });
    }

    // Audit R4-A4.3: a NaN / infinite K1 or K2 is an error (SegOptions K1/K2 must be finite numbers).
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    public void PredictLowComplexitySeg_NonFiniteThreshold_Throws(double value)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictLowComplexitySeg(new string('Q', 26), triggerThreshold: value));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictLowComplexitySeg(new string('Q', 26), extensionThreshold: value));
    }
}
