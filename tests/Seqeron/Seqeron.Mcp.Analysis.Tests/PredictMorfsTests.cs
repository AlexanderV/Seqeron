using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_morfs</c> MCP tool.
/// Expected values from DisorderPredictor's own MoRF unit test
/// (DisorderPredictor_MoRF_Tests: P25-L30-P25 -> one MoRF [29,50] score 0.275934;
/// 40xL -> none), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictMorfsTests
{
    [Test]
    public void PredictMorfs_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictMorfs(new string('P', 25) + new string('L', 30) + new string('P', 25)));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMorfs(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMorfs(null!));
    }

    [Test]
    public void PredictMorfs_Binding_InvokesSuccessfully()
    {
        // An ordered L30 dip within a disordered P flank -> one MoRF at [29,50].
        string dip = new string('P', 25) + new string('L', 30) + new string('P', 25);
        var morfs = AnalysisTools.PredictMorfs(dip).Items;
        Assert.Multiple(() =>
        {
            Assert.That(morfs, Has.Length.EqualTo(1));
            Assert.That(morfs[0].Start, Is.EqualTo(29));
            Assert.That(morfs[0].End, Is.EqualTo(50));
            Assert.That(morfs[0].Score, Is.EqualTo(0.275934).Within(1e-6));
        });

        // A fully ordered poly-L has no IDR and therefore no MoRF.
        var none = AnalysisTools.PredictMorfs(new string('L', 40)).Items;
        Assert.That(none, Is.Empty);
    }

    /// <summary>
    /// The wrapper's default band must be the library's sourced 10–70 (Mohan 2006), not the former
    /// unsourced maxLength 25. 25P + 50L + 25P: smoothed TOP-IDP (w = 21) dips below 0.5 over
    /// residues 29–70 (42 aa, hand-derived: ≥ 15 L in the window ⇔ (21 − 0.70176·k)/21 &lt; 0.5);
    /// score = (0.5 − mean) / 0.5 = 0.336693 (independent Python recomputation of the TOP-IDP profile).
    /// </summary>
    [Test]
    public void PredictMorfs_DefaultBand_IsMohan10To70()
    {
        string dip = new string('P', 25) + new string('L', 50) + new string('P', 25);
        var morfs = AnalysisTools.PredictMorfs(dip).Items;
        Assert.Multiple(() =>
        {
            Assert.That(morfs, Has.Length.EqualTo(1));
            Assert.That(morfs[0].Start, Is.EqualTo(29));
            Assert.That(morfs[0].End, Is.EqualTo(70));
            Assert.That(morfs[0].Score, Is.EqualTo(0.33669288132142206).Within(1e-9));
        });
        Assert.That(AnalysisTools.PredictMorfs(dip, maxLength: 41).Items, Is.Empty, "a 42-aa dip exceeds maxLength 41");
    }
}
