using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_coiled_coils</c> MCP tool. Expected values: ncoils 2002 on the GCN4 leucine zipper
/// (P03069 residues 249-281) and on homopolymers, and the seven-register port checked against EMBOSS pepcoil.
/// </summary>
[TestFixture]
public class PredictCoiledCoilsTests
{
    private const string LeucineZipper = "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER";

    [Test]
    public void PredictCoiledCoils_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictCoiledCoils(LeucineZipper));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCoiledCoils(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCoiledCoils(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictCoiledCoils("LAAL", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictCoiledCoils(LeucineZipper, 20));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCoiledCoils(LeucineZipper, matrix: "PSSM"));
    }

    [Test]
    public void PredictCoiledCoils_Binding_InvokesSuccessfully()
    {
        var regions = AnalysisTools.PredictCoiledCoils(LeucineZipper).Items;
        Assert.Multiple(() =>
        {
            Assert.That(regions, Has.Length.EqualTo(1));
            Assert.That(regions[0].Start, Is.EqualTo(1));
            Assert.That(regions[0].End, Is.EqualTo(28));
            Assert.That(regions[0].Score, Is.EqualTo(0.99997751).Within(1e-8));
        });

        Assert.That(AnalysisTools.PredictCoiledCoils(new string('G', 40)).Items, Is.Empty);
    }

    [Test]
    public void PredictCoiledCoils_Options_AreForwarded()
    {
        string polyGlutamate = new('E', 40);
        var mtk = AnalysisTools.PredictCoiledCoils(LeucineZipper, windowSize: 14, matrix: "mtk", weightCorePositions: true).Items;
        var allRegisters = AnalysisTools.PredictCoiledCoils(LeucineZipper, scoreAllRegisters: true).Items;

        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.PredictCoiledCoils(polyGlutamate).Items, Has.Length.EqualTo(1));
            Assert.That(AnalysisTools.PredictCoiledCoils(polyGlutamate, weightCorePositions: true).Items, Is.Empty);
            Assert.That(mtk.Max(r => r.Score), Is.EqualTo(0.99315698).Within(1e-8));
            Assert.That(allRegisters.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 32) }));
        });
    }
}
