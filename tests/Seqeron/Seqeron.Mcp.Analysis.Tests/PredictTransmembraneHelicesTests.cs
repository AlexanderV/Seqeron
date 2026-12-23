using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_transmembrane_helices</c> MCP tool.
/// Expected values from ProteinMotifFinder's own unit test
/// (ProteinMotifFinder_PredictTransmembraneHelices_Tests, D10-L20-D10 -> segment 5..34,
/// peak KD(L)=3.8), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictTransmembraneHelicesTests
{
    [Test]
    public void PredictTransmembraneHelices_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictTransmembraneHelices("LLLLLLLLLLLLLLLLLLLL"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictTransmembraneHelices("LLLL", 0));
    }

    [Test]
    public void PredictTransmembraneHelices_Binding_InvokesSuccessfully()
    {
        // D10 - L20 - D10, window 19, threshold 1.6 -> one segment 5..34, peak 3.8.
        string sequence = new string('D', 10) + new string('L', 20) + new string('D', 10);
        var segments = AnalysisTools.PredictTransmembraneHelices(sequence).Items;
        Assert.Multiple(() =>
        {
            Assert.That(segments, Has.Length.EqualTo(1));
            Assert.That(segments[0].Start, Is.EqualTo(5));
            Assert.That(segments[0].End, Is.EqualTo(34));
            Assert.That(segments[0].Score, Is.EqualTo(3.8).Within(1e-10));
        });
    }

    // Maltose-binding protein signal peptide with its first 40 mature residues; toppred 1.10 on this sequence prints
    // segment 8-28 (1.629), DARGLYS -4, N-out, loops 1-7 (3 K+R, EXT) and 29-67 (7 K+R, CYT), DNCHARGE 3.
    [Test]
    public void PredictTransmembraneHelices_TopPred_ReturnsRankedTopologies()
    {
        const string sequence = "MKIKTGARILALSALTTMMFSASALAKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPD";

        var result = AnalysisTools.PredictTransmembraneHelices(sequence, method: "toppred");

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (7, 27) }));
            Assert.That(result.Items[0].Score, Is.EqualTo(1.629).Within(0.00051));
            Assert.That(result.Topologies, Has.Length.EqualTo(1));
            Assert.That(result.Topologies![0].ChargeBias, Is.EqualTo(-4));
            Assert.That(result.Topologies[0].NTerminus, Is.EqualTo("Extracytoplasmic"));
            Assert.That(result.Topologies[0].NTerminalChargeDifference, Is.EqualTo(3));
            Assert.That(result.Topologies[0].Loops.Select(l => (l.Start, l.End, l.LysArgCount, l.Side)),
                Is.EqualTo(new[] { (0, 6, 3, "Extracytoplasmic"), (28, 66, 7, "Cytoplasmic") }));
        });
    }

    [Test]
    public void PredictTransmembraneHelices_Method_IsValidated()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices("LLLLL", method: "tmhmm"));
        Assert.That(AnalysisTools.PredictTransmembraneHelices("LLLLL").Topologies, Is.Null);
    }
}
