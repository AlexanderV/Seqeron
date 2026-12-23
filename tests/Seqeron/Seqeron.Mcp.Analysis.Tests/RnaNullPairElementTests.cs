using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

[TestFixture]
public class RnaNullPairElementTests
{
    [Test]
    public void BasePairTools_NullElement_AreArgumentErrors()
    {
        var items = new BasePairItem[] { null! };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnalysisTools.StemEnergy("GGGAAACCC", items));
            Assert.Throws<ArgumentException>(() => AnalysisTools.DetectPseudoknots(items));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PseudoknotOrders(items, 10));
            Assert.Throws<ArgumentException>(() => AnalysisTools.RnaToDotBracket(new BasePairCoord[] { null! }, 10));
        });
    }

    [Test]
    public void GenerateRandomRna_NegativeLength_NamesLength()
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.GenerateRandomRna(-1));
        Assert.That(ex!.ParamName, Is.EqualTo("length"));
    }
}

[TestFixture]
public class RnaExtremeArgumentTests
{
    [Test]
    public void StructureProbability_NotFinite_IsArgumentError()
        => Assert.Throws<ArgumentException>(() => AnalysisTools.RnaStructureProbability(-1000, 0));

    [Test]
    public void WindowedAccessibility_RowsKeepTheRequestedLength_AndAHugeTableIsAnArgumentError()
    {
        var r = AnalysisTools.RnaWindowedAccessibility("GGGAAACCC", int.MaxValue, int.MaxValue, 14);
        Assert.That((r.WindowSize, r.MaxBasePairSpan, r.UnpairedProbabilities[8].Length, r.UnpairedProbabilities[8][13]),
            Is.EqualTo((9, 9, 14, (double?)null)));
        Assert.Throws<ArgumentException>(
            () => AnalysisTools.RnaWindowedAccessibility("GGGAAACCC", int.MaxValue, 40, int.MaxValue));
    }

    [Test]
    public void PseudoknotOrders_NegativePosition_NamesTheStructureLength()
    {
        var pairs = new[] { new BasePairItem(-1, 3, 'G', 'C', "WatsonCrick") };
        var ex = Assert.Throws<ArgumentException>(() => AnalysisTools.PseudoknotOrders(pairs, 9));
        Assert.That(ex!.Message, Does.Contain("[0, 9)"));
    }
}
