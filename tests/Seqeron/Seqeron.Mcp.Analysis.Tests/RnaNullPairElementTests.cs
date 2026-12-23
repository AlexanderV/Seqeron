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
