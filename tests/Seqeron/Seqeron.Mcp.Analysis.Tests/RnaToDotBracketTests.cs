using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>rna_to_dot_bracket</c> MCP tool. Expected values: ViennaRNA 2.7.2 <c>RNA.db_from_ptable</c>
/// on the pair table of pairs (0,4),(1,3),(2,5) -> "(([))]".
/// </summary>
[TestFixture]
public class RnaToDotBracketTests
{
    private static BasePairCoord P(int a, int b) => new(a, b);

    [Test]
    public void RnaToDotBracket_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.RnaToDotBracket(Array.Empty<BasePairCoord>(), 0));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaToDotBracket(new[] { P(2, 2) }, 5));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaToDotBracket(new[] { P(0, 5) }, 5));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaToDotBracket(new[] { P(0, 5), P(5, 8) }, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaToDotBracket(Array.Empty<BasePairCoord>(), -1));
    }

    [Test]
    public void RnaToDotBracket_Binding_MatchesViennaRna()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.RnaToDotBracket(new[] { P(0, 4), P(1, 3), P(2, 5) }, 6).DotBracket, Is.EqualTo("(([))]"));
            Assert.That(AnalysisTools.RnaToDotBracket(new[] { P(3, 0), P(2, 1) }, 5).DotBracket, Is.EqualTo("(())."));
            Assert.That(AnalysisTools.RnaToDotBracket(Array.Empty<BasePairCoord>(), 4).DotBracket, Is.EqualTo("...."));
        });
    }

    [Test]
    public void RnaToDotBracket_RoundTripsWithParseDotBracket()
    {
        var pairs = AnalysisTools.ParseDotBracket("((..[[..))..]]").Pairs;
        Assert.That(AnalysisTools.RnaToDotBracket(pairs, 14).DotBracket, Is.EqualTo("((..[[..))..]]"));
    }
}
