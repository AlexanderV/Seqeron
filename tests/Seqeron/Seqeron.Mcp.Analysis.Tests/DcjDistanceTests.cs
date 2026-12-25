using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>dcj_distance</c> MCP tool. Expected values follow Bergeron, Mixtacki &amp; Stoye (2006):
/// d = N - (C + I/2); joining two linear chromosomes is one operation (fusion).
/// </summary>
[TestFixture]
public class DcjDistanceTests
{
    private static GeneInput G(string id, string chromosome, int start, char strand = '+')
        => new(id, chromosome, start, start + 10, strand);

    private static readonly Dictionary<string, string> Map = new() { ["a"] = "A", ["b"] = "B" };

    [Test]
    public void DcjDistance_Schema_ValidatesCorrectly()
    {
        var g1 = new[] { G("a", "c1", 0) };
        var g2 = new[] { G("A", "d1", 0) };

        Assert.DoesNotThrow(() => AnalysisTools.DcjDistance(g1, g2, Map));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DcjDistance(null!, g2, Map));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DcjDistance(g1, Array.Empty<GeneInput>(), Map));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DcjDistance(g1, g2, null!));
    }

    [Test]
    public void DcjDistance_Binding_ReturnsDistanceAndScenario()
    {
        var g1 = new[] { G("a", "c1", 0), G("b", "c2", 0) };
        var g2 = new[] { G("A", "d1", 0), G("B", "d1", 20) };

        var withoutScenario = AnalysisTools.DcjDistance(g1, g2, Map);
        var result = AnalysisTools.DcjDistance(g1, g2, Map, includeScenario: true);

        Assert.That(withoutScenario.Distance, Is.EqualTo(1));
        Assert.That(withoutScenario.Scenario, Is.Null);
        var operation = result.Scenario!.Single();
        Assert.That(operation.Type, Is.EqualTo("Fusion"));
        Assert.That(operation.Joined, Is.EqualTo(new[] { "A_h|B_t" }));
        Assert.That(operation.Genome.Single().Genes.Select(g => g.GeneId + g.Strand), Is.EqualTo(new[] { "A+", "B+" }));
    }

    [Test]
    public void DcjDistance_CircularChromosome_IsCircularization()
    {
        var g1 = new[] { G("a", "c1", 0), G("b", "c1", 20) };
        var g2 = new[] { G("A", "d1", 0), G("B", "d1", 20) };

        var result = AnalysisTools.DcjDistance(g1, g2, Map, ["d1"], includeScenario: true);

        Assert.That(result.Distance, Is.EqualTo(1));
        Assert.That(result.Scenario!.Single().Type, Is.EqualTo("Circularization"));
        Assert.That(result.Scenario!.Single().Genome.Single().IsCircular, Is.True);
    }
}
