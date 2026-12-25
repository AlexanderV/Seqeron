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

    // Braga, habilitation thesis, Figure 5.6: {[1 A1 5 3], [4 -A2 2]} -> {[1 B1 2 3 4 B2 5]} takes 6 operations.
    [Test]
    public void DcjDistance_CountIndels_ReturnsDcjIndelDistanceAndScenario()
    {
        var g1 = new[] { G("1", "c1", 0), G("a1", "c1", 10), G("5", "c1", 20), G("3", "c1", 30), G("4", "c2", 0), G("a2", "c2", 10, '-'), G("2", "c2", 20) };
        var g2 = new[] { G("1", "d1", 0), G("b1", "d1", 10), G("2", "d1", 20), G("3", "d1", 30), G("4", "d1", 40), G("b2", "d1", 50), G("5", "d1", 60) };
        var map = new[] { "1", "2", "3", "4", "5" }.ToDictionary(x => x);

        var result = AnalysisTools.DcjDistance(g1, g2, map, includeScenario: true, countIndels: true);
        var withoutIndels = AnalysisTools.DcjDistance(g1, g2, map);

        Assert.That(result.Distance, Is.EqualTo(6));
        Assert.That(result.Scenario, Has.Length.EqualTo(6));
        Assert.That(result.Scenario!.Count(o => o.Type is "Deletion" or "Insertion"), Is.EqualTo(3));
        Assert.That(result.Scenario!.Where(o => o.Segment is not null).SelectMany(o => o.Segment!).Select(g => g.GeneId),
            Is.EquivalentTo(new[] { "a1", "a2", "b1", "b2" }));
        Assert.That(withoutIndels.Distance, Is.LessThan(result.Distance));
    }
}
