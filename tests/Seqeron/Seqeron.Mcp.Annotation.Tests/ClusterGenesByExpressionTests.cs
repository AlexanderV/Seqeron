using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class ClusterGenesByExpressionTests
{
    // G1 & G3 perfectly correlate; G2 & G4 perfectly correlate (and anti-correlate with G1/G3).
    private static List<GeneProfileInputDto> Profiles() =>
        new()
        {
            new GeneProfileInputDto("G1", new List<double> { 1, 2, 3 }),
            new GeneProfileInputDto("G2", new List<double> { 3, 2, 1 }),
            new GeneProfileInputDto("G3", new List<double> { 2, 4, 6 }),
            new GeneProfileInputDto("G4", new List<double> { 6, 4, 2 }),
        };

    [Test]
    public void ClusterGenesByExpression_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.ClusterGenesByExpression(Profiles(), numClusters: 2));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.ClusterGenesByExpression(null!));
    }

    [Test]
    public void ClusterGenesByExpression_Binding_InvokesSuccessfully()
    {
        // Average linkage with distance 1 - r: G1,G3 and G2,G4 join at distance 0, the two pairs only at distance 2.
        var result = AnnotationTools.ClusterGenesByExpression(Profiles(), numClusters: 2);

        Assert.That(result.Clusters, Has.Count.EqualTo(2));
        var c0 = result.Clusters.Single(c => c.Genes.Contains("G1"));
        var c1 = result.Clusters.Single(c => c.Genes.Contains("G2"));
        Assert.Multiple(() =>
        {
            Assert.That(c0.Genes, Is.EquivalentTo(new[] { "G1", "G3" }));
            Assert.That(c1.Genes, Is.EquivalentTo(new[] { "G2", "G4" }));
        });
    }

    [Test]
    public void ClusterGenesByExpression_EmptyInput_ReturnsEmpty()
    {
        var result = AnnotationTools.ClusterGenesByExpression(new List<GeneProfileInputDto>());
        Assert.That(result.Clusters, Is.Empty);
    }

    [Test]
    public void ClusterGenesByExpression_ThresholdAndGeneSets()
    {
        var one = AnnotationTools.ClusterGenesByExpression(Profiles(), numClusters: 1);
        Assert.That(one.Clusters, Has.Count.EqualTo(1));
        var cut = AnnotationTools.ClusterGenesByExpression(Profiles(), numClusters: 1, correlationThreshold: 0.5,
            functionalGeneSets: [new PathwayInputDto("P", "pathway", ["G1", "G3"])]);
        Assert.That(cut.Clusters, Has.Count.EqualTo(2));
        Assert.That(cut.Clusters.SelectMany(c => c.EnrichedFunctions), Is.Empty, "p = 1/6 is not significant");
    }
}
