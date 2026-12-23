using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class EstimateAncestryUnsupervisedTests
{
    private static IndividualItem Ind(string id, params int[] g) => new(id, g);

    // Two groups fixed for opposite alleles: the maximum is at the ADMIXTURE bounds 1e-5 / 1 - 1e-5.
    private static readonly IndividualItem[] Separated =
    [
        Ind("a", 2, 2, 2, 2, 2, 2), Ind("b", 2, 2, 2, 2, 2, 2), Ind("c", 0, 0, 0, 0, 0, 0), Ind("d", 0, 0, 0, 0, 0, 0)
    ];

    [Test]
    public void EstimateAncestryUnsupervised_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2));
        Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 1),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PopulationTools.EstimateAncestryUnsupervised([], 2), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2, algorithm: "x"),
            NUnit.Framework.Throws.ArgumentException);
    }

    [Test]
    public void EstimateAncestryUnsupervised_Binding_SeparatesTheGroups()
    {
        var result = PopulationTools.EstimateAncestryUnsupervised(Separated, 2, bootstrapReplicates: 10, bootstrapBlockSize: 2);
        string group = result.Items[0].Proportions.MaxBy(p => p.Value).Key;

        Assert.Multiple(() =>
        {
            Assert.That(result.Converged, Is.True);
            Assert.That(result.LogLikelihood, Is.EqualTo(-0.00096).Within(1e-6));
            Assert.That(result.BlockSize, Is.EqualTo(2));
            Assert.That(result.Items.Select(i => i.Proportions[group]),
                Is.EqualTo(new[] { 1 - 1e-5, 1 - 1e-5, 1e-5, 1e-5 }).Within(1e-9));
            Assert.That(result.Populations.Single(p => p.PopulationId == group).AlleleFrequencies,
                Is.All.EqualTo(1 - 1e-5).Within(1e-9));
            Assert.That(result.Items[0].StandardErrors![group], Is.EqualTo(0).Within(1e-9));
        });
    }
}
