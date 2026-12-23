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
        Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 0),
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

    // ADMIXTURE --supervised: references keep 100% of their population (1 - 1e-5 in the .Q file).
    [Test]
    public void EstimateAncestryUnsupervised_SupervisedPenaltyAndCrossValidation()
    {
        var result = PopulationTools.EstimateAncestryUnsupervised(Separated, 2,
            populationLabels: ["north", "-", "south", null], crossValidationFolds: 3);
        var ml = PopulationTools.EstimateAncestryUnsupervised(Separated, 2, populationLabels: ["north", "-", "south", null]);
        var penalized = PopulationTools.EstimateAncestryUnsupervised(Separated, 2,
            populationLabels: ["north", "-", "south", null], lambda: 1);

        Assert.Multiple(() =>
        {
            Assert.That(result.Populations.Select(p => p.PopulationId), Is.EqualTo(new[] { "north", "south" }));
            Assert.That(result.Items[1].Proportions["north"], Is.EqualTo(1 - 1e-5).Within(1e-9));
            Assert.That(result.Items[3].Proportions["south"], Is.EqualTo(1 - 1e-5).Within(1e-9));
            Assert.That(result.CrossValidationFoldErrors, Has.Count.EqualTo(3));
            Assert.That(result.CrossValidationError, Is.GreaterThan(0));
            Assert.That(ml.CrossValidationError, Is.Null);
            Assert.That(ml.Objective, Is.EqualTo(ml.LogLikelihood));
            Assert.That(penalized.Objective, Is.LessThan(penalized.LogLikelihood));
        });
    }

    [Test]
    public void EstimateAncestryUnsupervised_CostLimitsAndLabelCount_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 101),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("limited to 100"));
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2, maxIterations: 100_001),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2, secantConditions: 21),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2, bootstrapReplicates: 10_001),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 2, crossValidationFolds: 101),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(
                    Separated, 2, crossValidationFolds: 2, crossValidationIterations: 1001),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestryUnsupervised(Separated, 3, populationLabels: ["a", "a", "b", "b"]),
                NUnit.Framework.Throws.ArgumentException);
        });
    }

    [Test]
    public void EstimateAncestryUnsupervised_Haploid_HalvesTheLogLikelihood()
    {
        var diploid = PopulationTools.EstimateAncestryUnsupervised(Separated, 2);
        // Chromosomes are taken from snpPositions when snpChromosomes is not given.
        var haploid = PopulationTools.EstimateAncestryUnsupervised(Separated, 2, haploid: "*:1",
            snpPositions: Enumerable.Range(0, 6).Select(j => new SnpPositionItem("1", j + 1)).ToArray());

        Assert.That(haploid.LogLikelihood, Is.EqualTo(diploid.LogLikelihood / 2).Within(1e-9));
    }
}
