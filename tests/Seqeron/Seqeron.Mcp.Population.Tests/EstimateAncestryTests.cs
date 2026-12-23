using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class EstimateAncestryTests
{
    private static IndividualItem Ind(string id, params int[] g) => new(id, g);
    private static RefPopItem Ref(string id, params double[] f) => new(id, f);

    [Test]
    public void EstimateAncestry_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.EstimateAncestry(
            new[] { Ind("IND1", 2, 0) },
            new[] { Ref("A", 0.8, 0.2), Ref("B", 0.2, 0.8) },
            maxIterations: 1));

        // Empty individuals or empty reference panels → empty result (not an error).
        Assert.DoesNotThrow(() => PopulationTools.EstimateAncestry(
            Array.Empty<IndividualItem>(),
            new[] { Ref("A", 0.8), Ref("B", 0.2) }));
        Assert.DoesNotThrow(() => PopulationTools.EstimateAncestry(
            new[] { Ind("IND1", 2, 0) },
            Array.Empty<RefPopItem>()));
    }

    [Test]
    public void EstimateAncestry_Binding_InvokesSuccessfully()
    {
        // One EM iteration on symmetric panel f_A=(0.8,0.2), f_B=(0.2,0.8), g=(2,0).
        // Eq. 4 (Alexander et al. 2009): q_A = 0.8, q_B = 0.2.
        var oneIter = PopulationTools.EstimateAncestry(
            new[] { Ind("IND1", 2, 0) },
            new[] { Ref("A", 0.8, 0.2), Ref("B", 0.2, 0.8) },
            maxIterations: 1,
            algorithm: "em");

        Assert.Multiple(() =>
        {
            Assert.That(oneIter.Items, Has.Count.EqualTo(1));
            var p = oneIter.Items[0];
            Assert.That(p.IndividualId, Is.EqualTo("IND1"));
            Assert.That(p.Proportions["A"], Is.EqualTo(0.8).Within(1e-10));
            Assert.That(p.Proportions["B"], Is.EqualTo(0.2).Within(1e-10));
        });

        // Converged: diagnostic individual driven to its source population (q_A → 1).
        var converged = PopulationTools.EstimateAncestry(
            new[] { Ind("IND1", 2, 0) },
            new[] { Ref("A", 0.8, 0.2), Ref("B", 0.2, 0.8) },
            maxIterations: 1000);

        Assert.Multiple(() =>
        {
            Assert.That(converged.Items[0].Proportions["A"], Is.EqualTo(1.0).Within(1e-3));
            Assert.That(converged.Items[0].Proportions["B"], Is.EqualTo(0.0).Within(1e-3));
        });
    }

    [Test]
    public void EstimateAncestry_InvalidInput_Throws()
    {
        var panel = new[] { Ref("A", 0.8), Ref("B", 0.2) };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => PopulationTools.EstimateAncestry(
                new[] { Ind("IND1", -1) }, panel));
            Assert.Throws<ArgumentException>(() => PopulationTools.EstimateAncestry(
                new[] { Ind("IND1", 2) }, panel, algorithm: "newton"));
        });
    }

    [Test]
    public void EstimateAncestry_Binding_EdgeCases()
    {
        Assert.Multiple(() =>
        {
            // Mismatched genotype length → that individual is skipped.
            var mixed = PopulationTools.EstimateAncestry(
                new[] { Ind("SHORT", 2), Ind("OK", 2, 0) },
                new[] { Ref("A", 0.8, 0.2), Ref("B", 0.2, 0.8) },
                maxIterations: 1);
            Assert.That(mixed.Items, Has.Count.EqualTo(1));
            Assert.That(mixed.Items[0].IndividualId, Is.EqualTo("OK"));

            // Zero iterations → uniform prior 1/K.
            var zero = PopulationTools.EstimateAncestry(
                new[] { Ind("IND1", 2, 0) },
                new[] { Ref("A", 0.8, 0.2), Ref("B", 0.2, 0.8) },
                maxIterations: 0);
            Assert.That(zero.Items[0].Proportions["A"], Is.EqualTo(0.5).Within(1e-10));
            Assert.That(zero.Items[0].Proportions["B"], Is.EqualTo(0.5).Within(1e-10));
        });
    }

    [Test]
    public void EstimateAncestry_Bootstrap_ReportsStandardErrorsAndBlockSize()
    {
        var individuals = new[] { Ind("IND1", 1, 2, 0, 1, 1, 1) };
        var panels = new[] { Ref("A", 0.9, 0.8, 0.1, 0.2, 0.5, 0.5), Ref("B", 0.1, 0.2, 0.9, 0.8, 0.5, 0.5) };

        var plain = PopulationTools.EstimateAncestry(individuals, panels);
        var result = PopulationTools.EstimateAncestry(individuals, panels, bootstrapReplicates: 100, bootstrapBlockSize: 2);

        Assert.Multiple(() =>
        {
            Assert.That(plain.Items[0].StandardErrors, Is.Null);
            Assert.That(plain.BlockSize, Is.Null);
            Assert.That(result.BlockSize, Is.EqualTo(2));
            Assert.That(result.Items[0].Proportions["A"], Is.EqualTo(plain.Items[0].Proportions["A"]));
            Assert.That(result.Items[0].StandardErrors!["A"], Is.EqualTo(0.13758211488253502).Within(1e-9));
            Assert.That(result.Items[0].Bias!["A"], Is.EqualTo(0.012309775179001226).Within(1e-9));
            Assert.That(() => PopulationTools.EstimateAncestry(individuals, panels, algorithm: "em", bootstrapReplicates: 10,
                bootstrapBlockSize: 2), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationTools.EstimateAncestry(individuals, panels, bootstrapReplicates: 10),
                NUnit.Framework.Throws.ArgumentException);
        });
    }

    // ADMIXTURE --haploid="male:23": a male X genotype is one allele, so individual M weighs SNP 2 by 1/2.
    [Test]
    public void EstimateAncestry_Haploid_HalvesTheHemizygousTerm()
    {
        var panels = new[] { Ref("A", 0.8, 0.8), Ref("B", 0.2, 0.2) };
        var individuals = new[] { Ind("M", 1, 2) };

        var result = PopulationTools.EstimateAncestry(individuals, panels, maxIterations: 1, algorithm: "em",
            haploid: "male:23", sexes: [1], snpChromosomes: ["1", "23"]);

        // EM from q = 0.5: the diploid SNP gives 0.8 + 0.2 = 1 allele for A, the haploid one 0.8; 3 alleles.
        Assert.That(result.Items[0].Proportions["A"], Is.EqualTo(1.8 / 3).Within(1e-12));
        Assert.That(() => PopulationTools.EstimateAncestry(individuals, panels, haploid: "*"),
            NUnit.Framework.Throws.ArgumentException);
    }
}
