using Seqeron.Genomics.Population;
using P = Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// ADMIXTURE <c>--haploid</c>.
/// Test Unit: POP-ANCESTRY-001
/// Evidence: docs/Evidence/POP-ANCESTRY-001-Evidence.md
/// Source: ADMIXTURE 1.3.0 manual section 2.13 "Haploid data analysis".
/// Reference values: ADMIXTURE 1.3.0 run with --haploid=male:23 -C=1e-10 on the same data (.fam sexes 1/2,
/// chromosomes 1 and 23; the counted allele of the .bed file is the one counted here).
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_AncestryHaploid_Tests
{
    // 8 individuals x 12 SNPs; SNPs 0-5 on chromosome 1, 6-11 on chromosome 23; even individuals are male.
    private static readonly string[] Rows =
    [
        "010110202220", "121020200122", "022122022220", "012012010210",
        "000122200002", "101021001111", "122021222220", "200022101212",
    ];

    private static readonly double[] PanelA = [0.2, 0.58, 0.22, 0.16, 0.86, 0.4, 0.63, 0.21, 0.64, 0.75, 0.88, 0.54];
    private static readonly double[] PanelB = [0.5, 0.12, 0.84, 0.2, 0.6, 0.51, 0.32, 0.73, 0.51, 0.54, 0.26, 0.49];

    private static readonly P.AncestrySex[] Sexes =
        Enumerable.Range(0, 8).Select(i => i % 2 == 0 ? P.AncestrySex.Male : P.AncestrySex.Female).ToArray();

    private static readonly string[] Chromosomes = Enumerable.Range(0, 12).Select(j => j < 6 ? "1" : "23").ToArray();

    private static P.AncestryHaploidy Haploidy(string specification = "male:23") => new(specification, Sexes, Chromosomes);

    private static (string, IReadOnlyList<int>)[] Individuals() => Rows
        .Select((row, i) => ($"i{i}", (IReadOnlyList<int>)row.Select(c => c - '0').ToArray()))
        .ToArray();

    private static (string, IReadOnlyList<double>)[] Panels() => [("A", PanelA), ("B", PanelB)];

    // Equation 2 with one allele (weight 1/2) per haploid genotype.
    private static double LogLikelihood(
        IReadOnlyList<P.AncestryProportion> q, IReadOnlyList<IReadOnlyList<double>> f, string[] ids,
        Func<int, int, bool> haploid)
    {
        double total = 0;
        var individuals = Individuals();
        for (int i = 0; i < individuals.Length; i++)
        {
            for (int j = 0; j < 12; j++)
            {
                double p = 0;
                for (int k = 0; k < ids.Length; k++)
                    p += q[i].Proportions[ids[k]] * f[k][j];
                int g = individuals[i].Item2[j];
                double term = (g > 0 ? g * Math.Log(p) : 0) + (g < 2 ? (2 - g) * Math.Log(1 - p) : 0);
                total += haploid(i, j) ? term / 2 : term;
            }
        }
        return total;
    }

    private static bool Male23(int i, int j) => i % 2 == 0 && j >= 6;

    [Test]
    public void Projection_HaploidMaleX_MatchesAdmixture()
    {
        // Act
        var result = P.EstimateAncestry(Individuals(), Panels(), 1000, tolerance: 1e-10, haploidy: Haploidy()).ToList();
        var diploid = P.EstimateAncestry(Individuals(), Panels(), 1000, tolerance: 1e-10).ToList();

        // Assert: ADMIXTURE .Q (column A) and log-likelihood.
        double[] expected = [0.99999, 0.99999, 0.611018, 0.223701, 0.672104, 0.431553, 0.663622, 0.679739];
        for (int i = 0; i < 8; i++)
            Assert.That(result[i].Proportions["A"], Is.EqualTo(expected[i]).Within(2e-5), $"individual {i}");
        Assert.That(LogLikelihood(result, [PanelA, PanelB], ["A", "B"], Male23), Is.EqualTo(-101.375958).Within(2e-4));

        // Males' estimates move when their X genotypes are one allele; females are diploid either way.
        Assert.That(diploid[2].Proportions["A"], Is.EqualTo(0.573414).Within(2e-5));
        for (int i = 1; i < 8; i += 2)
            Assert.That(result[i].Proportions["A"], Is.EqualTo(diploid[i].Proportions["A"]));
    }

    [Test]
    public void Projection_Em_ReachesTheSameHaploidOptimum()
    {
        var result = P.EstimateAncestry(
            Individuals(), Panels(), 100_000, P.AncestryAlgorithm.FrappeEm, 1e-12, haploidy: Haploidy()).ToList();

        Assert.That(LogLikelihood(result, [PanelA, PanelB], ["A", "B"], Male23), Is.EqualTo(-101.375958).Within(2e-4));
    }

    [Test]
    public void Projection_Penalized_WeightsTheLikelihoodNotThePenalty()
    {
        var result = P.EstimateAncestry(
            Individuals(), Panels(), 1000, tolerance: 1e-10, lambda: 5, haploidy: Haploidy()).ToList();

        // ADMIXTURE -l 5: "Objective function: -146.389964", "Loglikelihood: -106.388447". The penalized
        // objective has several local maxima, so only the objective at our solution is bounded.
        double logLikelihood = LogLikelihood(result, [PanelA, PanelB], ["A", "B"], Male23);
        double penalty = 5 * result.Sum(r => r.Proportions.Values.Sum(q => Math.Log(1 + q / 0.1))) / Math.Log(11);
        Assert.That(logLikelihood - penalty, Is.EqualTo(-146.389964).Within(0.05));
    }

    [Test]
    public void Unsupervised_Haploid_ReachesAdmixtureLikelihood()
    {
        // Act: the best of ten seeds, as for the reference run (ADMIXTURE: -79.301002 in 9 of 10 seeds).
        var best = Enumerable.Range(1, 10)
            .Select(seed => P.EstimateAncestryUnsupervised(Individuals(), 2,
                new P.UnsupervisedAncestryOptions { Seed = seed, Tolerance = 1e-10, Haploidy = Haploidy() }))
            .MaxBy(r => r.LogLikelihood)!;

        // Assert
        Assert.That(best.LogLikelihood, Is.EqualTo(-79.301002).Within(1e-3));
        var f = best.Populations.Select(p => p.AlleleFrequencies).ToArray();
        Assert.That(
            LogLikelihood(best.Individuals, f, ["K1", "K2"], Male23), Is.EqualTo(best.LogLikelihood).Within(1e-6));
    }

    [Test]
    public void Supervised_Haploid_MatchesAdmixture()
    {
        var result = P.EstimateAncestrySupervised(
            Individuals(), ["A", "A", "B", "B", "-", "-", "-", "-"],
            new P.UnsupervisedAncestryOptions { Tolerance = 1e-10, Haploidy = Haploidy() });

        double[] expected = [0.99999, 0.99999, 1e-5, 1e-5, 0.99999, 0.755593, 0.356935, 0.99999];
        for (int i = 0; i < 8; i++)
            Assert.That(result.Individuals[i].Proportions["A"], Is.EqualTo(expected[i]).Within(2e-4), $"individual {i}");
        Assert.That(result.LogLikelihood, Is.EqualTo(-81.014406).Within(1e-4));
    }

    [Test]
    public void CrossValidation_HaploidData_UsesTheSingleAlleleDeviance()
    {
        // All data haploid, K = 1, leave-one-out: the prediction of a held-out allele is the frequency of
        // the others and its residual is the Bernoulli deviance -ln(mu) or -ln(1 - mu).
        int[][] data = [[2, 0, 2], [2, 0, 0], [0, 2, 2], [0, 2, 2], [2, 2, 0]];
        var individuals = data.Select((g, i) => ($"h{i}", (IReadOnlyList<int>)g)).ToArray();
        double expected = 0;
        for (int i = 0; i < 5; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                double mu = (data.Sum(r => r[j] / 2) - data[i][j] / 2) / 4.0;
                mu = Math.Clamp(mu, 1e-5, 1 - 1e-5);
                expected -= Math.Log(data[i][j] == 2 ? mu : 1 - mu);
            }
        }

        var result = P.CrossValidateAncestry(individuals, 1, folds: 15,
            new P.UnsupervisedAncestryOptions { Haploidy = new P.AncestryHaploidy("*") }, iterations: 50);

        Assert.That(result.Error, Is.EqualTo(expected / 15).Within(1e-6));
    }

    [Test]
    public void AllHaploid_SameEstimatesAndStandardErrorsAsHomozygousDiploid_HalfTheLikelihood()
    {
        var data = Enumerable.Range(0, 4)
            .Select(i => ($"h{i}", (IReadOnlyList<int>)Enumerable.Range(0, 12).Select(j => (i * j + j / 3) % 2 * 2).ToArray()))
            .ToArray();
        var bootstrap = new P.AncestryBootstrapOptions { Replicates = 20, BlockSize = 2 };
        var haploidy = new P.AncestryHaploidy("*");

        var haploid = P.EstimateAncestryBootstrap(data, Panels(), bootstrap, haploidy: haploidy);
        var diploid = P.EstimateAncestryBootstrap(data, Panels(), bootstrap);

        for (int i = 0; i < 4; i++)
        {
            Assert.That(haploid.Individuals[i].Proportions["A"],
                Is.EqualTo(diploid.Individuals[i].Proportions["A"]).Within(1e-5));
            Assert.That(haploid.Bootstrap.StandardErrors[i].Proportions["A"],
                Is.EqualTo(diploid.Bootstrap.StandardErrors[i].Proportions["A"]).Within(1e-4));
        }

        var options = new P.UnsupervisedAncestryOptions { MaxIterations = 0, Haploidy = haploidy };
        Assert.That(
            P.EstimateAncestryUnsupervised(data, 2, options).LogLikelihood,
            Is.EqualTo(P.EstimateAncestryUnsupervised(data, 2, options with { Haploidy = null }).LogLikelihood / 2)
                .Within(1e-9));
    }

    [TestCase("*")]
    [TestCase("*:*")]
    [TestCase("*:1,23")]
    public void WildcardSex_CoversUnknownSex(string specification)
    {
        // Manual: --haploid="*" means all data is haploid; a heterozygote is then an error whatever the sex.
        var haploidy = new P.AncestryHaploidy(specification, SnpChromosomes: Chromosomes);

        Assert.That(
            () => P.EstimateAncestry(Individuals(), Panels(), haploidy: haploidy),
            NUnit.Framework.Throws.ArgumentException.With.Message.Contains("heterozygous"));
    }

    [Test]
    public void SpecificationThatMatchesNothing_IsDiploid()
    {
        var expected = P.EstimateAncestry(Individuals(), Panels()).Select(r => r.Proportions["A"]).ToArray();

        foreach (var haploidy in new[]
                 {
                     Haploidy("male:24"),
                     Haploidy("female:*") with { Sexes = Enumerable.Repeat(P.AncestrySex.Unknown, 8).ToArray() },
                 })
        {
            var actual = P.EstimateAncestry(Individuals(), Panels(), haploidy: haploidy).Select(r => r.Proportions["A"]);
            Assert.That(actual, Is.EqualTo(expected), haploidy.Specification);
        }
    }

    [TestCase("")]
    [TestCase("male")]
    [TestCase("male:")]
    [TestCase("m:23")]
    [TestCase("Male:23")]
    [TestCase("**")]
    [TestCase("male:23;female:1")]
    [TestCase("male:1:female:23")]
    [TestCase("female:23")] // female X genotypes are heterozygous
    public void InvalidSpecification_Throws(string specification)
    {
        Assert.That(
            () => P.EstimateAncestry(Individuals(), Panels(), haploidy: Haploidy(specification)),
            NUnit.Framework.Throws.ArgumentException);
    }

    [Test]
    public void MissingSexesOrChromosomes_Throw()
    {
        P.AncestryHaploidy[] incomplete =
        [
            new("male:23", SnpChromosomes: Chromosomes),
            new("male:23", Sexes),
            new("male:23", Sexes.Take(7).ToArray(), Chromosomes),
            new("male:23", Sexes, Chromosomes.Take(11).ToArray()),
        ];

        foreach (var haploidy in incomplete)
        {
            Assert.That(
                () => P.EstimateAncestryUnsupervised(Individuals(), 2,
                    new P.UnsupervisedAncestryOptions { Haploidy = haploidy }),
                NUnit.Framework.Throws.ArgumentException);
        }
    }
}
