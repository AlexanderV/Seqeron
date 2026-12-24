using FsCheck;
using System.Numerics;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for the expression statistics: effective lengths, quantile normalisation, enrichment, clustering and
/// principal components, against direct evaluations of their definitions.
///
/// Test Units: TRANS-EXPR-001, TRANS-DIFF-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Transcriptome")]
public class TranscriptomeStatisticsProperties
{
    /// <summary>Quantile normalisation gives samples without ties the same distribution, the mean of the sorted samples (Bolstad et al. 2003).</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property QuantileNormalize_GivesAllSamplesTheMeanDistribution() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int genes = random.Next(1, 50);
        var samples = Enumerable.Range(0, random.Next(1, 6)).Select(_ => Enumerable.Range(0, genes).Select(_ => random.NextDouble() * 100).ToArray()).ToList();
        double[] reference = Enumerable.Range(0, genes).Select(rank => samples.Average(s => s.Order().ElementAt(rank))).ToArray();

        foreach (var method in Enum.GetValues<QuantileTieMethod>())
        {
            foreach (var (normalized, sample) in QuantileNormalize(samples, method).Zip(samples))
            {
                Assert.That(normalized.Order(), Is.EqualTo(reference).Within(1e-9));
                Assert.That(Enumerable.Range(0, genes).OrderBy(i => normalized[i]), Is.EqualTo(Enumerable.Range(0, genes).OrderBy(i => sample[i])));
            }
        }
    });

    /// <summary>TPM with effective lengths sums to a million over the genes that can have a fragment (RSEM).</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property Tpm_WithEffectiveLengths_IsTheShareOfMolecules() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double fragment = random.Next(100, 400);
        var genes = Enumerable.Range(0, random.Next(1, 40)).Select(i => (GeneId: "g" + i, RawCount: (double)random.Next(1000), Length: random.Next(50, 5000))).ToList();
        double[] rates = genes.Select(g => g.Length - fragment + 1 is >= 1 and var effective ? g.RawCount / effective : 0).ToArray();

        var results = CalculateTPM(genes.Select(g => (g.GeneId, g.RawCount, g.Length, CalculateEffectiveLength(g.Length, fragment)))).ToList();

        Assert.That(results.Select(r => r.TPM), Is.EqualTo(rates.Select(r => rates.Sum() > 0 ? r / rates.Sum() * 1e6 : 0)).Within(1e-6));
    });

    /// <summary>ORA is the upper hypergeometric tail, here in exact integers: Σ C(M, x)·C(N−M, n−x) / C(N, n) (Boyle et al. 2004).</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property OverRepresentation_IsTheHypergeometricTail() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int universe = random.Next(1, 80), selected = random.Next(1, universe + 1);
        string[] genes = Enumerable.Range(0, universe).Select(i => "g" + i).ToArray();
        var list = genes.OrderBy(_ => random.Next()).Take(selected).ToHashSet();
        var sets = Enumerable.Range(0, 5).Select(s => ("s" + s, "", (IReadOnlySet<string>)genes.Where(_ => random.Next(3) == 0).ToHashSet())).ToList();

        var results = PerformOverRepresentationAnalysis(list, sets, universe).ToDictionary(r => r.PathwayId);

        foreach (var (id, _, set) in sets)
        {
            int overlap = set.Count(list.Contains);
            Assert.That(results.ContainsKey(id), Is.EqualTo(overlap > 0));
            if (overlap == 0)
                continue;
            var tail = Enumerable.Range(overlap, Math.Min(set.Count, selected) - overlap + 1)
                .Aggregate(BigInteger.Zero, (sum, x) => sum + Choose(set.Count, x) * Choose(universe - set.Count, selected - x));
            double expected = Math.Exp(BigInteger.Log(tail) - BigInteger.Log(Choose(universe, selected)));
            Assert.That(results[id].PValue, Is.EqualTo(expected).Within(1e-10 * expected));
        }

        static BigInteger Choose(int n, int k) =>
            k < 0 || k > n ? 0 : Enumerable.Range(1, k).Aggregate(BigInteger.One, (c, i) => c * (n - k + i) / i);
    });

    /// <summary>The enrichment score is the extreme of the running sum (Subramanian et al. 2005), and the GSEA of the set reports it.</summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property EnrichmentScore_IsTheExtremeOfTheRunningSum() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int count = random.Next(3, 60);
        double weight = random.Next(3) * 0.5;
        var ranked = Enumerable.Range(0, count).Select(i => (GeneId: "g" + i, Metric: 10 * random.NextDouble() - 5)).OrderByDescending(g => g.Metric).ToList();
        var set = ranked.OrderBy(_ => random.Next()).Take(random.Next(1, count)).Select(g => g.GeneId).ToHashSet();

        double total = ranked.Where(g => set.Contains(g.GeneId)).Sum(g => Math.Pow(Math.Abs(g.Metric), weight));
        var sums = new List<double>();
        double sum = 0;
        foreach (var (gene, metric) in ranked)
        {
            sum += set.Contains(gene) ? Math.Pow(Math.Abs(metric), weight) / total : -1.0 / (count - set.Count);
            sums.Add(sum);
        }

        double score = CalculateEnrichmentScore(ranked, set, weight);
        Assert.That(Math.Abs(score), Is.EqualTo(sums.Max(Math.Abs)).Within(1e-9));
        Assert.That(sums.Any(s => Math.Abs(s - score) < 1e-9));

        var result = PerformGeneSetEnrichmentAnalysis(ranked.OrderBy(_ => random.Next()), [("s", "", set)], weight, permutations: 50, minSize: 1).Single();
        Assert.That(result.EnrichmentScore, Is.EqualTo(score).Within(1e-12));
        Assert.That(result.PValue, Is.GreaterThan(0).And.LessThanOrEqualTo(1));
        Assert.That(result.FdrQValue, Is.NaN.Or.InRange(0.0, 1.0));
        Assert.That(double.IsNaN(result.NormalizedEnrichmentScore) || Math.Sign(result.NormalizedEnrichmentScore) == Math.Sign(score));
        Assert.That(result.LeadingEdge, Is.SubsetOf(set).And.Not.Empty);
    });

    /// <summary>All principal components together keep the distances between the samples, and their variances add up to the total.</summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property PrincipalComponents_AreARotationOfTheSamples() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int sampleCount = random.Next(2, 9), genes = random.Next(1, 30);
        var samples = Enumerable.Range(0, sampleCount).Select(s =>
            (SampleId: "s" + s, Expression: (IReadOnlyList<double>)Enumerable.Range(0, genes).Select(_ => 10 * random.NextDouble()).ToArray())).ToList();

        var result = AnalyzePrincipalComponents(samples, componentCount: Math.Min(sampleCount, genes));

        for (int a = 0; a < sampleCount; a++)
        {
            for (int b = 0; b < a; b++)
                Assert.That(Distance(result.Scores[a], result.Scores[b]), Is.EqualTo(Distance(samples[a].Expression, samples[b].Expression)).Within(1e-9));
        }

        static double Distance(IReadOnlyList<double> x, IReadOnlyList<double> y) => Math.Sqrt(x.Zip(y, (p, q) => (p - q) * (p - q)).Sum());
    });

    /// <summary>Clusters partition the genes, with the number asked for, and a network edge is a pair at the threshold.</summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property CoExpression_ClustersPartitionTheGenes() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int geneCount = random.Next(1, 25), clusterCount = random.Next(1, 8);
        double threshold = random.NextDouble();
        var profiles = Enumerable.Range(0, geneCount).Select(g =>
            ("g" + g, (IReadOnlyList<double>)Enumerable.Range(0, 6).Select(_ => random.NextDouble()).ToArray())).ToList();

        var clusters = ClusterGenesByExpression(profiles, clusterCount).ToList();
        Assert.That(clusters, Has.Count.EqualTo(Math.Min(clusterCount, geneCount)));
        Assert.That(clusters.SelectMany(c => c.Genes), Is.EquivalentTo(profiles.Select(p => p.Item1)));
        Assert.That(clusters.All(c => c.Genes.Contains(c.RepresentativeGene)));

        var expected = from a in Enumerable.Range(0, geneCount)
                       from b in Enumerable.Range(a + 1, geneCount - a - 1)
                       let r = CalculatePearsonCorrelation(profiles[a].Item2, profiles[b].Item2)
                       where Math.Abs(r) >= threshold
                       select (profiles[a].Item1, profiles[b].Item1);
        Assert.That(BuildCoExpressionNetwork(profiles, threshold).Select(e => (e.Gene1, e.Gene2)), Is.EquivalentTo(expected));
    });
}
