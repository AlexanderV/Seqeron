namespace Seqeron.Genomics.Tests.TestData.Transcriptome;

/// <summary>Simulated read counts for the tests of the count model.</summary>
internal static class SyntheticCounts
{
    /// <summary>
    /// Negative binomial counts (genes × samples): log-uniform gene means between 20 and 2000, dispersion 0.05-0.2, sequencing
    /// depths 0.5-2, and a two- to eightfold change between the groups in every fourth gene. No gene lacks reads in a group.
    /// </summary>
    internal static List<(string GeneId, IReadOnlyList<double> Counts)> Genes(Random random, int geneCount, params int[] groups)
    {
        double[] depths = groups.Select(_ => 0.5 * Math.Pow(4, random.NextDouble())).ToArray();
        return Enumerable.Range(0, geneCount).Select(g =>
        {
            double mean = 20 * Math.Pow(100, random.NextDouble()), dispersion = 0.05 + 0.15 * random.NextDouble();
            double[] changes = Enumerable.Range(0, groups.Max() + 1)
                .Select(_ => g % 4 == 0 ? Math.Pow(2, (1 + 2 * random.NextDouble()) * (random.Next(2) * 2 - 1)) : 1).ToArray();
            double[] counts = groups.Select((group, j) =>
                Math.Max(1, NegativeBinomial(random, mean * changes[group] * depths[j], dispersion))).ToArray();
            return ("g" + g, (IReadOnlyList<double>)counts);
        }).ToList();
    }

    /// <summary>The genes as input of the two-group methods: the first <paramref name="first"/> samples are condition 1.</summary>
    internal static List<(string, IReadOnlyList<double>, IReadOnlyList<double>)> TwoGroups(
        this IEnumerable<(string GeneId, IReadOnlyList<double> Counts)> genes, int first) =>
        genes.Select(g => (g.GeneId, (IReadOnlyList<double>)g.Counts.Take(first).ToArray(), (IReadOnlyList<double>)g.Counts.Skip(first).ToArray()))
            .ToList();

    /// <summary>The same matrix as one list per sample.</summary>
    internal static IReadOnlyList<IReadOnlyList<double>> Samples(this IReadOnlyList<(string GeneId, IReadOnlyList<double> Counts)> genes) =>
        Enumerable.Range(0, genes[0].Counts.Count).Select(j => (IReadOnlyList<double>)genes.Select(g => g.Counts[j]).ToArray()).ToList();

    internal static double Normal(Random random) =>
        Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    // Poisson with a gamma distributed mean.
    private static double NegativeBinomial(Random random, double mean, double dispersion) =>
        Poisson(random, mean * dispersion * Gamma(random, 1 / dispersion));

    // Marsaglia and Tsang (2000), for a shape of at least 1.
    private static double Gamma(Random random, double shape)
    {
        double d = shape - 1.0 / 3, c = 1 / Math.Sqrt(9 * d);
        while (true)
        {
            double x = Normal(random), v = Math.Pow(1 + c * x, 3);
            if (v > 0 && Math.Log(1 - random.NextDouble()) < 0.5 * x * x + d - d * v + d * Math.Log(v))
                return d * v;
        }
    }

    private static double Poisson(Random random, double mean)
    {
        if (mean > 50)
            return Math.Max(0, Math.Round(mean + Math.Sqrt(mean) * Normal(random)));
        double product = 1 - random.NextDouble(), limit = Math.Exp(-mean);
        int count = 0;
        while (product > limit)
        {
            product *= 1 - random.NextDouble();
            count++;
        }

        return count;
    }
}
