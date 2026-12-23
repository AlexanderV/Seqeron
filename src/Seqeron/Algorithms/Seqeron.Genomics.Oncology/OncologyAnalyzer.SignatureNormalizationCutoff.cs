namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    /// <summary>Samples per partial sum of the k-means++ potentials (scikit-learn <c>CHUNK_SIZE</c>).</summary>
    private const int KMeansChunkSize = 256;

    /// <summary>
    /// SigProfilerExtractor <c>get_normalization_cutoff</c> (v1.6.1): fits a two-component Gaussian mixture to the sample
    /// totals; while the component means differ by at least 4 SD of the larger component, only that component is kept.
    /// The cutoff is ⌊mean + 2·SD⌋ of the totals left, and at least 100 × channel count. Every fit starts from
    /// <c>RandomState(<paramref name="randomState"/>)</c>, as the reference passes the same integer to each one.
    /// </summary>
    internal static double GaussianMixtureCutoff(double[][] v, int channels, int samples, uint randomState)
    {
        var totals = new double[samples];
        for (int s = 0; s < samples; s++)
        {
            for (int c = 0; c < channels; c++)
            {
                totals[s] += v[c][s];
            }
        }

        while (totals.Length >= 2) // scikit-learn rejects a single sample, which ends the reference's loop
        {
            int[] labels = TwoComponentGaussianMixture(totals, randomState);
            int second = labels.Sum();
            int first = labels.Length - second;
            if (first == 0 || second == 0)
            {
                break;
            }

            // Equal sizes: argmax and argmin both return the first component, so the two means are the same one.
            int largerLabel = second > first ? 1 : 0;
            int smallerLabel = second < first ? 1 : 0;
            double[] larger = totals.Where((_, i) => labels[i] == largerLabel).ToArray();
            double[] smaller = totals.Where((_, i) => labels[i] == smallerLabel).ToArray();
            double separation = Math.Abs(NumPyReductions.Mean(larger) - NumPyReductions.Mean(smaller));
            if (separation < 4.0 * NumPyReductions.StandardDeviation(larger))
            {
                break;
            }

            totals = larger;
        }

        double cutoff = Math.Truncate(NumPyReductions.Mean(totals) + (2.0 * NumPyReductions.StandardDeviation(totals)));
        return Math.Max(cutoff, 100.0 * channels);
    }

    /// <summary>
    /// Component labels of <c>GaussianMixture(n_components=2, random_state=randomState).fit(x).predict(x)</c>
    /// (scikit-learn 1.10.0 defaults: k-means start, reg_covar 1e-6, tolerance 1e-3 on the mean log-likelihood, at most
    /// 100 EM steps) for one-dimensional data. Component numbers, not only the partition, follow scikit-learn.
    /// </summary>
    /// <param name="values">At least two finite values.</param>
    /// <param name="randomState">Seed of the <c>RandomState</c> the k-means++ start draws from.</param>
    internal static int[] TwoComponentGaussianMixture(double[] values, uint randomState)
    {
        const int MaxIterations = 100;
        const double Tolerance = 1e-3;
        int n = values.Length;
        int[] start = TwoMeansLabels(values, NumPyRandom.RandomState(randomState));
        double[][] responsibility = [new double[n], new double[n]];
        for (int i = 0; i < n; i++)
        {
            responsibility[start[i]][i] = 1.0;
        }

        // The start divides the component masses by n, the later M-steps by the sum of the masses.
        var components = new NormalComponent[2];
        for (int g = 0; g < 2; g++)
        {
            (double mass, components[g]) = FitNormalComponent(values, responsibility[g]);
            components[g] = components[g] with { Weight = mass / n };
        }

        var logDensity = new double[n];
        double previousBound = double.NegativeInfinity;
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            for (int i = 0; i < n; i++)
            {
                double log0 = components[0].LogWeightedDensity(values[i]);
                double log1 = components[1].LogWeightedDensity(values[i]);
                logDensity[i] = StatisticsHelper.LogAddExp(log0, log1);
                responsibility[0][i] = Math.Exp(log0 - logDensity[i]);
                responsibility[1][i] = Math.Exp(log1 - logDensity[i]);
            }

            (double mass0, components[0]) = FitNormalComponent(values, responsibility[0]);
            (double mass1, components[1]) = FitNormalComponent(values, responsibility[1]);
            components[0] = components[0] with { Weight = mass0 / (mass0 + mass1) };
            components[1] = components[1] with { Weight = mass1 / (mass0 + mass1) };

            double bound = NumPyReductions.Mean(logDensity);
            if (Math.Abs(bound - previousBound) < Tolerance)
            {
                break;
            }

            previousBound = bound;
        }

        return values.Select(x => components[1].LogWeightedDensity(x) > components[0].LogWeightedDensity(x) ? 1 : 0).ToArray();
    }

    /// <summary>One weighted normal component; <see cref="Precision"/> is 1/SD.</summary>
    private readonly record struct NormalComponent(double Weight, double Mean, double Precision)
    {
        public double LogWeightedDensity(double x)
        {
            double z = (x * Precision) - (Mean * Precision);
            return (-0.5 * (Math.Log(2.0 * Math.PI) + (z * z))) + Math.Log(Precision) + Math.Log(Weight);
        }
    }

    // _estimate_gaussian_parameters for one component; the weight is set by the caller from the returned mass.
    private static (double Mass, NormalComponent Component) FitNormalComponent(double[] values, double[] responsibility)
    {
        const double RegCovar = 1e-6;
        double mass = 0.0;
        double sum = 0.0;
        for (int i = 0; i < values.Length; i++)
        {
            mass += responsibility[i];
            sum += responsibility[i] * values[i];
        }

        mass += 10 * 2.220446049250313e-16; // 10 · machine epsilon keeps an empty component finite
        double mean = sum / mass;
        double squares = 0.0;
        for (int i = 0; i < values.Length; i++)
        {
            double difference = values[i] - mean;
            squares += responsibility[i] * difference * difference;
        }

        double variance = (squares / mass) + RegCovar;
        return (mass, new NormalComponent(0.0, mean, 1.0 / Math.Sqrt(variance)));
    }

    /// <summary>
    /// Labels of <c>KMeans(n_clusters=2, n_init=1, random_state=random).fit(x)</c> (scikit-learn 1.10.0) for
    /// one-dimensional data: k-means++ start, then Lloyd iterations (tolerance 1e-4 × variance, at most 300).
    /// </summary>
    private static int[] TwoMeansLabels(double[] values, NumPyRandom random)
    {
        const int MaxIterations = 300;
        int n = values.Length;
        double grandMean = NumPyReductions.Mean(values);
        double[] x = values.Select(value => value - grandMean).ToArray();
        double tolerance = 1e-4 * NumPyReductions.Mean(x.Select(value => value * value).ToArray());
        double[] centers = KMeansPlusPlusPair(x, random);
        var labels = new int[n];
        int[]? previous = null;
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            AssignToNearest(x, centers, labels);
            double[] updated = UpdateCenters(x, centers, labels);
            double shift0 = Math.Abs(updated[0] - centers[0]);
            double shift1 = Math.Abs(updated[1] - centers[1]);
            centers = updated;
            if (previous is not null && labels.AsSpan().SequenceEqual(previous))
            {
                return labels;
            }

            if ((shift0 * shift0) + (shift1 * shift1) <= tolerance)
            {
                break;
            }

            previous = (int[])labels.Clone();
        }

        // Stopped by the tolerance: the labels are refreshed for the final centers.
        AssignToNearest(x, centers, labels);
        return labels;
    }

    /// <summary>
    /// scikit-learn <c>_kmeans_plusplus</c> for two centers: the first is uniform over the samples; of two candidates
    /// drawn with probability proportional to the squared distance to it, the one with the smaller inertia is taken.
    /// </summary>
    private static double[] KMeansPlusPlusPair(double[] x, NumPyRandom random)
    {
        int n = x.Length;
        var unreached = new double[n];
        Array.Fill(unreached, double.PositiveInfinity);
        double first = x[random.Choice(Enumerable.Repeat(1.0 / n, n).ToArray())];
        (double[] closest, double[] chunkPotentials) = AddCenter(x, first, unreached);

        var cumulative = new double[chunkPotentials.Length];
        double running = 0.0;
        for (int chunk = 0; chunk < cumulative.Length; chunk++)
        {
            running += chunkPotentials[chunk];
            cumulative[chunk] = running;
        }

        double[] targets = [random.NextDouble() * running, random.NextDouble() * running];
        double best = 0.0;
        double bestPotential = double.PositiveInfinity;
        foreach (double target in targets)
        {
            double candidate = x[SampleByPotential(closest, cumulative, target)];
            double potential = NumPyReductions.Sum(AddCenter(x, candidate, closest).ChunkPotentials);
            if (potential < bestPotential)
            {
                bestPotential = potential;
                best = candidate;
            }
        }

        return [first, best];
    }

    // _kmeans_plusplus_trials_dense: squared distances to the nearest center once `center` is added, summed per chunk.
    private static (double[] Closest, double[] ChunkPotentials) AddCenter(double[] x, double center, double[] closest)
    {
        const double RecomputeThreshold = 1e-8; // below it the expanded square has cancelled too many digits
        var updated = new double[x.Length];
        var potentials = new double[(x.Length + KMeansChunkSize - 1) / KMeansChunkSize];
        for (int i = 0; i < x.Length; i++)
        {
            double norms = (x[i] * x[i]) + (center * center);
            double distance = (-2.0 * (center * x[i])) + norms;
            if (distance < RecomputeThreshold * norms)
            {
                distance = (x[i] - center) * (x[i] - center);
            }

            updated[i] = closest[i] < distance ? closest[i] : distance;
            potentials[i / KMeansChunkSize] += updated[i];
        }

        return (updated, potentials);
    }

    // _kmeans_plusplus_sample_candidates: the chunk, then the sample whose cumulative potential reaches the target.
    private static int SampleByPotential(double[] potentials, double[] cumulativeChunks, double target)
    {
        int chunk = 0;
        while (chunk < cumulativeChunks.Length - 1 && cumulativeChunks[chunk] < target)
        {
            chunk++;
        }

        if (chunk > 0)
        {
            target -= cumulativeChunks[chunk - 1];
        }

        int start = chunk * KMeansChunkSize;
        int end = Math.Min(start + KMeansChunkSize, potentials.Length);
        int candidate = start;
        double cumulative = 0.0;
        for (int i = start; i < end; i++)
        {
            if (potentials[i] > 0.0)
            {
                candidate = i;
                cumulative += potentials[i];
                if (cumulative >= target)
                {
                    break;
                }
            }
        }

        return candidate;
    }

    private static void AssignToNearest(double[] x, double[] centers, int[] labels)
    {
        double norm0 = centers[0] * centers[0];
        double norm1 = centers[1] * centers[1];
        for (int i = 0; i < x.Length; i++)
        {
            labels[i] = norm1 + (-2.0 * (x[i] * centers[1])) < norm0 + (-2.0 * (x[i] * centers[0])) ? 1 : 0;
        }
    }

    // Cluster means. An empty cluster takes over the sample farthest from its center (_relocate_empty_clusters_dense);
    // when every sample sits on its center it is placed on the other cluster (_average_centers).
    private static double[] UpdateCenters(double[] x, double[] centers, int[] labels)
    {
        var sums = new double[2];
        var sizes = new double[2];
        for (int i = 0; i < x.Length; i++)
        {
            sums[labels[i]] += x[i];
            sizes[labels[i]] += 1.0;
        }

        int empty = Array.IndexOf(sizes, 0.0);
        if (empty >= 0)
        {
            int occupied = 1 - empty;
            double farthest = x.MaxBy(value => Math.Abs(value - centers[occupied]));
            if (farthest == centers[occupied])
            {
                double shared = sums[occupied] * (1.0 / sizes[occupied]);
                return [shared, shared];
            }

            sums[occupied] -= farthest;
            sums[empty] = farthest;
            sizes[occupied] -= 1.0;
            sizes[empty] = 1.0;
        }

        return [sums[0] * (1.0 / sizes[0]), sums[1] * (1.0 / sizes[1])];
    }
}
