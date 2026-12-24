namespace Seqeron.Genomics.Infrastructure;

/// <summary>Result of <see cref="KMeansClustering.Fit"/>: the cluster centers (in the original coordinates), the label of every sample, the inertia and the number of Lloyd iterations of the best start.</summary>
public sealed record KMeansResult(double[][] Centers, int[] Labels, double Inertia, int Iterations);

/// <summary>
/// scikit-learn <c>KMeans(n_clusters, init="k-means++", n_init, max_iter=300, tol=1e-4, algorithm="lloyd").fit(X)</c> for dense
/// float64 data with unit sample weights (<c>sklearn/cluster/_kmeans.py</c>, <c>_k_means_common.pyx</c>, <c>_k_means_lloyd.pyx</c>,
/// scikit-learn 1.10.0). The data are centred on their column means, the starts are drawn by greedy k-means++
/// (<c>2 + int(ln k)</c> candidates per center, the first center uniformly, potentials summed per chunk of 256 samples), each start is
/// refined by Lloyd iterations until the labels repeat or the squared center shift is within <c>tol × mean(‖x‖²) / n_features</c>, and the start
/// with the smallest inertia that is a different clustering is kept. Random numbers come from the caller's <see cref="NumPyRandom"/>
/// (a legacy <c>RandomState</c> in hmmlearn), so the stream is shared with the caller exactly as one <c>RandomState</c> object is in Python.
/// Sums run in sample order (one thread); scikit-learn adds thread-local partial sums, which can differ in the last bits.
/// </summary>
public static class KMeansClustering
{
    private const int ChunkSize = 256; // _k_means_common.CHUNK_SIZE
    private const double RecomputeThreshold = 1e-8; // float64 threshold of _recompute_threshold

    /// <summary>Clusters <paramref name="x"/> (rows are samples).</summary>
    /// <exception cref="ArgumentException">Fewer samples than clusters, ragged rows or a non-positive cluster count.</exception>
    public static KMeansResult Fit(double[][] x, int clusters, NumPyRandom random, int starts = 1, int maxIterations = 300, double tolerance = 1e-4)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(random);
        int n = x.Length;
        if (clusters < 1 || n < clusters || starts < 1)
        {
            throw new ArgumentException($"n_samples={n} should be >= n_clusters={clusters}.", nameof(x));
        }

        int d = x[0].Length;
        var mean = new double[d];
        foreach (double[] row in x)
        {
            if (row.Length != d)
            {
                throw new ArgumentException("All samples need the same number of features.", nameof(x));
            }

            for (int k = 0; k < d; k++)
            {
                mean[k] += row[k];
            }
        }

        for (int k = 0; k < d; k++)
        {
            mean[k] /= n;
        }

        double[][] data = new double[n][];
        var squaredNorms = new double[n];
        for (int i = 0; i < n; i++)
        {
            data[i] = new double[d];
            double norm = 0.0;
            for (int k = 0; k < d; k++)
            {
                data[i][k] = x[i][k] - mean[k];
                norm += data[i][k] * data[i][k];
            }

            squaredNorms[i] = norm;
        }

        double scaledTolerance = tolerance * NumPyReductions.Mean(squaredNorms) / d;
        double bestInertia = double.NaN;
        int[]? bestLabels = null;
        double[][]? bestCenters = null;
        int bestIterations = 0;
        for (int start = 0; start < starts; start++)
        {
            double[][] initial = PlusPlus(data, squaredNorms, clusters, random);
            (int[] labels, double inertia, double[][] centers, int iterations) = Lloyd(data, initial, maxIterations, scaledTolerance);
            if (bestLabels is null || (inertia < bestInertia && !SameClustering(labels, bestLabels, clusters)))
            {
                bestLabels = labels;
                bestInertia = inertia;
                bestCenters = centers;
                bestIterations = iterations;
            }
        }

        foreach (double[] center in bestCenters!)
        {
            for (int k = 0; k < d; k++)
            {
                center[k] += mean[k];
            }
        }

        return new KMeansResult(bestCenters, bestLabels!, bestInertia, bestIterations);
    }

    // _kmeans_plusplus with sample_weight = 1.
    private static double[][] PlusPlus(double[][] data, double[] squaredNorms, int clusters, NumPyRandom random)
    {
        int n = data.Length;
        int chunks = (n + ChunkSize - 1) / ChunkSize;
        int trials = 2 + (int)Math.Log(clusters);
        var probabilities = new double[n];
        Array.Fill(probabilities, 1.0 / n);
        int first = random.Choice(probabilities);

        var closest = new double[n];
        Array.Fill(closest, double.PositiveInfinity);
        (double[] bestDistances, double[] bestPotentials) = Evaluate(data, squaredNorms, [first], closest, chunks)[0];
        var chosen = new int[clusters];
        chosen[0] = first;
        for (int c = 1; c < clusters; c++)
        {
            var candidates = SampleCandidates(random, bestPotentials, bestDistances, trials);
            var evaluated = Evaluate(data, squaredNorms, candidates, bestDistances, chunks);
            int best = 0;
            double bestTotal = NumPyReductions.Sum(evaluated[0].Potentials);
            for (int t = 1; t < trials; t++)
            {
                double total = NumPyReductions.Sum(evaluated[t].Potentials);
                if (total < bestTotal)
                {
                    bestTotal = total;
                    best = t;
                }
            }

            chosen[c] = candidates[best];
            (bestDistances, bestPotentials) = evaluated[best];
        }

        var centers = new double[clusters][];
        for (int c = 0; c < clusters; c++)
        {
            centers[c] = (double[])data[chosen[c]].Clone();
        }

        return centers;
    }

    // _kmeans_plusplus_trials_dense: the distances to the nearest center once each candidate is added, and their chunk sums.
    private static (double[] Distances, double[] Potentials)[] Evaluate(double[][] data, double[] squaredNorms, IReadOnlyList<int> candidates, double[] closest, int chunks)
    {
        int n = data.Length;
        int d = data[0].Length;
        var result = new (double[], double[])[candidates.Count];
        for (int t = 0; t < candidates.Count; t++)
        {
            double[] candidate = data[candidates[t]];
            double candidateNorm = squaredNorms[candidates[t]];
            var distances = new double[n];
            var potentials = new double[chunks];
            for (int i = 0; i < n; i++)
            {
                double dot = 0.0;
                for (int k = 0; k < d; k++)
                {
                    dot += candidate[k] * data[i][k];
                }

                double norms = squaredNorms[i] + candidateNorm;
                double distance = (-2.0 * dot) + norms;
                if (distance < RecomputeThreshold * norms)
                {
                    distance = SquaredDistance(data[i], candidate);
                }

                if (closest[i] < distance)
                {
                    distance = closest[i];
                }

                distances[i] = distance;
                potentials[i / ChunkSize] += distance;
            }

            result[t] = (distances, potentials);
        }

        return result;
    }

    // _kmeans_plusplus_sample_candidates: a chunk by its cumulative potential, then a sample inside the chunk.
    private static int[] SampleCandidates(NumPyRandom random, double[] chunkPotentials, double[] distances, int trials)
    {
        int chunks = chunkPotentials.Length;
        var cumulative = new double[chunks];
        double running = 0.0;
        for (int c = 0; c < chunks; c++)
        {
            running += chunkPotentials[c];
            cumulative[c] = running;
        }

        var targets = new double[trials];
        for (int t = 0; t < trials; t++)
        {
            targets[t] = random.NextDouble() * cumulative[chunks - 1];
        }

        var candidates = new int[trials];
        for (int t = 0; t < trials; t++)
        {
            double target = targets[t];
            int lo = 0;
            int hi = chunks - 1;
            while (lo < hi)
            {
                int mid = (lo + hi) / 2;
                if (cumulative[mid] < target)
                {
                    lo = mid + 1;
                }
                else
                {
                    hi = mid;
                }
            }

            if (lo > 0)
            {
                target -= cumulative[lo - 1];
            }

            int begin = lo * ChunkSize;
            int end = Math.Min(begin + ChunkSize, distances.Length);
            int candidate = begin;
            double sum = 0.0;
            for (int i = begin; i < end; i++)
            {
                double potential = distances[i];
                if (potential > 0.0)
                {
                    candidate = i;
                    sum += potential;
                    if (sum >= target)
                    {
                        break;
                    }
                }
            }

            candidates[t] = candidate;
        }

        return candidates;
    }

    // _kmeans_single_lloyd
    private static (int[] Labels, double Inertia, double[][] Centers, int Iterations) Lloyd(double[][] data, double[][] initial, int maxIterations, double tolerance)
    {
        int n = data.Length;
        int k = initial.Length;
        double[][] centers = initial;
        var labels = new int[n];
        var previous = new int[n];
        Array.Fill(previous, -1);
        bool strict = false;
        int iteration = 0;
        while (iteration < maxIterations)
        {
            iteration++;
            (double[][] updated, double[] weights) = AssignAndUpdate(data, centers, labels);
            RelocateEmptyClusters(data, centers, updated, weights, labels);
            AverageCenters(updated, weights);
            var shift = new double[k];
            double shiftTotal = 0.0;
            for (int j = 0; j < k; j++)
            {
                shift[j] = Math.Sqrt(SquaredDistance(updated[j], centers[j]));
                shiftTotal += shift[j] * shift[j];
            }

            centers = updated;
            if (labels.AsSpan().SequenceEqual(previous))
            {
                strict = true;
                break;
            }

            if (shiftTotal <= tolerance)
            {
                break;
            }

            Array.Copy(labels, previous, n);
        }

        if (!strict)
        {
            AssignLabels(data, centers, labels);
        }

        double inertia = 0.0;
        for (int i = 0; i < n; i++)
        {
            inertia += SquaredDistance(data[i], centers[labels[i]]);
        }

        return (labels, inertia, centers, iteration);
    }

    // One chunked E step (argmin of ‖c‖² − 2 x·c, first minimum) fused with the M step sums.
    private static (double[][] Sums, double[] Weights) AssignAndUpdate(double[][] data, double[][] centers, int[] labels)
    {
        int d = data[0].Length;
        int k = centers.Length;
        var sums = new double[k][];
        for (int j = 0; j < k; j++)
        {
            sums[j] = new double[d];
        }

        var weights = new double[k];
        double[] centerNorms = CenterNorms(centers);
        for (int i = 0; i < data.Length; i++)
        {
            int label = Nearest(data[i], centers, centerNorms);
            labels[i] = label;
            weights[label] += 1.0;
            for (int c = 0; c < d; c++)
            {
                sums[label][c] += data[i][c];
            }
        }

        return (sums, weights);
    }

    private static void AssignLabels(double[][] data, double[][] centers, int[] labels)
    {
        double[] centerNorms = CenterNorms(centers);
        for (int i = 0; i < data.Length; i++)
        {
            labels[i] = Nearest(data[i], centers, centerNorms);
        }
    }

    private static double[] CenterNorms(double[][] centers)
    {
        var norms = new double[centers.Length];
        for (int j = 0; j < centers.Length; j++)
        {
            double norm = 0.0;
            foreach (double value in centers[j])
            {
                norm += value * value;
            }

            norms[j] = norm;
        }

        return norms;
    }

    private static int Nearest(double[] sample, double[][] centers, double[] centerNorms)
    {
        int label = 0;
        double minimum = double.NaN;
        for (int j = 0; j < centers.Length; j++)
        {
            double dot = 0.0;
            for (int c = 0; c < sample.Length; c++)
            {
                dot += sample[c] * centers[j][c];
            }

            double distance = (-2.0 * dot) + centerNorms[j];
            if (j == 0 || distance < minimum)
            {
                minimum = distance;
                label = j;
            }
        }

        return label;
    }

    // _relocate_empty_clusters_dense: an empty cluster takes the sample farthest from its current center.
    private static void RelocateEmptyClusters(double[][] data, double[][] oldCenters, double[][] sums, double[] weights, int[] labels)
    {
        var empty = new List<int>();
        for (int j = 0; j < weights.Length; j++)
        {
            if (weights[j] == 0.0)
            {
                empty.Add(j);
            }
        }

        if (empty.Count == 0)
        {
            return;
        }

        var distances = new double[data.Length];
        double maximum = 0.0;
        for (int i = 0; i < data.Length; i++)
        {
            distances[i] = SquaredDistance(data[i], oldCenters[labels[i]]);
            maximum = Math.Max(maximum, distances[i]);
        }

        if (maximum == 0.0)
        {
            return;
        }

        int[] farthest = Enumerable.Range(0, data.Length).OrderByDescending(i => distances[i]).ThenBy(i => i).Take(empty.Count).ToArray();
        for (int e = 0; e < empty.Count; e++)
        {
            int far = farthest[e];
            int old = labels[far];
            for (int c = 0; c < data[far].Length; c++)
            {
                sums[old][c] -= data[far][c];
                sums[empty[e]][c] = data[far][c];
            }

            weights[empty[e]] = 1.0;
            weights[old] -= 1.0;
        }
    }

    // _average_centers: multiply by the reciprocal weight; an empty cluster sits on the heaviest one.
    private static void AverageCenters(double[][] sums, double[] weights)
    {
        int heaviest = 0;
        for (int j = 1; j < weights.Length; j++)
        {
            if (weights[j] > weights[heaviest])
            {
                heaviest = j;
            }
        }

        for (int j = 0; j < sums.Length; j++)
        {
            if (weights[j] > 0.0)
            {
                double alpha = 1.0 / weights[j];
                for (int c = 0; c < sums[j].Length; c++)
                {
                    sums[j][c] *= alpha;
                }
            }
            else
            {
                Array.Copy(sums[heaviest], sums[j], sums[j].Length);
            }
        }
    }

    private static double SquaredDistance(double[] a, double[] b)
    {
        double sum = 0.0;
        for (int c = 0; c < a.Length; c++)
        {
            double diff = a[c] - b[c];
            sum += diff * diff;
        }

        return sum;
    }

    // _is_same_clustering: the labelings agree up to a permutation of the label numbers.
    private static bool SameClustering(int[] first, int[] second, int clusters)
    {
        var mapping = new int[clusters];
        Array.Fill(mapping, -1);
        for (int i = 0; i < first.Length; i++)
        {
            if (mapping[first[i]] == -1)
            {
                mapping[first[i]] = second[i];
            }
            else if (mapping[first[i]] != second[i])
            {
                return false;
            }
        }

        return true;
    }
}
