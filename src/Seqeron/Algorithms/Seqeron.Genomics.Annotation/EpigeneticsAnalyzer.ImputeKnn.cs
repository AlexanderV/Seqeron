// k-nearest-neighbour imputation of a methylation (or any) matrix: the Bioconductor package `impute`, function
// impute.knn (Hastie T, Tibshirani R, Narasimhan B, Chu G; impute 1.76.0, R/allknnimp.R + src/knnimpute.f), the
// missing-value step of the multi-sample path of Horvath's StepwiseAnalysis.R (`impute.knn(t(datMethUsed))$data`).
// Method: Troyanskaya O et al. (2001) Bioinformatics 17:520-525.

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    /// <summary>Default <c>rng.seed</c> of <c>impute::impute.knn</c> (used only by the &gt; <c>maxp</c> k-means branch).</summary>
    public const int ImputeKnnDefaultSeed = 362436069;

    private const double ImputeKnnMaxDistance = 1e10; // dismax of misdis

    /// <summary>
    /// <c>impute::impute.knn(data, k, rowmax, colmax, maxp, rng.seed)$data</c> of Bioconductor <c>impute</c> 1.76.0: every
    /// missing entry of a row (a feature, e.g. a CpG) is replaced by the mean of that column's (sample's) values over the
    /// <paramref name="k"/> nearest other rows, the distance between two rows being the mean squared difference over the
    /// columns observed in both (Troyanskaya et al. 2001). Reproduced as the reference does it:
    /// <list type="bullet">
    /// <item>rows with more than <c>trunc(rowMax · columns)</c> missing entries are mean-imputed (column means over the
    /// rows that are kept) and do not take part as neighbours; as in R, when exactly one row is omitted its missing entries
    /// are left at 0 (<c>meanimp</c> acts only on blocks of more than one row);</item>
    /// <item>entries for which no neighbour has a value are filled by the same column mean (the reference computes this mean
    /// with an indexing quirk of <c>mean.miss</c>: the integer missing pattern is used as an index vector, so the value in
    /// the first row and first column is averaged as 0 whenever any value is missing; reproduced);</item>
    /// <item>with more than <paramref name="maxP"/> remaining rows the rows are split recursively by a two-means clustering
    /// (started from two rows drawn with R's <c>sample</c> after <c>set.seed(rngSeed)</c>, see <see cref="RDefaultRandom"/>)
    /// until each block has at most <paramref name="maxP"/> rows; the clustering ignores missingness (it runs on the
    /// zero-filled matrix, as in R) and a block of at most <paramref name="k"/> rows is not imputed (its missing entries
    /// stay 0), both exactly as <c>knnimp.split</c> does.</item>
    /// </list>
    /// </summary>
    /// <param name="matrix">Rows × columns matrix (for Horvath's pipeline: CpGs × samples); <see cref="double.NaN"/> = missing.</param>
    /// <param name="k">Number of neighbours (reference default 10), at least 1.</param>
    /// <param name="rowMax">Largest tolerated fraction of missing entries in a row (default 0.5).</param>
    /// <param name="colMax">Largest tolerated fraction of missing entries in a column (default 0.8).</param>
    /// <param name="maxP">Largest block of rows imputed at once (default 1500).</param>
    /// <param name="rngSeed">Seed of R's generator for the clustering branch (default 362436069).</param>
    /// <returns>A new matrix of the same shape; no input value is changed.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="matrix"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">k or maxP is below 1, or a fraction is not in [0, 1].</exception>
    /// <exception cref="ArgumentException">
    /// After the omission of rows with too many missing entries at most <paramref name="k"/> rows remain (the reference reads
    /// uninitialised neighbours), or the matrix has no rows or columns.
    /// </exception>
    /// <exception cref="InvalidOperationException">
    /// A column has more than <paramref name="colMax"/> missing entries (R: <c>stop</c>), or the clustering cannot split the
    /// rows (R recurses forever).
    /// </exception>
    public static double[,] ImputeKnn(
        double[,] matrix, int k = 10, double rowMax = 0.5, double colMax = 0.8, int maxP = 1500, int rngSeed = ImputeKnnDefaultSeed)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxP, 1);
        if (!(rowMax >= 0 && rowMax <= 1)) throw new ArgumentOutOfRangeException(nameof(rowMax), rowMax, "rowMax must be in [0, 1].");
        if (!(colMax >= 0 && colMax <= 1)) throw new ArgumentOutOfRangeException(nameof(colMax), colMax, "colMax must be in [0, 1].");
        int p = matrix.GetLength(0), n = matrix.GetLength(1);
        if (p == 0 || n == 0) throw new ArgumentException("The matrix must have rows and columns.", nameof(matrix));

        for (int j = 0; j < n; j++)
        {
            int missing = 0;
            for (int i = 0; i < p; i++) if (double.IsNaN(matrix[i, j])) missing++;
            if (missing > colMax * p)
                throw new InvalidOperationException($"a column has more than {Math.Round(colMax * 100)}% missing values!");
        }

        // knnimp: zero-fill and the missing pattern.
        var x = new double[p][];
        var imiss = new int[p][];
        var rowMissing = new int[p];
        for (int i = 0; i < p; i++)
        {
            x[i] = new double[n];
            imiss[i] = new int[n];
            for (int j = 0; j < n; j++)
            {
                if (double.IsNaN(matrix[i, j])) { imiss[i][j] = 1; rowMissing[i]++; }
                else x[i][j] = matrix[i, j];
            }
        }

        int limit = (int)Math.Truncate(rowMax * n);
        var omitted = Enumerable.Range(0, p).Where(i => rowMissing[i] > limit).ToArray();
        var kept = Enumerable.Range(0, p).Where(i => rowMissing[i] <= limit).ToArray();
        var keptX = kept.Select(i => x[i]).ToArray();
        var keptMiss = kept.Select(i => imiss[i]).ToArray();
        var keptRowMissing = kept.Select(i => rowMissing[i]).ToArray();
        int pk = kept.Length;
        if (pk <= k)
            throw new ArgumentException(
                $"{pk} rows remain after omitting rows with more than {rowMax:P0} missing entries; impute.knn needs more than k = {k}.",
                nameof(matrix));

        var rng = new RDefaultRandom(rngSeed);
        double[][] ximp = pk <= maxP
            ? KnnImputeBlock(keptX, keptMiss, keptRowMissing, k)
            : KnnImputeSplit(keptX, keptMiss, keptRowMissing, k, maxP, n, rng);

        bool anyNew = ximp.Any(row => row.Any(double.IsNaN));
        double[]? xbar = null;
        if (omitted.Length > 0 || anyNew)
        {
            xbar = KnnColumnMeans(keptX, keptMiss);
            if (anyNew && pk > 1)
            {
                for (int i = 0; i < pk; i++)
                    for (int j = 0; j < n; j++)
                        if (double.IsNaN(ximp[i][j])) ximp[i][j] = xbar[j];
            }
        }

        var result = new double[p, n];
        for (int r = 0; r < kept.Length; r++)
            for (int j = 0; j < n; j++) result[kept[r], j] = ximp[r][j];

        foreach (int i in omitted)
            for (int j = 0; j < n; j++)
                result[i, j] = imiss[i][j] == 1 && omitted.Length > 1 ? xbar![j] : x[i][j]; // meanimp needs nr > 1
        return result;
    }

    // mean.miss: per column, the mean over the rows with a value (NaN when none). knnimp hands it the 0/1 INTEGER missing
    // pattern, so its `x[imiss] <- 0` is an index vector of 0s and 1s (not a mask): it zeroes element x[1] (first row, first
    // column) of its copy whenever any entry is missing. impute 1.76.0 therefore averages that value as 0 in column 1.
    private static double[] KnnColumnMeans(double[][] x, int[][] imiss)
    {
        int n = x[0].Length;
        bool zeroFirst = imiss.Any(r => r.Any(v => v == 1));
        var mean = new double[n];
        for (int j = 0; j < n; j++)
        {
            double sum = 0;
            int count = 0;
            for (int i = 0; i < x.Length; i++)
            {
                if (imiss[i][j] > 0) continue;
                sum += zeroFirst && i == 0 && j == 0 ? 0 : x[i][j];
                count++;
            }

            mean[j] = count > 0 ? sum / count : double.NaN;
        }

        return mean;
    }

    // knnimp.internal for p ≤ maxp: Fortran knnimp; entries without any neighbour value come back NaN.
    private static double[][] KnnImputeBlock(double[][] x, int[][] imissIn, int[] rowMissing, int k)
    {
        int p = x.Length, n = x[0].Length, m = k + 1;
        var imiss = imissIn.Select(r => (int[])r.Clone()).ToArray();
        var ximp = x.Select(r => (double[])r.Clone()).ToArray();
        var dist = new double[p];
        var count = new int[p];
        var nnDist = new double[m];
        var pos = new int[m];
        var x0 = new double[n];
        var flag = new int[n];

        for (int i = 0; i < p; i++)
        {
            if (rowMissing[i] == 0) continue;
            for (int j = 0; j < n; j++) { x0[j] = x[i][j]; flag[j] = imiss[i][j]; }

            // misdis
            for (int j = 0; j < p; j++) { dist[j] = 0; count[j] = 0; }
            for (int c = 0; c < n; c++)
            {
                if (flag[c] > 0) continue;
                for (int j = 0; j < p; j++)
                {
                    if (imiss[j][c] > 0) continue;
                    double d = x0[c] - x[j][c];
                    dist[j] += d * d;
                    count[j]++;
                }
            }

            for (int j = 0; j < p; j++) dist[j] = count[j] > 0 ? dist[j] / count[j] : ImputeKnnMaxDistance;

            KnnPartialOrder(m, dist, p, pos, nnDist);

            // misave over the neighbours pos[1..k] (pos[0] is taken to be the row itself)
            for (int c = 0; c < n; c++)
            {
                double mean = 0;
                if (flag[c] == 0) { x0[c] = 0; continue; }
                int total = 0;
                for (int t = 1; t <= k; t++)
                {
                    int jj = pos[t];
                    if (imiss[jj][c] > 0) continue;
                    mean += x[jj][c];
                    total++;
                }

                if (total > 0) { x0[c] = mean / total; }
                else { x0[c] = 0; flag[c] = 2; }
            }

            for (int c = 0; c < n; c++)
            {
                if (flag[c] == 0) continue;
                ximp[i][c] = x0[c];
                if (flag[c] == 2) imiss[i][c] = 2;
            }
        }

        for (int i = 0; i < p; i++)
            for (int c = 0; c < n; c++)
                if (imiss[i][c] == 2) ximp[i][c] = double.NaN;
        return ximp;
    }

    // porder: positions (0-based) of the kn smallest distances, ascending; ties keep the earlier row first.
    private static void KnnPartialOrder(int kn, double[] dist, int ntr, int[] pos, double[] nnDist)
    {
        for (int j = 0; j < ntr; j++)
        {
            if (j < kn)
            {
                bool placed = false;
                for (int q = 0; q < j; q++)
                {
                    if (dist[j] < nnDist[q])
                    {
                        for (int s = j - 1; s >= q; s--) { nnDist[s + 1] = nnDist[s]; pos[s + 1] = pos[s]; }
                        nnDist[q] = dist[j];
                        pos[q] = j;
                        placed = true;
                        break;
                    }
                }

                if (!placed) { nnDist[j] = dist[j]; pos[j] = j; }
            }
            else
            {
                if (dist[j] >= nnDist[kn - 1]) continue;
                for (int q = 0; q < kn; q++)
                {
                    if (dist[j] < nnDist[q])
                    {
                        for (int s = kn - 2; s >= q; s--) { nnDist[s + 1] = nnDist[s]; pos[s + 1] = pos[s]; }
                        nnDist[q] = dist[j];
                        pos[q] = j;
                        break;
                    }
                }
            }
        }
    }

    // knnimp.split: two-means clustering of the zero-filled rows, then each block (recursively) on its own.
    private static double[][] KnnImputeSplit(
        double[][] x, int[][] imiss, int[] rowMissing, int k, int maxP, int n, RDefaultRandom rng)
    {
        int p = x.Length;
        var cluster = KnnTwoMeans(x, rng);
        var result = x.Select(r => (double[])r.Clone()).ToArray();
        for (int c = 1; c <= 2; c++)
        {
            var index = Enumerable.Range(0, p).Where(i => cluster[i] == c).ToArray();
            if (index.Length == p)
                throw new InvalidOperationException("impute.knn: the two-means clustering put all rows into one block (the reference recurses forever).");
            if (index.Length <= k) continue; // meanimp on the zero-filled block: unchanged

            var bx = index.Select(i => x[i]).ToArray();
            var bm = index.Select(i => imiss[i]).ToArray();
            var br = index.Select(i => rowMissing[i]).ToArray();
            double[][] block = index.Length <= maxP
                ? KnnImputeBlock(bx, bm, br, k)
                : KnnImputeSplit(bx, bm, br, k, maxP, n, rng);
            for (int r = 0; r < index.Length; r++) result[index[r]] = block[r];
        }

        return result;
    }

    // twomeans.miss / Fortran twomis with the missing pattern all zero (R evaluates is.na on the zero-filled matrix),
    // maxit = 5, eps = 0.001, starters = sample(seq(p), 2). Returns 1 / 2 per row.
    private static int[] KnnTwoMeans(double[][] x, RDefaultRandom rng)
    {
        const int MaxIterations = 5;
        const double Epsilon = 0.001;
        int p = x.Length, n = x[0].Length;
        var starters = rng.SampleWithoutReplacement(p, 2);
        var centre = new double[2][];
        var centreMissing = new int[2][];
        var dist = new double[2][] { new double[p], new double[p] };
        var members = new List<int>[] { new(), new() };
        for (int c = 0; c < 2; c++)
        {
            centre[c] = (double[])x[starters[c]].Clone();
            centreMissing[c] = new int[n];
        }

        int iter = 0;
        double ratio = 10, dold = 0;
        while (iter < MaxIterations && ratio > Epsilon)
        {
            iter++;
            for (int c = 0; c < 2; c++)
            {
                var counts = new int[p];
                for (int j = 0; j < p; j++) dist[c][j] = 0;
                for (int col = 0; col < n; col++)
                {
                    if (centreMissing[c][col] > 0) continue;
                    for (int j = 0; j < p; j++)
                    {
                        double d = centre[c][col] - x[j][col];
                        dist[c][j] += d * d;
                        counts[j]++;
                    }
                }

                for (int j = 0; j < p; j++) dist[c][j] = counts[j] > 0 ? dist[c][j] / counts[j] : ImputeKnnMaxDistance;
                members[c].Clear();
            }

            double dnew = 0;
            for (int j = 0; j < p; j++)
            {
                int best = dist[0][j] < dist[1][j] ? 0 : 1;
                members[best].Add(j);
                dnew += dist[best][j];
            }

            if (dnew == 0) break;
            if (iter == 1) dold = dnew * 10;
            ratio = Math.Abs(dnew - dold) / dold;
            dold = dnew;

            for (int c = 0; c < 2; c++)
            {
                for (int col = 0; col < n; col++)
                {
                    double sum = 0;
                    foreach (int j in members[c]) sum += x[j][col];
                    if (members[c].Count > 0) { centre[c][col] = sum / members[c].Count; centreMissing[c][col] = 0; }
                    else { centre[c][col] = 0; centreMissing[c][col] = 1; }
                }
            }
        }

        var cluster = new int[p];
        for (int j = 0; j < p; j++) cluster[j] = 1;
        foreach (int j in members[1]) cluster[j] = 2;
        return cluster;
    }

    /// <summary>Result of <see cref="CalculateEpigeneticAgeCohort(IReadOnlyList{IReadOnlyDictionary{string,double}},bool)"/>.</summary>
    /// <param name="Ages">DNAm age per sample (NaN when the age cannot be predicted: a clock CpG is missing and was not filled).</param>
    /// <param name="MissingPerSample">Number of missing β per sample in the supplied matrix (<c>noMissingPerSample</c>).</param>
    /// <param name="KnnImputed">The cohort <c>impute.knn</c> step ran (more than one sample, some missing, fewer than 3000 per sample).</param>
    /// <param name="Normalized">The BMIQ calibration was applied (requested, and fewer than 3000 missing in every sample).</param>
    /// <param name="Profiles">The final 21,368-probe profile of every sample (after imputation and calibration).</param>
    public sealed record EpigeneticAgeCohortResult(
        IReadOnlyList<double> Ages, IReadOnlyList<int> MissingPerSample, bool KnnImputed, bool Normalized,
        IReadOnlyList<IReadOnlyDictionary<string, double>> Profiles);

    private const int HorvathCohortMissingLimit = 3000; // StepwiseAnalysis.R: >= 3000 missing in a sample switches imputation / normalisation off

    /// <summary>
    /// Horvath (2013) multi-tissue DNAm age of a cohort, the multi-sample path of <c>StepwiseAnalysis.R</c>:
    /// (1) per-sample missing counts (<c>noMissingPerSample</c>); (2) with more than one sample, some missing β and fewer than
    /// 3000 missing in every sample, the missing β are imputed from the other CpGs by
    /// <c>impute.knn(t(datMethUsed))</c> (<see cref="ImputeKnn"/>, defaults k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500);
    /// a single sample, or a cohort with a sample of 3000 or more missing β, skips it, and then a missing β takes the CpG's
    /// gold-standard value (below 3000) or stays missing (3000 or more, where the script also switches the BMIQ
    /// normalisation off); (3) optional BMIQ calibration of every sample to the gold standard (<see cref="BmiqCalibrate"/>);
    /// (4) the 353-CpG clock and <see cref="HorvathAntiTransform"/>.
    /// </summary>
    /// <remarks>
    /// The matrix handed to <c>impute.knn</c> has one row per supplied probe (the union of the samples' probes, in order of
    /// first appearance) and one column per sample; a probe missing from a sample's dictionary or NaN is missing. Probes of
    /// the 21,368-probe gold standard that no sample supplies are filled with their gold-standard value after the imputation
    /// (the single-sample <see cref="NormalizeBmiq"/> convention); probes outside the gold standard take part in the
    /// imputation but not in the calibration.
    /// </remarks>
    /// <param name="betaBySample">One β-value map (Illumina CpG identifier → β) per sample, at least one sample.</param>
    /// <param name="normalizeBmiq">Apply the BMIQ calibration (the script's <c>normalizeData</c>, default TRUE).</param>
    /// <returns>Ages, per-sample missing counts and the final profiles.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No sample, or a non-finite non-NaN value.</exception>
    public static EpigeneticAgeCohortResult CalculateEpigeneticAgeCohort(
        IReadOnlyList<IReadOnlyDictionary<string, double>> betaBySample, bool normalizeBmiq = true)
    {
        ArgumentNullException.ThrowIfNull(betaBySample);
        if (betaBySample.Count == 0) throw new ArgumentException("At least one sample is required.", nameof(betaBySample));
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var probes = new List<string>();
        foreach (var sample in betaBySample)
        {
            ArgumentNullException.ThrowIfNull(sample);
            foreach (var probe in sample.Keys)
                if (index.TryAdd(probe, probes.Count)) probes.Add(probe);
        }

        var matrix = new double[probes.Count, betaBySample.Count];
        for (int i = 0; i < probes.Count; i++)
            for (int s = 0; s < betaBySample.Count; s++)
                matrix[i, s] = betaBySample[s].TryGetValue(probes[i], out double v) ? v : double.NaN;
        return CalculateEpigeneticAgeCohort(probes, matrix, normalizeBmiq);
    }

    /// <summary>
    /// <see cref="CalculateEpigeneticAgeCohort(IReadOnlyList{IReadOnlyDictionary{string,double}},bool)"/> for a probe × sample
    /// matrix in the caller's row order (the row order decides ties between equally distant neighbours in the imputation).
    /// </summary>
    /// <param name="probes">Illumina CpG identifier of every row, unique.</param>
    /// <param name="beta">β-values, rows = <paramref name="probes"/>, columns = samples; NaN = missing.</param>
    /// <param name="normalizeBmiq">Apply the BMIQ calibration.</param>
    /// <returns>Ages, per-sample missing counts and the final profiles.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Shape mismatch, duplicate probe, infinite value, or no sample.</exception>
    public static EpigeneticAgeCohortResult CalculateEpigeneticAgeCohort(
        IReadOnlyList<string> probes, double[,] beta, bool normalizeBmiq = true)
    {
        ArgumentNullException.ThrowIfNull(probes);
        ArgumentNullException.ThrowIfNull(beta);
        int rows = beta.GetLength(0), samples = beta.GetLength(1);
        if (rows != probes.Count) throw new ArgumentException("One probe identifier per matrix row is required.", nameof(probes));
        if (samples == 0) throw new ArgumentException("At least one sample is required.", nameof(beta));
        var rowOf = new Dictionary<string, int>(rows, StringComparer.Ordinal);
        for (int i = 0; i < rows; i++)
            if (!rowOf.TryAdd(probes[i], i)) throw new ArgumentException($"Duplicate probe {probes[i]}.", nameof(probes));
        foreach (double v in beta)
            if (double.IsInfinity(v)) throw new ArgumentException("A β-value is infinite.", nameof(beta));

        var missing = new int[samples];
        for (int s = 0; s < samples; s++)
            for (int i = 0; i < rows; i++)
                if (double.IsNaN(beta[i, s])) missing[s]++;
        int maxMissing = missing.Max();

        var (goldProbes, gold, _) = HorvathBmiqGold.Value;
        bool knn = samples > 1 && maxMissing < HorvathCohortMissingLimit && maxMissing > 0;
        double[,] work = knn ? ImputeKnn(beta) : (double[,])beta.Clone();
        bool fast = maxMissing >= HorvathCohortMissingLimit || samples == 1;
        bool normalise = normalizeBmiq && maxMissing < HorvathCohortMissingLimit;

        // Aligned 21,368-probe profile per sample; gold standard for probes nobody supplied and (fast path) for missing values.
        var profiles = new double[samples][];
        for (int s = 0; s < samples; s++)
        {
            var profile = new double[goldProbes.Length];
            for (int g = 0; g < goldProbes.Length; g++)
            {
                if (!rowOf.TryGetValue(goldProbes[g], out int row)) profile[g] = gold[g];
                else
                {
                    double v = work[row, s];
                    profile[g] = double.IsNaN(v) && fast && maxMissing < HorvathCohortMissingLimit ? gold[g] : v;
                }
            }

            profiles[s] = profile;
        }

        if (normalise)
        {
            for (int s = 0; s < samples; s++)
            {
                if (!profiles[s].All(double.IsFinite))
                    throw new ArgumentException("A sample still has missing β after imputation; BMIQ calibration needs complete profiles.", nameof(beta));
                profiles[s] = CalibrateToGoldStandard(profiles[s], HorvathBmiqGoldFit.Value).Beta.ToArray();
            }
        }

        var ages = new double[samples];
        var maps = new IReadOnlyDictionary<string, double>[samples];
        for (int s = 0; s < samples; s++)
        {
            var map = new Dictionary<string, double>(goldProbes.Length, StringComparer.Ordinal);
            for (int g = 0; g < goldProbes.Length; g++) map[goldProbes[g]] = profiles[s][g];
            maps[s] = map;
            bool complete = HorvathMultiTissueCoefficientsTable.Keys.All(c => map.TryGetValue(c, out double v) && !double.IsNaN(v));
            ages[s] = complete
                ? CalculateEpigeneticAge(map, ClockMissingCpGHandling.Throw)
                : double.NaN;
        }

        return new EpigeneticAgeCohortResult(ages, missing, knn, normalise, maps);
    }
}
