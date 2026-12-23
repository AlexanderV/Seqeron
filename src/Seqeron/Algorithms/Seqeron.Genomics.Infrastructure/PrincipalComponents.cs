namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Principal component analysis by singular value decomposition of the column-centred data matrix (R <c>prcomp</c>,
/// scikit-learn <c>PCA</c>).
/// </summary>
/// <remarks>
/// The decomposition X = U·S·Vᵀ is computed by one-sided Jacobi rotations (Hestenes 1958) on the smaller dimension of X, which
/// keeps the relative accuracy of small singular values. The sign of a component is arbitrary; here the loading of largest
/// magnitude is positive, as in scikit-learn ≥ 1.5 (<c>svd_flip</c>), the first one in column order when several are equally
/// large.
/// </remarks>
public static class PrincipalComponents
{
    /// <summary>Result of a principal component analysis; components by decreasing variance.</summary>
    /// <param name="Scores">Scores[i][k]: coordinate of observation i on component k (U·S).</param>
    /// <param name="Loadings">Loadings[k][j]: weight of variable j in component k (rows of Vᵀ).</param>
    /// <param name="ExplainedVariance">Variance of every component, divisor n − 1.</param>
    /// <param name="ExplainedVarianceRatio">Share of the total variance of every component (0 when nothing varies).</param>
    public sealed record Result(
        IReadOnlyList<double[]> Scores,
        IReadOnlyList<double[]> Loadings,
        IReadOnlyList<double> ExplainedVariance,
        IReadOnlyList<double> ExplainedVarianceRatio);

    private const int MaxSweeps = 60;
    private const double RotationTolerance = 1e-15;

    /// <summary>Computes the first <paramref name="componentCount"/> components (fewer if the matrix is smaller).</summary>
    /// <param name="observations">One row per observation, all of the same length, finite values.</param>
    /// <param name="componentCount">Largest number of components to return.</param>
    /// <exception cref="ArgumentNullException"><paramref name="observations"/> is null.</exception>
    /// <exception cref="ArgumentException">Rows of different lengths, or a value that is not finite.</exception>
    public static Result Compute(IReadOnlyList<IReadOnlyList<double>> observations, int componentCount)
    {
        ArgumentNullException.ThrowIfNull(observations);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(componentCount);
        int n = observations.Count;
        int p = n == 0 ? 0 : observations[0].Count;
        for (int i = 0; i < n; i++)
        {
            if (observations[i].Count != p)
                throw new ArgumentException($"Row {i} has {observations[i].Count} values, row 0 has {p}.", nameof(observations));
            if (observations[i].Any(v => !double.IsFinite(v)))
                throw new ArgumentException($"Row {i} contains a value that is not finite.", nameof(observations));
        }

        // Orthogonalise the vectors of the smaller dimension: rows (observations) or columns (variables).
        bool byRow = n <= p;
        double[][] vectors = Centre(observations, n, p, byRow);
        double[][] rotation = Orthogonalise(vectors);

        double[] singular = vectors.Select(v => Math.Sqrt(Dot(v, v))).ToArray();
        int[] order = Enumerable.Range(0, singular.Length).OrderByDescending(k => singular[k]).ToArray();
        double total = singular.Sum(s => s * s);
        double negligible = Math.Max(n, p) * 2.220446049250313e-16 * singular.DefaultIfEmpty(0).Max();

        int kept = Math.Min(componentCount, order.Length);
        var scores = Enumerable.Range(0, n).Select(_ => new double[kept]).ToArray();
        var loadings = Enumerable.Range(0, kept).Select(_ => new double[p]).ToArray();
        var variance = new double[kept];
        var ratio = new double[kept];
        for (int k = 0; k < kept; k++)
        {
            int source = order[k];
            double s = singular[source];
            if (s <= negligible) continue; // no variance left: scores and loadings stay 0

            double[] unit = vectors[source].Select(v => v / s).ToArray();
            double[] loading = byRow ? unit : rotation[source];
            double[] left = byRow ? rotation[source] : unit;
            double sign = SignOfLargest(loading);
            for (int j = 0; j < p; j++) loadings[k][j] = sign * loading[j];
            for (int i = 0; i < n; i++) scores[i][k] = sign * s * left[i];
            variance[k] = s * s / (n - 1);
            ratio[k] = s * s / total;
        }

        return new Result(scores, loadings, variance, ratio);
    }

    private static double[][] Centre(IReadOnlyList<IReadOnlyList<double>> rows, int n, int p, bool byRow)
    {
        var vectors = Enumerable.Range(0, byRow ? n : p).Select(_ => new double[byRow ? p : n]).ToArray();
        var column = new double[n];
        for (int j = 0; j < p; j++)
        {
            for (int i = 0; i < n; i++) column[i] = rows[i][j];
            double mean = StatisticsHelper.RMean(column);
            for (int i = 0; i < n; i++)
            {
                if (byRow) vectors[i][j] = column[i] - mean;
                else vectors[j][i] = column[i] - mean;
            }
        }

        return vectors;
    }

    // Rotates the vectors in place until they are mutually orthogonal; returns the accumulated rotation, one row per vector.
    private static double[][] Orthogonalise(double[][] vectors)
    {
        int m = vectors.Length;
        var rotation = Enumerable.Range(0, m).Select(k => { var row = new double[m]; row[k] = 1; return row; }).ToArray();
        double noise = 1e-30 * vectors.Sum(v => Dot(v, v));

        bool rotated = true;
        for (int sweep = 0; rotated && sweep < MaxSweeps; sweep++)
        {
            rotated = false;
            for (int a = 0; a < m - 1; a++)
            {
                for (int b = a + 1; b < m; b++)
                {
                    double normA = Dot(vectors[a], vectors[a]), normB = Dot(vectors[b], vectors[b]);
                    double inner = Dot(vectors[a], vectors[b]);
                    if (normA <= noise || normB <= noise || Math.Abs(inner) <= RotationTolerance * Math.Sqrt(normA * normB))
                        continue;

                    double zeta = (normB - normA) / (2 * inner);
                    double tangent = (zeta >= 0 ? 1 : -1) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    double cosine = 1 / Math.Sqrt(1 + tangent * tangent);
                    Rotate(vectors[a], vectors[b], cosine, cosine * tangent);
                    Rotate(rotation[a], rotation[b], cosine, cosine * tangent);
                    rotated = true;
                }
            }
        }

        return rotation;
    }

    private static void Rotate(double[] a, double[] b, double cosine, double sine)
    {
        for (int i = 0; i < a.Length; i++)
        {
            (a[i], b[i]) = (cosine * a[i] - sine * b[i], sine * a[i] + cosine * b[i]);
        }
    }

    private static double SignOfLargest(double[] loading)
    {
        double largest = loading.Max(Math.Abs);
        return loading.First(v => Math.Abs(v) >= largest * (1 - 1e-9)) < 0 ? -1 : 1;
    }

    private static double Dot(double[] a, double[] b)
    {
        double sum = 0;
        for (int i = 0; i < a.Length; i++) sum += a[i] * b[i];
        return sum;
    }
}
