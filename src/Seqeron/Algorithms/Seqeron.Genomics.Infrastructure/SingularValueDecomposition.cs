namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Thin singular value decomposition A = U·S·Vᵀ by one-sided Jacobi rotations (Hestenes 1958) on the smaller dimension of A,
/// which keeps the relative accuracy of small singular values.
/// </summary>
public static class SingularValueDecomposition
{
    /// <summary>The singular triplets by decreasing value, as many as the smaller dimension of the matrix.</summary>
    /// <param name="Values">The singular values, not negative.</param>
    /// <param name="Left">Left[k]: the k-th left singular vector, one value per row of the matrix.</param>
    /// <param name="Right">Right[k]: the k-th right singular vector, one value per column.</param>
    public sealed record Result(IReadOnlyList<double> Values, IReadOnlyList<double[]> Left, IReadOnlyList<double[]> Right);

    private const int MaxSweeps = 60;
    private const double RotationTolerance = 1e-15;

    /// <summary>Vectors with at most this share of the sum of all squares are not rotated.</summary>
    private const double NoiseShare = 1e-30;

    /// <summary>
    /// Decomposes a matrix given by its rows. The sign of a pair of vectors is arbitrary (LAPACK chooses others). Values that are 0
    /// within the rounding error (at most larger dimension × 2.2e-16 × largest value, or 1e-15 × root of the sum of all squares)
    /// are returned as 0 with vectors of 0, since their vectors are not determined.
    /// </summary>
    /// <param name="rows">Rows of the same length, finite values.</param>
    /// <exception cref="ArgumentNullException"><paramref name="rows"/> is null.</exception>
    /// <exception cref="ArgumentException">Rows of different lengths, or a value that is not finite.</exception>
    public static Result Compute(IReadOnlyList<IReadOnlyList<double>> rows)
    {
        ArgumentNullException.ThrowIfNull(rows);
        int n = rows.Count;
        int p = n == 0 ? 0 : rows[0].Count;
        for (int i = 0; i < n; i++)
        {
            if (rows[i].Count != p)
                throw new ArgumentException($"Row {i} has {rows[i].Count} values, row 0 has {p}.", nameof(rows));
            if (rows[i].Any(x => !double.IsFinite(x)))
                throw new ArgumentException($"Row {i} contains a value that is not finite.", nameof(rows));
        }

        bool byRow = n <= p;
        double[][] vectors = byRow
            ? rows.Select(row => row.ToArray()).ToArray()
            : Enumerable.Range(0, p).Select(j => rows.Select(row => row[j]).ToArray()).ToArray();
        double[][] rotation = Orthogonalise(vectors);
        double[] singular = vectors.Select(v => Math.Sqrt(StatisticsHelper.DotProduct(v, v))).ToArray();
        int[] order = Enumerable.Range(0, singular.Length).OrderByDescending(k => singular[k]).ToArray();
        double negligible = Math.Max(
            Math.Max(n, p) * 2.220446049250313e-16 * singular.DefaultIfEmpty(0).Max(), Math.Sqrt(NoiseShare * singular.Sum(s => s * s)));
        bool Determined(int k) => singular[k] > negligible;

        double[][] unit = order.Select(k => Determined(k) ? vectors[k].Select(x => x / singular[k]).ToArray() : new double[vectors[k].Length]).ToArray();
        double[][] turned = order.Select(k => Determined(k) ? rotation[k] : new double[rotation[k].Length]).ToArray();
        return new Result(
            order.Select(k => Determined(k) ? singular[k] : 0.0).ToArray(), byRow ? turned : unit, byRow ? unit : turned);
    }

    /// <summary>
    /// Rotates the vectors in place until they are mutually orthogonal; returns the accumulated rotation, one row per vector.
    /// </summary>
    internal static double[][] Orthogonalise(double[][] vectors)
    {
        int m = vectors.Length;
        var rotation = Enumerable.Range(0, m).Select(k => { var row = new double[m]; row[k] = 1; return row; }).ToArray();
        double noise = NoiseShare * vectors.Sum(v => StatisticsHelper.DotProduct(v, v));

        bool rotated = true;
        for (int sweep = 0; rotated && sweep < MaxSweeps; sweep++)
        {
            rotated = false;
            for (int a = 0; a < m - 1; a++)
            {
                for (int b = a + 1; b < m; b++)
                {
                    double normA = StatisticsHelper.DotProduct(vectors[a], vectors[a]), normB = StatisticsHelper.DotProduct(vectors[b], vectors[b]);
                    double inner = StatisticsHelper.DotProduct(vectors[a], vectors[b]);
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
}
