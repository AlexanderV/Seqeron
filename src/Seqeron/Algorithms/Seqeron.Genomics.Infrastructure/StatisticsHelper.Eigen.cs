namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    private const int EigenMaxSweeps = 100;

    /// <summary>
    /// All eigenvalues of a real symmetric matrix in ascending order (the <c>eigvalsh</c> of numpy / LAPACK), found with
    /// the cyclic Jacobi method (Jacobi 1846; Golub &amp; Van Loan, <i>Matrix Computations</i> §8.5; Rutishauser's stable
    /// rotation formulas, Numerical Recipes §11.1). Every rotation annihilates one off-diagonal element, so the
    /// eigenvalues keep high relative accuracy for the small, well-conditioned matrices this helper serves (graph
    /// Laplacians, covariance matrices of a few dozen rows). E.g. the path-graph Laplacian P3 gives 0, 1, 3.
    /// </summary>
    /// <param name="matrix">Square symmetric matrix of finite values (only the upper triangle is read; symmetry is checked to 1e-9 relative).</param>
    /// <returns>The n eigenvalues, smallest first; empty for a 0×0 matrix.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="matrix"/> is null.</exception>
    /// <exception cref="ArgumentException">The matrix is not square, not symmetric or has a value that is not finite.</exception>
    public static double[] SymmetricEigenvalues(double[,] matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        int n = matrix.GetLength(0);
        if (matrix.GetLength(1) != n)
            throw new ArgumentException("The matrix must be square.", nameof(matrix));

        double scale = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                if (!double.IsFinite(matrix[i, j]))
                    throw new ArgumentException("The matrix contains a value that is not finite.", nameof(matrix));
                scale = Math.Max(scale, Math.Abs(matrix[i, j]));
            }

        var a = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                if (Math.Abs(matrix[i, j] - matrix[j, i]) > 1e-9 * Math.Max(1.0, scale))
                    throw new ArgumentException("The matrix must be symmetric.", nameof(matrix));
                a[i, j] = matrix[Math.Min(i, j), Math.Max(i, j)];
            }

        for (int sweep = 0; sweep < EigenMaxSweeps; sweep++)
        {
            double off = 0.0;
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++)
                    off += a[i, j] * a[i, j];
            if (off <= 1e-30 * Math.Max(1.0, scale * scale))
                break;

            for (int p = 0; p < n - 1; p++)
            {
                for (int q = p + 1; q < n; q++)
                {
                    double apq = a[p, q];
                    if (apq == 0.0)
                        continue;
                    double theta = (a[q, q] - a[p, p]) / (2.0 * apq);
                    double t = Math.CopySign(1.0, theta) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1.0));
                    double c = 1.0 / Math.Sqrt(t * t + 1.0), s = t * c;
                    for (int k = 0; k < n; k++)
                    {
                        double akp = a[k, p], akq = a[k, q];
                        a[k, p] = c * akp - s * akq;
                        a[k, q] = s * akp + c * akq;
                    }
                    for (int k = 0; k < n; k++)
                    {
                        double apk = a[p, k], aqk = a[q, k];
                        a[p, k] = c * apk - s * aqk;
                        a[q, k] = s * apk + c * aqk;
                    }
                }
            }
        }

        var values = new double[n];
        for (int i = 0; i < n; i++) values[i] = a[i, i];
        Array.Sort(values);
        return values;
    }
}
