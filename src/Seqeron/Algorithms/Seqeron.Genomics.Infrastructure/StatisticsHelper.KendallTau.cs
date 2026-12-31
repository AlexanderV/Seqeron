namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Kendall's rank correlation τ-b of two paired samples (R <c>cor(x, y, method = "kendall")</c>, <c>scipy.stats.kendalltau</c>):
    /// Σ sign(xᵢ − xⱼ)·sign(yᵢ − yⱼ) / √(Σ sign(xᵢ − xⱼ)² · Σ sign(yᵢ − yⱼ)²) over all ordered pairs; ties are handled by the
    /// τ-b denominator. O(n²). NaN for fewer than two values or a sample whose values are all equal.
    /// E.g. x = {1, 2, 3, 4}, y = {1, 3, 2, 4} → 2/3.
    /// </summary>
    /// <exception cref="ArgumentNullException">A sample is null.</exception>
    /// <exception cref="ArgumentException">The samples differ in length.</exception>
    public static double KendallTauB(IReadOnlyList<double> x, IReadOnlyList<double> y)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(y);
        if (x.Count != y.Count)
            throw new ArgumentException($"The samples must have the same length; got {x.Count} and {y.Count}.", nameof(y));
        int n = x.Count;
        if (n < 2) return double.NaN;

        double sum = 0, sx = 0, sy = 0;
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                if (i == j) continue;
                int a = Math.Sign(x[i] - x[j]), b = Math.Sign(y[i] - y[j]);
                sum += a * b;
                sx += a * a;
                sy += b * b;
            }
        }

        if (sx == 0 || sy == 0) return double.NaN;
        return Math.Clamp(sum / (Math.Sqrt(sx) * Math.Sqrt(sy)), -1.0, 1.0);
    }
}
