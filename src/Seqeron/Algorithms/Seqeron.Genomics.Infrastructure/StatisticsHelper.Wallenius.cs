namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Probability mass function of Wallenius' noncentral hypergeometric distribution: <paramref name="n"/> items are
    /// taken one by one without replacement from <paramref name="m1"/> items of weight <paramref name="odds"/> and
    /// <paramref name="m2"/> items of weight 1, each draw with probability proportional to the weight (Wallenius 1963;
    /// R <c>BiasedUrn::dWNCHypergeo(x, m1, m2, n, odds)</c>). Computed exactly by the draw-by-draw recursion
    /// P_d(i) = P_{d−1}(i−1)·ω(m1−i+1)/(ω(m1−i+1)+m2−(d−i)) + P_{d−1}(i)·(m2−(d−1−i))/(ω(m1−i)+m2−(d−1−i)),
    /// a sum of non-negative terms (no cancellation), in O(n·min(m1, m2, n)) time.
    /// </summary>
    /// <returns>P(X = x) for x = max(0, n−m2) … min(m1, n); element 0 belongs to the smallest x.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative, <paramref name="n"/> exceeds m1 + m2, or the
    /// odds are not finite and positive.</exception>
    public static double[] WalleniusHypergeometricProbabilities(int m1, int m2, int n, double odds)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(m1);
        ArgumentOutOfRangeException.ThrowIfNegative(m2);
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        if (n > (long)m1 + m2)
            throw new ArgumentOutOfRangeException(nameof(n), n, "n must not exceed m1 + m2.");
        if (!(odds > 0) || !double.IsFinite(odds))
            throw new ArgumentOutOfRangeException(nameof(odds), odds, "The odds must be finite and positive.");

        int largest = Math.Min(m1, n);
        var p = new double[largest + 1];
        p[0] = 1.0;
        for (int draw = 1; draw <= n; draw++)
        {
            int low = Math.Max(0, draw - m2), high = Math.Min(m1, draw);
            for (int i = high; i >= low; i--)
            {
                double value = 0.0;
                int taken2 = draw - 1 - i; // items of the second kind already taken when the count stays i
                if (i < draw && taken2 <= m2)
                {
                    double w1 = odds * (m1 - i), w2 = m2 - taken2;
                    if (w2 > 0) value = p[i] * (w2 / (w1 + w2));
                }
                if (i > 0)
                {
                    double w1 = odds * (m1 - i + 1), w2 = m2 - (draw - i);
                    value += p[i - 1] * (w1 / (w1 + w2));
                }
                p[i] = value;
            }
        }

        int smallest = Math.Max(0, n - m2);
        return p[smallest..];
    }
}
