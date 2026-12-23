namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// NumPy's floating-point reductions over a one-dimensional array, with NumPy's order of additions, for ports whose
/// result depends on the last bit (a truncated or compared mean).
/// </summary>
public static class NumPyReductions
{
    private const int BlockSize = 128; // PW_BLOCKSIZE

    /// <summary><c>np.sum(values)</c>: pairwise summation (<c>pairwise_sum</c>, <c>loops_utils.h.src</c>).</summary>
    public static double Sum(ReadOnlySpan<double> values)
    {
        int n = values.Length;
        if (n < 8)
        {
            double sum = 0.0;
            foreach (double value in values)
            {
                sum += value;
            }

            return sum;
        }

        if (n > BlockSize)
        {
            int half = n / 2;
            half -= half % 8;
            return Sum(values[..half]) + Sum(values[half..]);
        }

        Span<double> r = stackalloc double[8];
        values[..8].CopyTo(r);
        int i = 8;
        for (; i < n - (n % 8); i += 8)
        {
            for (int lane = 0; lane < 8; lane++)
            {
                r[lane] += values[i + lane];
            }
        }

        double result = r[0] + r[1] + (r[2] + r[3]) + (r[4] + r[5] + (r[6] + r[7]));
        for (; i < n; i++)
        {
            result += values[i];
        }

        return result;
    }

    /// <summary><c>np.mean(values)</c>; NaN for an empty array.</summary>
    public static double Mean(ReadOnlySpan<double> values) => Sum(values) / values.Length;

    /// <summary><c>np.std(values)</c> (population, <c>ddof = 0</c>); NaN for an empty array.</summary>
    public static double StandardDeviation(ReadOnlySpan<double> values)
    {
        double mean = Mean(values);
        var squares = new double[values.Length];
        for (int i = 0; i < squares.Length; i++)
        {
            double difference = values[i] - mean;
            squares[i] = difference * difference;
        }

        return Math.Sqrt(Mean(squares));
    }
}
