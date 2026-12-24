using System.Numerics;

namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    // Sample sizes up to which the automatic method is exact; the values of scipy.stats.
    private const int MannWhitneyExactLimit = 8;
    private const int SignedRankExactLimit = 50;
    private const int SignedRankExactLimitWithTies = 13;

    /// <summary>How the p-value of a rank test is computed.</summary>
    public enum RankTestMethod
    {
        /// <summary>Exact for small samples, otherwise the normal approximation (rules of scipy.stats).</summary>
        Auto,

        /// <summary>Exact null distribution of the statistic.</summary>
        Exact,

        /// <summary>Normal approximation with tie correction.</summary>
        Asymptotic
    }

    /// <summary>Result of <see cref="MannWhitneyUTest"/>.</summary>
    /// <param name="U1">U of the first sample: its rank sum minus n1(n1+1)/2.</param>
    /// <param name="U2">U of the second sample, n1·n2 − U1.</param>
    /// <param name="Z">Standardised U1 with tie and continuity correction, negative when the first sample ranks lower;
    /// computed for the exact method too.</param>
    /// <param name="PValue">Two-sided p-value.</param>
    public readonly record struct MannWhitneyUTestResult(double U1, double U2, double Z, double PValue);

    /// <summary>Result of <see cref="WilcoxonSignedRankTest"/>.</summary>
    /// <param name="PositiveRankSum">Rank sum of the positive differences x − y.</param>
    /// <param name="NegativeRankSum">Rank sum of the negative differences.</param>
    /// <param name="PValue">Two-sided p-value.</param>
    public readonly record struct WilcoxonSignedRankTestResult(double PositiveRankSum, double NegativeRankSum, double PValue);

    /// <summary>
    /// Two-sided Mann-Whitney U (Wilcoxon rank-sum) test of two independent samples (Mann &amp; Whitney 1947, Ann. Math. Stat.
    /// 18:50). Same values as <c>scipy.stats.mannwhitneyu</c>.
    /// </summary>
    /// <param name="x">First sample.</param>
    /// <param name="y">Second sample.</param>
    /// <param name="method">Automatic: exact when a sample has at most 8 values and no two values are equal.</param>
    /// <param name="useContinuityCorrection">Normal approximation only.</param>
    /// <remarks>
    /// The exact distribution is that of untied samples; with ties U is rounded down before its lookup. When all values are
    /// equal the p-value is 1 (scipy: NaN).
    /// </remarks>
    /// <exception cref="ArgumentException">A sample is empty or contains NaN.</exception>
    public static MannWhitneyUTestResult MannWhitneyUTest(
        IReadOnlyList<double> x,
        IReadOnlyList<double> y,
        RankTestMethod method = RankTestMethod.Auto,
        bool useContinuityCorrection = true)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(y);
        if (x.Count == 0 || y.Count == 0)
            throw new ArgumentException("Both samples need at least one value.");

        double n1 = x.Count, n2 = y.Count, n = n1 + n2;
        double[] ranks = AverageRanks([.. x, .. y]);
        double u1 = ranks.Take(x.Count).Sum() - n1 * (n1 + 1) / 2;
        double u2 = n1 * n2 - u1;

        double tieTerm = TieTerm(ranks);
        double sd = Math.Sqrt(n1 * n2 / 12 * (n + 1 - tieTerm / (n * (n - 1))));
        double z = Standardize(u1 - n1 * n2 / 2, sd, useContinuityCorrection);

        bool exact = method == RankTestMethod.Exact
            || (method == RankTestMethod.Auto && tieTerm == 0 && Math.Min(x.Count, y.Count) <= MannWhitneyExactLimit);
        double p = exact
            ? Math.Min(1, 2 * MannWhitneyUpperTail((int)Math.Floor(Math.Max(u1, u2)), x.Count, y.Count))
            : TwoSidedNormalPValue(z);
        return new MannWhitneyUTestResult(u1, u2, z, p);
    }

    /// <summary>
    /// Two-sided Wilcoxon signed-rank test of paired samples (Wilcoxon 1945, Biometrics Bulletin 1:80); pairs without a difference
    /// are left out. Same values as <c>scipy.stats.wilcoxon</c>.
    /// </summary>
    /// <param name="x">First sample.</param>
    /// <param name="y">Second sample; <c>y[i]</c> is the partner of <c>x[i]</c>.</param>
    /// <param name="method">Automatic: exact for at most 50 pairs, or at most 13 when absolute differences are tied or zero.</param>
    /// <param name="useContinuityCorrection">Normal approximation only.</param>
    /// <remarks>The exact distribution is that of the ranks at hand over all sign assignments, so it holds with ties. The
    /// p-value is 1 when no pair differs.</remarks>
    /// <exception cref="ArgumentException">The samples are empty, differ in length or contain NaN.</exception>
    public static WilcoxonSignedRankTestResult WilcoxonSignedRankTest(
        IReadOnlyList<double> x,
        IReadOnlyList<double> y,
        RankTestMethod method = RankTestMethod.Auto,
        bool useContinuityCorrection = false)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(y);
        if (x.Count == 0 || x.Count != y.Count)
            throw new ArgumentException("The samples must be non-empty and of equal length.");

        double[] differences = x.Zip(y, (a, b) => a - b).Where(d => d != 0).ToArray();
        double[] ranks = AverageRanks(Array.ConvertAll(differences, Math.Abs));
        double positive = ranks.Where((_, i) => differences[i] > 0).Sum();
        double n = differences.Length;
        double negative = n * (n + 1) / 2 - positive;
        if (differences.Length == 0)
            return new WilcoxonSignedRankTestResult(0, 0, 1);

        double tieTerm = TieTerm(ranks);
        bool tied = tieTerm > 0 || differences.Length < x.Count;
        bool exact = method == RankTestMethod.Exact
            || (method == RankTestMethod.Auto && x.Count <= (tied ? SignedRankExactLimitWithTies : SignedRankExactLimit));
        double p;
        if (exact)
        {
            p = Math.Min(1, 2 * SignedRankUpperTail(ranks, Math.Max(positive, negative)));
        }
        else
        {
            double sd = Math.Sqrt((n * (n + 1) * (2 * n + 1) - tieTerm / 2) / 24);
            p = TwoSidedNormalPValue(Standardize(positive - n * (n + 1) / 4, sd, useContinuityCorrection));
        }

        return new WilcoxonSignedRankTestResult(positive, negative, p);
    }

    /// <summary>Σ(t³ − t) over the groups of t equal ranks.</summary>
    private static double TieTerm(double[] ranks) =>
        ranks.GroupBy(r => r).Sum(g => Math.Pow(g.Count(), 3) - g.Count());

    private static double Standardize(double deviation, double sd, bool useContinuityCorrection)
    {
        if (useContinuityCorrection)
            deviation -= 0.5 * Math.Sign(deviation);
        return sd > 0 ? deviation / sd : 0;
    }

    /// <summary>P(|Z| ≥ |z|) of the standard normal distribution, accurate far into the tail.</summary>
    public static double TwoSidedNormalPValue(double z) => Erfc(Math.Abs(z) / Math.Sqrt(2));

    /// <summary>P(Z ≥ z) of the standard normal distribution, accurate far into the tail.</summary>
    public static double NormalUpperTail(double z) => Erfc(z / Math.Sqrt(2)) / 2;

    /// <summary>Scalar product of two vectors of equal length, summed in order.</summary>
    /// <exception cref="ArgumentException">The lengths differ.</exception>
    public static double DotProduct(double[] a, double[] b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (a.Length != b.Length)
            throw new ArgumentException("The vectors must have the same length.", nameof(b));
        double sum = 0;
        for (int i = 0; i < a.Length; i++) sum += a[i] * b[i];
        return sum;
    }

    /// <summary>P(U ≥ u) for untied samples: the coefficients of the Gaussian binomial [n1+n2 choose n1].</summary>
    private static double MannWhitneyUpperTail(int u, int n1, int n2)
    {
        int small = Math.Min(n1, n2), large = Math.Max(n1, n2);
        int max = checked(small * large);

        // By symmetry P(U ≥ u) = P(U ≤ max − u), and only the coefficients up to there are needed.
        int last = max - u;
        var counts = new BigInteger[last + 1];
        counts[0] = 1;
        for (int i = 1; i <= small; i++)
        {
            for (int k = last; k >= large + i; k--) // × (1 − q^(large+i))
                counts[k] -= counts[k - large - i];
            for (int k = i; k <= last; k++) // ÷ (1 − q^i)
                counts[k] += counts[k - i];
        }

        BigInteger tail = 0, total = 1;
        foreach (BigInteger count in counts)
            tail += count;
        for (int i = 1; i <= small; i++)
            total = total * (large + i) / i;
        return Ratio(tail, total);
    }

    /// <summary>P(W ≥ w) when every rank gets a positive sign with probability ½.</summary>
    private static double SignedRankUpperTail(double[] ranks, double w)
    {
        // Mean ranks are multiples of ½.
        int[] doubled = Array.ConvertAll(ranks, r => (int)Math.Round(2 * r));
        var probability = new double[doubled.Sum() + 1];
        probability[0] = 1;
        int reached = 0;
        foreach (int rank in doubled)
        {
            reached += rank;
            for (int s = reached; s >= 0; s--)
                probability[s] = 0.5 * (probability[s] + (s >= rank ? probability[s - rank] : 0));
        }

        double tail = 0;
        for (int s = reached; s >= (int)Math.Round(2 * w); s--)
            tail += probability[s];
        return tail;
    }

    private static double Ratio(BigInteger numerator, BigInteger denominator)
    {
        int excess = (int)Math.Max(0, denominator.GetBitLength() - 1000);
        return (double)(numerator >> excess) / (double)(denominator >> excess);
    }
}
