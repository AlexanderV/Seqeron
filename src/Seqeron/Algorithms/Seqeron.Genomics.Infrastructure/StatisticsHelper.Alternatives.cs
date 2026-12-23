namespace Seqeron.Genomics.Infrastructure;

/// <summary>Alternative hypothesis of a two-sample location test (SciPy / R <c>alternative</c>), about the first
/// sample relative to the second.</summary>
public enum TestAlternative
{
    /// <summary>The samples differ in either direction.</summary>
    TwoSided,

    /// <summary>The first sample is stochastically smaller (Welch: has the smaller mean).</summary>
    Less,

    /// <summary>The first sample is stochastically greater (Welch: has the greater mean).</summary>
    Greater
}

public static partial class StatisticsHelper
{
    /// <summary>
    /// Mann-Whitney U test with a chosen alternative; same values as
    /// <c>scipy.stats.mannwhitneyu(x, y, alternative=…)</c>. Exact: P(U ≥ U1) for <see cref="TestAlternative.Greater"/>,
    /// P(U ≥ U2) for <see cref="TestAlternative.Less"/>. Asymptotic: the upper (greater) or lower (less) normal tail of
    /// U1, the continuity correction moving U1 by ½ against the alternative. All values equal gives p = 1.
    /// </summary>
    /// <returns>As <see cref="MannWhitneyUTest(IReadOnlyList{double}, IReadOnlyList{double}, RankTestMethod, bool)"/>;
    /// Z carries the continuity correction of the chosen alternative.</returns>
    /// <exception cref="ArgumentException">A sample is empty or contains NaN.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The alternative is undefined.</exception>
    public static MannWhitneyUTestResult MannWhitneyUTest(
        IReadOnlyList<double> x,
        IReadOnlyList<double> y,
        TestAlternative alternative,
        RankTestMethod method = RankTestMethod.Auto,
        bool useContinuityCorrection = true)
    {
        RequireDefined(alternative);
        var twoSided = MannWhitneyUTest(x, y, method, useContinuityCorrection);
        if (alternative == TestAlternative.TwoSided)
            return twoSided;

        double n1 = x.Count, n2 = y.Count, n = n1 + n2;
        double tieTerm = TieTerm(AverageRanks([.. x, .. y]));
        double sd = Math.Sqrt(n1 * n2 / 12 * (n + 1 - tieTerm / (n * (n - 1))));
        double numerator = twoSided.U1 - n1 * n2 / 2;
        if (useContinuityCorrection)
            numerator += alternative == TestAlternative.Greater ? -0.5 : 0.5;
        double z = sd > 0 ? numerator / sd : 0;

        bool exact = method == RankTestMethod.Exact
            || (method == RankTestMethod.Auto && tieTerm == 0 && Math.Min(x.Count, y.Count) <= MannWhitneyExactLimit);
        double p;
        if (exact)
        {
            double u = alternative == TestAlternative.Greater ? twoSided.U1 : twoSided.U2;
            p = MannWhitneyUpperTail((int)Math.Floor(u), x.Count, y.Count);
        }
        else if (sd > 0)
        {
            p = 0.5 * Erfc((alternative == TestAlternative.Greater ? z : -z) / Math.Sqrt(2));
        }
        else
        {
            p = 1;
        }
        return new MannWhitneyUTestResult(twoSided.U1, twoSided.U2, z, Math.Min(1, p));
    }

    /// <summary>
    /// Wilcoxon signed-rank test with a chosen alternative about <paramref name="x"/> − <paramref name="y"/>, as R
    /// <c>wilcox.test(x, y, paired = TRUE, alternative = …)</c>: greater = P(V ≥ v), less = P(V ≤ v).
    /// </summary>
    /// <returns>As <see cref="WilcoxonSignedRankTest(IReadOnlyList{double}, IReadOnlyList{double}, RankTestMethod, bool)"/>.</returns>
    /// <exception cref="ArgumentException">The samples are empty, differ in length or contain NaN.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The alternative is undefined.</exception>
    public static WilcoxonSignedRankTestResult WilcoxonSignedRankTest(
        IReadOnlyList<double> x,
        IReadOnlyList<double> y,
        TestAlternative alternative,
        RankTestMethod method = RankTestMethod.Auto,
        bool useContinuityCorrection = false)
    {
        RequireDefined(alternative);
        var twoSided = WilcoxonSignedRankTest(x, y, method, useContinuityCorrection);
        if (alternative == TestAlternative.TwoSided)
            return twoSided;

        double[] differences = x.Zip(y, (a, b) => a - b).Where(d => d != 0).ToArray();
        if (differences.Length == 0)
            return twoSided with { PValue = 1 };
        double[] ranks = AverageRanks(Array.ConvertAll(differences, Math.Abs));
        double n = differences.Length;
        double tieTerm = TieTerm(ranks);
        bool tied = tieTerm > 0 || differences.Length < x.Count;
        bool exact = method == RankTestMethod.Exact
            || (method == RankTestMethod.Auto && x.Count <= (tied ? SignedRankExactLimitWithTies : SignedRankExactLimit));
        // The null distribution is symmetric: P(V ≤ v) = P(V ≥ n(n+1)/2 − v).
        double statistic = alternative == TestAlternative.Greater ? twoSided.PositiveRankSum : twoSided.NegativeRankSum;
        double p;
        if (exact)
        {
            p = SignedRankUpperTail(ranks, statistic);
        }
        else
        {
            double sd = Math.Sqrt((n * (n + 1) * (2 * n + 1) - tieTerm / 2) / 24);
            double numerator = statistic - n * (n + 1) / 4 - (useContinuityCorrection ? 0.5 : 0);
            p = 0.5 * Erfc(numerator / sd / Math.Sqrt(2));
        }
        return twoSided with { PValue = Math.Min(1, p) };
    }

    /// <summary>
    /// The exact null distribution of U for untied samples of sizes <paramref name="n1"/> and <paramref name="n2"/>:
    /// element u is P(U ≥ u), u = 0 … n1·n2. For repeated tests of the same sizes (R
    /// <c>pwilcox(u − 1, n1, n2, lower.tail = FALSE)</c>).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A sample size is not positive.</exception>
    public static double[] MannWhitneyUpperTailProbabilities(int n1, int n2)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(n1);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(n2);
        return Enumerable.Range(0, checked(n1 * n2) + 1).Select(u => MannWhitneyUpperTail(u, n1, n2)).ToArray();
    }

    /// <summary>
    /// Welch t-test p-value with a chosen alternative, as R <c>t.test(x, y, alternative=…)$p.value</c>:
    /// greater = P(T ≥ t), less = P(T ≤ t). NaN where R stops (see
    /// <see cref="WelchTTestPValue(IReadOnlyList{double}, IReadOnlyList{double})"/>).
    /// </summary>
    /// <exception cref="ArgumentNullException">A sample is null.</exception>
    /// <exception cref="ArgumentException">A value is not finite.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The alternative is undefined.</exception>
    public static double WelchTTestPValue(IReadOnlyList<double> x, IReadOnlyList<double> y, TestAlternative alternative)
    {
        RequireDefined(alternative);
        double twoSided = WelchTTestPValue(x, y);
        if (alternative == TestAlternative.TwoSided || double.IsNaN(twoSided))
            return twoSided;
        // The one-sided tail is half the two-sided one on the side of the sign of t, its complement on the other.
        double difference = RMean(x) - RMean(y);
        bool towardsAlternative = alternative == TestAlternative.Greater ? difference > 0 : difference < 0;
        return towardsAlternative ? 0.5 * twoSided : 1 - 0.5 * twoSided;
    }

    /// <summary>
    /// <see cref="WelchTTestPValue(IReadOnlyList{double}, IReadOnlyList{double}, TestAlternative)"/> with a value in
    /// [0, 1] for every input: 1 with fewer than two values in a sample; for essentially constant data 1 for equal
    /// means, otherwise the limit t = ±∞ (0 in the direction of the alternative, 1 against it).
    /// </summary>
    public static double WelchTTestPValueOrLimit(IReadOnlyList<double> x, IReadOnlyList<double> y, TestAlternative alternative)
    {
        RequireDefined(alternative);
        if (alternative == TestAlternative.TwoSided)
            return WelchTTestPValueOrLimit(x, y);
        double p = WelchTTestPValue(x, y, alternative);
        if (!double.IsNaN(p))
            return p;
        if (WelchTTestPValueOrLimit(x, y) != 0.0)
            return 1.0;
        bool greater = RMean(x) > RMean(y);
        return greater == (alternative == TestAlternative.Greater) ? 0.0 : 1.0;
    }

    private static void RequireDefined(TestAlternative alternative)
    {
        if (!Enum.IsDefined(alternative))
            throw new ArgumentOutOfRangeException(nameof(alternative), alternative, "Unknown alternative.");
    }
}
