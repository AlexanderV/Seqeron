namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Quantile function of the gamma distribution (R <c>qgamma(p, shape, scale = scale)</c>,
    /// <c>scipy.stats.gamma.ppf</c>): the x with P(shape, x/scale) = <paramref name="probability"/>, found by bisection
    /// of the regularised incomplete gamma down to adjacent doubles. The smaller tail is the one compared, so
    /// probabilities near 1 keep their precision. E.g. (0.5, 1.86, 3.38) = 5.203054740714084.
    /// </summary>
    /// <param name="probability">Cumulative probability in (0, 1).</param>
    /// <param name="shape">Shape &gt; 0 (finite).</param>
    /// <param name="scale">Scale &gt; 0 (finite).</param>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static double GammaQuantile(double probability, double shape, double scale = 1.0)
    {
        ThrowIfNotOpenProbability(probability);
        ThrowIfNotFinitePositive(shape, nameof(shape));
        ThrowIfNotFinitePositive(scale, nameof(scale));

        bool IsBelow(double x) => probability <= 0.5
            ? RegularizedGammaP(shape, x) < probability
            : RegularizedGammaQ(shape, x) > 1.0 - probability;

        double low = 0.0, high = Math.Max(shape, 1.0);
        while (IsBelow(high))
        {
            low = high;
            high *= 2.0;
        }

        while (true)
        {
            double middle = low + (high - low) / 2.0;
            if (middle <= low || middle >= high)
                return high * scale;
            if (IsBelow(middle)) low = middle;
            else high = middle;
        }
    }

    /// <summary>
    /// Quantile function of the Poisson distribution (R <c>qpois(p, lambda)</c>, <c>scipy.stats.poisson.ppf</c>): the
    /// smallest k with P(X ≤ k) = Q(k + 1, λ) ≥ <paramref name="probability"/>, by integer bisection.
    /// </summary>
    /// <param name="probability">Cumulative probability in (0, 1).</param>
    /// <param name="lambda">Mean λ ≥ 0 (finite; 0 gives 0).</param>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static long PoissonQuantile(double probability, double lambda)
    {
        ThrowIfNotOpenProbability(probability);
        if (!double.IsFinite(lambda) || lambda < 0.0)
            throw new ArgumentOutOfRangeException(nameof(lambda), lambda, "The mean must be finite and non-negative.");

        // P(X <= k) >= p, evaluated in the smaller tail.
        return SmallestCount(k => probability <= 0.5
            ? RegularizedGammaQ(k + 1.0, lambda) >= probability
            : RegularizedGammaP(k + 1.0, lambda) <= 1.0 - probability, start: 0, step: (long)Math.Sqrt(lambda) + 1);
    }

    /// <summary>
    /// The smallest number of successes k ≥ 1 whose binomial upper tail P(X ≥ k), X ~ Binomial(n, p), is at most
    /// <paramref name="maximumTail"/>: the critical value of the one-sided exact binomial test, and one more than
    /// <c>scipy.stats.binom.ppf(1 − maximumTail, n, p)</c>. Never exceeds n + 1, where the tail is 0.
    /// </summary>
    /// <param name="maximumTail">Largest allowed tail probability, in (0, 1].</param>
    /// <param name="trials">Number of trials n (≥ 0).</param>
    /// <param name="probability">Success probability p in [0, 1].</param>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static long BinomialUpperTailCriticalValue(double maximumTail, long trials, double probability)
    {
        if (!(maximumTail > 0.0 && maximumTail <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(maximumTail), maximumTail, "The tail probability must lie in (0, 1].");
        ArgumentOutOfRangeException.ThrowIfNegative(trials);
        return SmallestCount(k => BinomialUpperTail(k, trials, probability) <= maximumTail, start: 1, step: 1);
    }

    /// <summary>Smallest k ≥ <paramref name="start"/> satisfying a predicate that is false, then true, in k.</summary>
    private static long SmallestCount(Func<long, bool> isReached, long start, long step)
    {
        if (isReached(start))
            return start;

        long low = start, high = start + step; // isReached(low) is false
        while (!isReached(high))
        {
            low = high;
            step *= 2;
            high += step;
        }

        while (high - low > 1)
        {
            long middle = low + (high - low) / 2;
            if (isReached(middle)) high = middle;
            else low = middle;
        }

        return high;
    }

    private static void ThrowIfNotOpenProbability(double probability)
    {
        if (!(probability > 0.0 && probability < 1.0))
            throw new ArgumentOutOfRangeException(nameof(probability), probability, "The probability must lie in (0, 1).");
    }

    private static void ThrowIfNotFinitePositive(double value, string name)
    {
        if (!double.IsFinite(value) || value <= 0.0)
            throw new ArgumentOutOfRangeException(name, value, "The value must be finite and positive.");
    }
}
