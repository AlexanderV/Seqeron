namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Scaled inverse chi-square prior of gene-wise variances (Smyth 2004): prior degrees of freedom d₀ (may be +∞) and prior
    /// variance s₀². (0, 0) when nothing can be estimated; d₀ = 0 means no moderation.
    /// </summary>
    public readonly record struct VariancePrior(double DegreesOfFreedom, double Variance);

    /// <summary>
    /// Empirical Bayes estimate of the variance prior from sample variances s² with d degrees of freedom, under
    /// s² ~ s₀²·F(d, d₀) (Smyth 2004; Phipson et al. 2016), as <c>limma::squeezeVar</c> without covariate and not robust
    /// reports <c>df.prior</c> and <c>var.prior</c>.
    /// </summary>
    /// <remarks>
    /// <para>With e = ln s² − ψ(d/2) + ln(d/2), whose expectation is ln s₀² − ψ(d₀/2) + ln(d₀/2) and whose variance is
    /// ψ′(d/2) + ψ′(d₀/2):</para>
    /// <para><b>All positive d equal</b> (also limma 3.58.1 for every input): moment estimator of Smyth (2004), section 6.2.
    /// ψ′(d₀/2) = var(e) − mean ψ′(d/2); if that is not positive, d₀ = ∞ and s₀² = mean s².</para>
    /// <para><b>Positive d differ</b>: the estimator that <c>?squeezeVar</c> selects by default from limma 3.61.8
    /// (<c>legacy = NULL</c> → <c>fitFDistUnequalDF1</c>): weighted moment estimate of the scale and maximum likelihood for d₀.
    /// Its weights 1/ψ′(d/2), the search d₀ = 2u/(1 − u), u ∈ [0.5, 0.9998] (so d₀ ≥ 2 and finite), and the edge rules
    /// (d &lt; 0.01 ignored; zero variances raised to 10⁻¹² of the median positive one; at least three usable variances of which
    /// two positive, or three positive if any variance was ignored) were measured on the output of limma 4.0.1.</para>
    /// <para>In the moment case, also measured on limma 3.58.1: d ≤ 10⁻¹⁵ is ignored, and variances are raised to at least 10⁻⁵
    /// of their median (of 1 if the median is 0). One usable variance gives (0, that variance).</para>
    /// <para>Variances that are not finite, and degrees of freedom that are not finite, are ignored.</para>
    /// </remarks>
    /// <param name="variances">Sample variances.</param>
    /// <param name="degreesOfFreedom">Their degrees of freedom, in the same order.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The lengths differ.</exception>
    public static VariancePrior EstimateVariancePrior(
        IReadOnlyList<double> variances, IReadOnlyList<double> degreesOfFreedom)
    {
        ArgumentNullException.ThrowIfNull(variances);
        ArgumentNullException.ThrowIfNull(degreesOfFreedom);
        if (variances.Count != degreesOfFreedom.Count)
            throw new ArgumentException("One degrees-of-freedom value per variance is needed.", nameof(degreesOfFreedom));

        double smallest = double.PositiveInfinity, largest = 0.0;
        foreach (double d in degreesOfFreedom)
        {
            if (d > 0 && double.IsFinite(d))
            {
                smallest = Math.Min(smallest, d);
                largest = Math.Max(largest, d);
            }
        }

        if (variances.Count == 1) // limma returns the single variance, whatever its degrees of freedom
            return double.IsFinite(variances[0]) ? new VariancePrior(0, variances[0]) : default;

        return largest > smallest
            ? LikelihoodVariancePrior(variances, degreesOfFreedom)
            : MomentVariancePrior(variances, degreesOfFreedom);
    }

    private static VariancePrior MomentVariancePrior(IReadOnlyList<double> variances, IReadOnlyList<double> degreesOfFreedom)
    {
        const double NegligibleDf = 1e-15, NegativeSlack = -1e-15, RelativeFloor = 1e-5;
        var (s2, df) = Usable(variances, degreesOfFreedom, d => d > NegligibleDf, v => v > NegativeSlack);
        int n = s2.Length;
        if (n == 0)
            return default;
        if (n == 1)
            return new VariancePrior(0, s2[0]);

        double median = Median(s2);
        if (median == 0)
            median = 1;
        for (int i = 0; i < n; i++)
            s2[i] = Math.Max(s2[i], RelativeFloor * median);

        var e = new double[n];
        double mean = 0, samplingVariance = 0;
        for (int i = 0; i < n; i++)
        {
            e[i] = CentredLogVariance(s2[i], df[i]);
            mean += e[i] / n;
            samplingVariance += Trigamma(df[i] / 2) / n;
        }
        double excess = -samplingVariance;
        foreach (double value in e)
            excess += (value - mean) * (value - mean) / (n - 1);

        if (!(excess > 0))
            return new VariancePrior(double.PositiveInfinity, s2.Average());

        double priorDf = 2 * TrigammaInverse(excess);
        return new VariancePrior(priorDf, PriorScale(mean, priorDf));
    }

    private static VariancePrior LikelihoodVariancePrior(IReadOnlyList<double> variances, IReadOnlyList<double> degreesOfFreedom)
    {
        const double SmallestDf = 0.01, ZeroFloor = 1e-12, LowestU = 0.5, HighestU = 0.9998;
        const double SearchTolerance = 0.0001220703125; // 2⁻¹³, the default tolerance of R optimize
        var (s2, df) = Usable(variances, degreesOfFreedom, d => d >= SmallestDf, _ => true);
        int n = s2.Length;
        double[] positive = s2.Where(v => v > 0).ToArray();
        // limma stops, or reports a NaN variance, in these cases.
        if (n < 3 || positive.Length < 2 || (n < variances.Count && positive.Length < 3))
            return default;

        double floor = ZeroFloor * Median(positive);
        double weightedSum = 0, totalWeight = 0;
        for (int i = 0; i < n; i++)
        {
            s2[i] = Math.Max(s2[i], floor);
            double weight = 1 / Trigamma(df[i] / 2);
            weightedSum += weight * CentredLogVariance(s2[i], df[i]);
            totalWeight += weight;
        }
        double mean = weightedSum / totalWeight;

        static double PriorDf(double u) => 2 * u / (1 - u);

        double NegativeLogLikelihood(double u)
        {
            double priorDf = PriorDf(u), scale = PriorScale(mean, priorDf), logScale = Math.Log(scale);
            double sum = 0;
            for (int i = 0; i < n; i++)
                sum -= LogFDensity(s2[i] / scale, df[i], priorDf) - logScale;
            return sum;
        }

        double estimate = PriorDf(ROptimize(NegativeLogLikelihood, LowestU, HighestU, SearchTolerance));
        return new VariancePrior(estimate, PriorScale(mean, estimate));
    }

    private static (double[] Variances, double[] Df) Usable(
        IReadOnlyList<double> variances, IReadOnlyList<double> degreesOfFreedom,
        Func<double, bool> acceptsDf, Func<double, bool> acceptsVariance)
    {
        var keep = Enumerable.Range(0, variances.Count)
            .Where(i => double.IsFinite(variances[i]) && double.IsFinite(degreesOfFreedom[i])
                        && acceptsDf(degreesOfFreedom[i]) && acceptsVariance(variances[i]))
            .ToArray();
        return (Array.ConvertAll(keep, i => variances[i]), Array.ConvertAll(keep, i => degreesOfFreedom[i]));
    }

    private static double CentredLogVariance(double variance, double df)
        => Math.Log(variance) - Digamma(df / 2) + Math.Log(df / 2);

    private static double PriorScale(double meanCentredLog, double priorDf)
        => Math.Exp(meanCentredLog + Digamma(priorDf / 2) - Math.Log(priorDf / 2));

    // ln of the F(d1, d2) density at y > 0 (Abramowitz & Stegun 26.6.1).
    private static double LogFDensity(double y, double d1, double d2)
        => 0.5 * d1 * Math.Log(d1 / d2) + (0.5 * d1 - 1) * Math.Log(y)
           - 0.5 * (d1 + d2) * Log1P(d1 * y / d2) - LogBeta(0.5 * d1, 0.5 * d2);
}
