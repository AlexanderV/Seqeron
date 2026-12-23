namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>Result of <see cref="FitPoissonLogIrls"/>.</summary>
    /// <param name="Coefficients">Coefficients, one per design column; <see cref="double.NaN"/> for an aliased column (R <c>NA</c>).</param>
    /// <param name="FittedValues">Fitted means (R <c>fitted(glm)</c>).</param>
    /// <param name="Deviance">Residual deviance.</param>
    /// <param name="Iterations">IRLS iterations.</param>
    /// <param name="Converged">Whether the deviance criterion was met within the iteration limit.</param>
    public sealed record PoissonGlmFit(double[] Coefficients, double[] FittedValues, double Deviance, int Iterations, bool Converged);

    /// <summary>
    /// Poisson regression with log link and offset: R <c>glm.fit(x, counts, offset = offset, family = poisson())</c> — start
    /// <c>μ = y + 0.1</c>, iteratively reweighted least squares, deviance <c>2·Σ [y·ln(y/μ) − (y − μ)]</c>, stop at
    /// <c>|Δdev|/(|dev| + 0.1) &lt; 1e−8</c> or 25 iterations. As in R an aliased column is left out (coefficient <c>NA</c>).
    /// </summary>
    /// <param name="x">Design matrix (n × p), an intercept as an explicit column.</param>
    /// <param name="counts">Observed counts ≥ 0.</param>
    /// <param name="offset">Offsets on the log scale, e.g. ln(exposure).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The lengths disagree or there are no rows.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative or a value is not finite.</exception>
    public static PoissonGlmFit FitPoissonLogIrls(double[,] x, double[] counts, double[] offset)
    {
        const int maxIterations = 25;
        const double epsilon = 1e-8;
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(counts);
        ArgumentNullException.ThrowIfNull(offset);
        int n = counts.Length, p = x.GetLength(1);
        if (n == 0 || x.GetLength(0) != n || offset.Length != n)
            throw new ArgumentException("The design matrix, counts and offsets must have the same (non-zero) number of rows.", nameof(x));
        if (counts.Any(y => !(y >= 0.0) || double.IsPositiveInfinity(y)))
            throw new ArgumentOutOfRangeException(nameof(counts), "Counts must be finite and ≥ 0.");
        if (offset.Any(o => !double.IsFinite(o)))
            throw new ArgumentOutOfRangeException(nameof(offset), "Offsets must be finite.");

        var eta = counts.Select(y => Math.Log(y + 0.1)).ToArray();
        var mu = eta.Select(InverseLink).ToArray();
        double deviance = Deviance();
        var aliased = new bool[p];
        var beta = new double[p];
        bool converged = false;
        int iteration = 0;
        while (!converged && iteration < maxIterations)
        {
            iteration++;
            var z = new double[n];
            for (int i = 0; i < n; i++)
                z[i] = eta[i] - offset[i] + (counts[i] - mu[i]) / mu[i];
            beta = SolveWeightedLeastSquaresQr(x, z, mu, aliased);
            for (int i = 0; i < n; i++)
            {
                eta[i] = offset[i];
                for (int j = 0; j < p; j++)
                    eta[i] += x[i, j] * beta[j];
                mu[i] = InverseLink(eta[i]);
            }

            double previous = deviance;
            deviance = Deviance();
            converged = Math.Abs(deviance - previous) / (Math.Abs(deviance) + 0.1) < epsilon;
        }

        return new PoissonGlmFit(beta.Select((b, j) => aliased[j] ? double.NaN : b).ToArray(), mu, deviance, iteration, converged);

        static double InverseLink(double e) => Math.Max(Math.Exp(e), DblEpsilon);

        double Deviance()
        {
            double sum = 0;
            for (int i = 0; i < n; i++)
                sum += counts[i] > 0 ? counts[i] * Math.Log(counts[i] / mu[i]) - (counts[i] - mu[i]) : mu[i];
            return 2 * sum;
        }
    }

    /// <summary>R <c>signif(value, digits)</c> (nmath <c>fprec.c</c>): rounds to significant digits, halves to even.</summary>
    /// <param name="value">Any number; zero and non-finite values are returned unchanged.</param>
    /// <param name="digits">Number of digits, 1 to 15.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="digits"/> is out of range.</exception>
    public static double RSignif(double value, int digits)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(digits, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(digits, 15);
        if (value == 0 || !double.IsFinite(value))
            return value;

        const int maxPower = 308;
        int power = digits - 1 - (int)Math.Floor(Math.Log10(Math.Abs(value)));
        if (power <= 0)
        {
            double scale = Math.Pow(10, -power);
            return Math.Round(value / scale, MidpointRounding.ToEven) * scale;
        }

        double extra = 1;
        if (power > maxPower)
        {
            extra = Math.Pow(10, power - maxPower);
            power = maxPower;
        }

        double factor = Math.Pow(10, power);
        return Math.Round(value * factor * extra, MidpointRounding.ToEven) / factor / extra;
    }
}
