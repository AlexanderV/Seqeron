namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// NumPy's discrete samplers (<c>numpy/random/src/distributions/distributions.c</c> and
/// <c>src/legacy/legacy-distributions.c</c>, v2.5.3) over any source of uniform doubles in [0, 1). Fed NumPy's own
/// stream they return NumPy's variates; see <see cref="NumPyRandom"/>.
/// </summary>
public static class NumPyDistributions
{
    // numpy/random/_common.pyx POISSON_LAM_MAX: np.iinfo('l').max - np.sqrt(np.iinfo('l').max) * 10
    private static readonly double MaxPoissonMean = long.MaxValue - (10.0 * Math.Sqrt(long.MaxValue));

    private static readonly double[] LogGammaCoefficients =
    {
        8.333333333333333e-02, -2.777777777777778e-03, 7.936507936507937e-04, -5.952380952380952e-04,
        8.417508417508418e-04, -1.917526917526918e-03, 6.410256410256410e-03, -2.955065359477124e-02,
        1.796443723688307e-01, -1.39243221690590e+00,
    };

    /// <summary>
    /// A Poisson(<paramref name="lambda"/>) variate (<c>random_poisson</c>, used by <c>Generator</c> and
    /// <c>RandomState</c>): products of uniforms (Knuth, TAOCP Vol. 2, §3.4.1) for λ &lt; 10, Hörmann's transformed
    /// rejection PTRS (<i>Insurance: Mathematics and Economics</i> 12, 1993, 39–45) for λ ≥ 10. The product method alone
    /// saturates near λ = 745, where e^(−λ) underflows.
    /// </summary>
    /// <param name="lambda">Mean; 0 returns 0 without consuming a uniform.</param>
    /// <param name="uniform">Source of uniform doubles in [0, 1).</param>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="lambda"/> is negative, not a number, or above 2⁶³ − 10·√2⁶³, where the variate may not fit into
    /// 64 bits (NumPy <c>ValueError: lam value too large</c>).
    /// </exception>
    public static long Poisson(double lambda, Func<double> uniform)
    {
        ArgumentNullException.ThrowIfNull(uniform);
        if (!(lambda >= 0.0 && lambda <= MaxPoissonMean))
        {
            throw new ArgumentOutOfRangeException(
                nameof(lambda), lambda, $"The Poisson mean must be in [0, {MaxPoissonMean:R}].");
        }

        if (lambda == 0.0)
        {
            return 0;
        }

        return lambda < 10.0 ? PoissonByProduct(lambda, uniform) : PoissonByRejection(lambda, uniform);
    }

    /// <summary>
    /// A Binomial(<paramref name="n"/>, <paramref name="p"/>) variate: inversion when n·min(p, 1 − p) ≤ 30, otherwise
    /// BTPE (Kachitvichyanukul and Schmeiser, <i>CACM</i> 31, 1988, 216–222). The expected cost does not grow with n.
    /// </summary>
    /// <param name="n">Number of trials.</param>
    /// <param name="p">Success probability.</param>
    /// <param name="uniform">Source of uniform doubles in [0, 1).</param>
    /// <param name="legacy">
    /// <c>false</c>: <c>Generator.binomial</c>. <c>true</c>: <c>RandomState.binomial</c>, which NumPy freezes at its
    /// 1.16 behaviour: it consumes a uniform also for n = 0 or p = 0, uses e^(n·ln q) instead of e^(n·log1p(−p)), and
    /// keeps two errors of the BTPE acceptance bound (the constant 13680 for 13860 and two added correction terms).
    /// </param>
    /// <exception cref="ArgumentOutOfRangeException">n is negative or p is outside [0, 1].</exception>
    public static long Binomial(long n, double p, Func<double> uniform, bool legacy = false)
    {
        ArgumentNullException.ThrowIfNull(uniform);
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        if (!(p >= 0.0 && p <= 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(p), p, "The probability must be in [0, 1].");
        }

        return BinomialUnchecked(n, p, uniform, legacy);
    }

    /// <summary>
    /// A multinomial draw of <paramref name="n"/> trials (<c>random_multinomial</c>): successive conditional binomials;
    /// the last category receives what is left, whatever its own probability.
    /// </summary>
    /// <param name="n">Number of trials.</param>
    /// <param name="probabilities">Category probabilities; all but the last must sum to at most 1 + 1e−12.</param>
    /// <param name="counts">Receives one count per category.</param>
    /// <param name="uniform">Source of uniform doubles in [0, 1).</param>
    /// <param name="legacy"><c>RandomState.multinomial</c>, which draws its binomials with the legacy sampler.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="n"/> is negative.</exception>
    /// <exception cref="ArgumentException">
    /// No categories, a length mismatch, a probability outside [0, 1], or a sum above 1 (NumPy <c>ValueError</c>).
    /// </exception>
    public static void Multinomial(
        long n, ReadOnlySpan<double> probabilities, Span<long> counts, Func<double> uniform, bool legacy = false)
    {
        ArgumentNullException.ThrowIfNull(uniform);
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        int last = probabilities.Length - 1;
        if (last < 0 || counts.Length != probabilities.Length)
        {
            throw new ArgumentException("There must be one count per category and at least one category.", nameof(counts));
        }

        double sum = 0.0;
        for (int j = 0; j <= last; j++)
        {
            if (!(probabilities[j] >= 0.0 && probabilities[j] <= 1.0))
            {
                throw new ArgumentException("Probabilities must be in [0, 1].", nameof(probabilities));
            }

            sum += j < last ? probabilities[j] : 0.0;
        }

        if (sum > 1.0 + 1e-12)
        {
            throw new ArgumentException("The probabilities must not sum to more than 1.", nameof(probabilities));
        }

        counts.Clear();
        double remainingProbability = 1.0;
        long remaining = n;
        for (int j = 0; j < last; j++)
        {
            // Rounding can put the ratio slightly above 1; the C code passes it on unchecked, and so does this.
            counts[j] = BinomialUnchecked(remaining, probabilities[j] / remainingProbability, uniform, legacy);
            remaining -= counts[j];
            if (remaining <= 0)
            {
                break;
            }

            remainingProbability -= probabilities[j];
        }

        if (remaining > 0)
        {
            counts[last] = remaining;
        }
    }

    private static long PoissonByProduct(double lambda, Func<double> uniform)
    {
        double limit = Math.Exp(-lambda);
        long count = 0;
        double product = uniform();
        while (product > limit)
        {
            count++;
            product *= uniform();
        }

        return count;
    }

    private static long PoissonByRejection(double lambda, Func<double> uniform)
    {
        double logLambda = Math.Log(lambda);
        double b = 0.931 + (2.53 * Math.Sqrt(lambda));
        double a = -0.059 + (0.02483 * b);
        double inverseAlpha = 1.1239 + (1.1328 / (b - 3.4));
        double vr = 0.9277 - (3.6224 / (b - 2));

        while (true)
        {
            double u = uniform() - 0.5;
            double v = uniform();
            double us = 0.5 - Math.Abs(u);
            double candidate = Math.Floor((((2 * a / us) + b) * u) + lambda + 0.43);
            if (us >= 0.07 && v <= vr)
            {
                return (long)candidate;
            }

            if (candidate < 0 || (us < 0.013 && v > us))
            {
                continue;
            }

            if (Math.Log(v) + Math.Log(inverseAlpha) - Math.Log((a / (us * us)) + b)
                <= -lambda + (candidate * logLambda) - LogGamma(candidate + 1))
            {
                return (long)candidate;
            }
        }
    }

    // random_loggam (Zhang and Jin 1996). Its rounding decides borderline acceptances, so no other ln Γ is used here.
    private static double LogGamma(double x)
    {
        if (x is 1.0 or 2.0)
        {
            return 0.0;
        }

        int shift = x < 7.0 ? (int)(7 - x) : 0;
        double x0 = x + shift;
        double x2 = (1.0 / x0) * (1.0 / x0);
        double series = LogGammaCoefficients[9];
        for (int k = 8; k >= 0; k--)
        {
            series *= x2;
            series += LogGammaCoefficients[k];
        }

        double result = (series / x0) + (0.5 * 1.8378770664093453) + ((x0 - 0.5) * Math.Log(x0)) - x0;
        for (int k = 0; k < shift; k++)
        {
            result -= Math.Log(x0 - 1.0);
            x0 -= 1.0;
        }

        return result;
    }

    private static long BinomialUnchecked(long n, double p, Func<double> uniform, bool legacy)
    {
        if (!legacy && (n == 0 || p == 0.0))
        {
            return 0;
        }

        double r = p <= 0.5 ? p : 1.0 - p;
        long y = r * n <= 30.0 ? BinomialByInversion(n, r, uniform, legacy) : BinomialByRejection(n, r, uniform, legacy);
        return p <= 0.5 ? y : n - y;
    }

    // random_binomial_inversion (p ≤ 0.5, n·p ≤ 30): sequential search of the cumulative distribution.
    private static long BinomialByInversion(long n, double p, Func<double> uniform, bool legacy)
    {
        double q = 1.0 - p;
        double qn = Math.Exp(n * (legacy ? Math.Log(q) : StatisticsHelper.Log1P(-p)));
        double np = n * p;
        long bound = (long)Math.Min(n, np + (10.0 * Math.Sqrt((np * q) + 1)));

        long x = 0;
        double px = qn;
        double u = uniform();
        while (u > px)
        {
            x++;
            if (x > bound)
            {
                x = 0;
                px = qn;
                u = uniform();
            }
            else
            {
                u -= px;
                px = ((n - x + 1) * p * px) / (x * q);
            }
        }

        return x;
    }

    // random_binomial_btpe (r ≤ 0.5, n·r > 30): triangle / parallelogram / exponential-tail envelope (steps 10–40) with
    // squeeze and Stirling-corrected acceptance tests (steps 50–52).
    private static long BinomialByRejection(long n, double r, Func<double> uniform, bool legacy)
    {
        double q = 1.0 - r;
        double fm = (n * r) + r;
        long m = (long)Math.Floor(fm);
        double p1 = Math.Floor((2.195 * Math.Sqrt(n * r * q)) - (4.6 * q)) + 0.5;
        double xm = m + 0.5;
        double xl = xm - p1;
        double xr = xm + p1;
        double c = 0.134 + (20.5 / (15.3 + m));
        double a = (fm - xl) / (fm - (xl * r));
        double laml = a * (1.0 + (a / 2.0));
        a = (xr - fm) / (xr * q);
        double lamr = a * (1.0 + (a / 2.0));
        double p2 = p1 * (1.0 + (2.0 * c));
        double p3 = p2 + (c / laml);
        double p4 = p3 + (c / lamr);
        double nrq = n * r * q;

        while (true)
        {
            double u = uniform() * p4;
            double v = uniform();
            long y;
            if (u <= p1)
            {
                return (long)Math.Floor(xm - (p1 * v) + u); // triangular region: immediate accept
            }

            if (u <= p2)
            {
                double x = xl + ((u - p1) / c);
                v = (v * c) + 1.0 - (Math.Abs(m - x + 0.5) / p1);
                if (v > 1.0)
                {
                    continue;
                }

                y = (long)Math.Floor(x);
            }
            else if (u <= p3)
            {
                if (v == 0.0)
                {
                    continue;
                }

                y = (long)Math.Floor(xl + (Math.Log(v) / laml));
                if (y < 0)
                {
                    continue;
                }

                v = v * (u - p2) * laml;
            }
            else
            {
                if (v == 0.0)
                {
                    continue;
                }

                y = (long)Math.Floor(xr - (Math.Log(v) / lamr));
                if (y > n)
                {
                    continue;
                }

                v = v * (u - p3) * lamr;
            }

            long k = Math.Abs(y - m);
            if (k <= 20 || k >= (nrq / 2.0) - 1)
            {
                // Explicit evaluation of f(y)/f(m).
                double s = r / q;
                double g = s * (n + 1);
                double f = 1.0;
                for (long i = m + 1; i <= y; i++)
                {
                    f *= (g / i) - s;
                }

                for (long i = y + 1; i <= m; i++)
                {
                    f /= (g / i) - s;
                }

                if (v <= f)
                {
                    return y;
                }

                continue;
            }

            double rho = (k / nrq) * ((((k * ((k / 3.0) + 0.625)) + 0.16666666666666666) / nrq) + 0.5);
            double t = -(double)k * k / (2 * nrq);
            double logV = Math.Log(v);
            if (logV < t - rho)
            {
                return y;
            }

            if (logV > t + rho)
            {
                continue;
            }

            double x1 = y + 1.0;
            double f1 = m + 1.0;
            double z = n + 1.0 - m;
            double w = n - y + 1.0;
            double bound = (xm * Math.Log(f1 / x1))
                + ((n - m + 0.5) * Math.Log(z / w))
                + ((y - m) * Math.Log(w * r / (x1 * q)));

            // The 1988 paper adds the last two corrections; NumPy subtracts them, except in the frozen legacy sampler.
            bound = legacy
                ? bound + StirlingCorrection(f1, 13680.0) + StirlingCorrection(z, 13680.0)
                    + StirlingCorrection(x1, 13680.0) + StirlingCorrection(w, 13680.0)
                : bound + StirlingCorrection(f1, 13860.0) + StirlingCorrection(z, 13860.0)
                    - StirlingCorrection(x1, 13860.0) - StirlingCorrection(w, 13860.0);
            if (logV <= bound)
            {
                return y;
            }
        }
    }

    private static double StirlingCorrection(double x, double leading)
    {
        double x2 = x * x;
        return (leading - ((462.0 - ((132.0 - ((99.0 - (140.0 / x2)) / x2)) / x2)) / x2)) / x / 166320.0;
    }
}
