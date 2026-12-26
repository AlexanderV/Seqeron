namespace Seqeron.Genomics.Infrastructure
{
    /// <summary>
    /// Common statistical functions used across genomics analyzers.
    /// </summary>
    public static partial class StatisticsHelper
    {
        /// <summary>
        /// Solves the square system A·x = b by Gaussian elimination with partial pivoting (Golub &amp; Van Loan,
        /// <i>Matrix Computations</i>, Algorithm 3.4.1). The inputs are not modified.
        /// </summary>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentException">A is not square of the order of b.</exception>
        /// <exception cref="InvalidOperationException">A is singular.</exception>
        public static double[] SolveLinearSystem(double[,] a, double[] b)
        {
            ArgumentNullException.ThrowIfNull(a);
            ArgumentNullException.ThrowIfNull(b);
            int n = b.Length;
            if (a.GetLength(0) != n || a.GetLength(1) != n)
                throw new ArgumentException("The matrix must be square with the order of the right-hand side.", nameof(a));

            var lu = (double[,])a.Clone();
            var x = (double[])b.Clone();
            for (int column = 0; column < n; column++)
            {
                int pivot = column;
                for (int row = column + 1; row < n; row++)
                {
                    if (Math.Abs(lu[row, column]) > Math.Abs(lu[pivot, column]))
                        pivot = row;
                }
                if (lu[pivot, column] == 0)
                    throw new InvalidOperationException("The matrix is singular.");
                if (pivot != column)
                {
                    for (int j = column; j < n; j++)
                        (lu[column, j], lu[pivot, j]) = (lu[pivot, j], lu[column, j]);
                    (x[column], x[pivot]) = (x[pivot], x[column]);
                }

                for (int row = column + 1; row < n; row++)
                {
                    double factor = lu[row, column] / lu[column, column];
                    for (int j = column; j < n; j++)
                        lu[row, j] -= factor * lu[column, j];
                    x[row] -= factor * x[column];
                }
            }

            for (int row = n - 1; row >= 0; row--)
            {
                for (int j = row + 1; j < n; j++)
                    x[row] -= lu[row, j] * x[j];
                x[row] /= lu[row, row];
            }
            return x;
        }

        /// <summary>
        /// Calculates the cumulative distribution function of the standard normal distribution.
        /// </summary>
        public static double NormalCDF(double x)
        {
            return 0.5 * (1 + Erf(x / Math.Sqrt(2)));
        }

        /// <summary>
        /// Error function to double precision (about 1e-16 absolute): the non-alternating series
        /// erf(x) = 2/√π · e<sup>−x²</sup> · Σ<sub>n≥0</sub> 2<sup>n</sup> x<sup>2n+1</sup> / (1·3·5···(2n+1))
        /// (Abramowitz &amp; Stegun 7.1.6), which is stable for every x; |x| ≥ 6 returns ±1.
        /// <see cref="Erf"/> is the 1.5e-7 approximation A&amp;S 7.1.26.
        /// </summary>
        public static double ErfAccurate(double x)
        {
            if (double.IsNaN(x)) return double.NaN;
            double ax = Math.Abs(x);
            if (ax >= 6.0) return Math.Sign(x);
            double term = ax, sum = ax, x2 = ax * ax;
            for (int n = 1; n < 500 && term > 1e-18 * sum; n++)
            {
                term *= 2.0 * x2 / (2 * n + 1);
                sum += term;
            }

            double result = 2.0 / Math.Sqrt(Math.PI) * Math.Exp(-x2) * sum;
            return x < 0 ? -result : result;
        }

        /// <summary>Standard normal CDF through <see cref="ErfAccurate"/> (double precision).</summary>
        public static double NormalCDFAccurate(double x) => 0.5 * (1 + ErfAccurate(x / Math.Sqrt(2)));

        /// <summary>
        /// Standard normal quantile Φ⁻¹(p) (R <c>qnorm(p)</c>, <c>scipy.special.ndtri</c>): Wichura's algorithm AS 241
        /// (PPND16; Applied Statistics 37:477–484, 1988), with the coefficients and branches of R <c>nmath/qnorm.c</c>
        /// for r = √(−ln min(p, 1 − p)) ≤ 27 (every probability ≥ 2.5e−317); below that that file's
        /// asymptotic iteration is used. Relative accuracy ≈ 1e−15.
        /// </summary>
        /// <param name="p">Lower-tail probability in [0, 1]; 0 and 1 give −∞ and +∞.</param>
        /// <returns>The quantile z with Φ(z) = p.</returns>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="p"/> is outside [0, 1] or NaN.</exception>
        public static double NormalQuantile(double p)
        {
            if (!(p >= 0.0 && p <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(p), p, "Probability must be in [0, 1].");
            if (p == 0.0) return double.NegativeInfinity;
            if (p == 1.0) return double.PositiveInfinity;

            double q = p - 0.5;
            double r, value;
            if (Math.Abs(q) <= 0.425)
            {
                r = 0.180625 - q * q;
                return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                        + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                        + 133.14166789178437745) * r + 3.387132872796366608)
                    / (((((((r * 5226.495278852854561 + 28729.085735721942674) * r + 39307.89580009271061) * r
                        + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
                        + 42.313330701600911252) * r + 1.0);
            }

            double logTail = Math.Log(q > 0 ? 1.0 - p : p);
            r = Math.Sqrt(-logTail);
            if (r <= 5.0)
            {
                r -= 1.6;
                value = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                        + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                        + 4.6303378461565452959) * r + 1.42343711074968357734)
                    / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                        + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                        + 2.05319162663775882187) * r + 1.0);
            }
            else if (r <= 27.0)
            {
                r -= 5.0;
                value = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                        + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                        + 5.4637849111641143699) * r + 6.6579046435011037772)
                    / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                        + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                        + 0.59983220655588793769) * r + 1.0);
            }
            else
            {
                // Subnormal tail only (p < 2.5e-317, so r < 27.3): asymptotic quantile (Maechler 2022), R qnorm.c's
                // steps up to xs_5, which apply for 27 < r < 55.
                double s2 = -2.0 * logTail;
                double x2 = s2 - Math.Log(2.0 * Math.PI * s2);
                x2 = s2 - Math.Log(2.0 * Math.PI * x2) - 2.0 / (2.0 + x2);
                x2 = s2 - Math.Log(2.0 * Math.PI * x2) + 2.0 * Log1P(-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2));
                x2 = s2 - Math.Log(2.0 * Math.PI * x2)
                    + 2.0 * Log1P(-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2));
                x2 = s2 - Math.Log(2.0 * Math.PI * x2)
                    + 2.0 * Log1P(-(1.0 - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2));
                value = Math.Sqrt(x2);
            }

            return q < 0.0 ? -value : value;
        }

        /// <summary>
        /// Complementary error function erfc(x) = 1 − erf(x) to double precision, accurate in the tails (relative
        /// error below 1e-14 up to x = 2.5 (the series subtracts from 1; relative 1.2e-11 at 2.5), relative 1e-15 beyond): Maclaurin series for |x| ≤ 2.5, Lentz-type continued
        /// fraction erfc(x) = e<sup>−x²</sup>/√π · 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + …)))) beyond (A&amp;S 7.1.14);
        /// erfc(−x) = 2 − erfc(x). Unlike <c>1 − <see cref="ErfAccurate"/></c> it does not cancel for large x.
        /// </summary>
        public static double Erfc(double x)
        {
            if (double.IsNaN(x)) return double.NaN;
            if (x < 0)
                return 2.0 - Erfc(-x);
            if (x <= 2.5)
            {
                double term = x, sum = x, x2 = x * x;
                for (int n = 1; n < 200; n++)
                {
                    term *= -x2 / n;
                    double add = term / (2 * n + 1);
                    sum += add;
                    if (Math.Abs(add) < 1e-18 * Math.Abs(sum))
                        break;
                }
                return 1.0 - 2.0 / Math.Sqrt(Math.PI) * sum;
            }
            double f = x;
            for (int k = 60; k >= 1; k--)
                f = x + (k / 2.0) / f;
            return Math.Exp(-x * x) / (Math.Sqrt(Math.PI) * f);
        }

        private static readonly double[] LanczosG7Coefficients =
        {
            0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
            12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
        };

        /// <summary>
        /// ln Γ(x) by the Lanczos approximation (g = 7, n = 9; Numerical Recipes / Godfrey coefficients), absolute
        /// error about 1e-15 for x ≥ 0.5, the reflection formula ln Γ(x) = ln(π/|sin πx|) − ln Γ(1 − x) below.
        /// Agrees with <c>scipy.special.gammaln</c> to 1e-12 (absolute or relative). Poles (x = 0, −1, …) give +∞.
        /// </summary>
        public static double LogGamma(double x)
        {
            if (x < 0.5)
                return Math.Log(Math.PI / Math.Abs(Math.Sin(Math.PI * x))) - LogGamma(1 - x);
            x -= 1;
            double a = LanczosG7Coefficients[0];
            double t = x + 7.5;
            for (int i = 1; i < 9; i++)
                a += LanczosG7Coefficients[i] / (x + i);
            return 0.5 * Math.Log(2 * Math.PI) + (x + 0.5) * Math.Log(t) - t + Math.Log(a);
        }

        /// <summary>
        /// R <c>lchoose(n, k)</c> (<c>nmath/choose.c</c>) for integers 0 ≤ n: −ln(n+1) − ln B(n−k+1, k+1) through R's
        /// <c>lbeta</c>, with the exact values for k &lt; 2 and n − k &lt; 2; −∞ when k &lt; 0 or k &gt; n. Accurate to a few
        /// ulps where <see cref="LogChoose"/> loses digits to the cancellation of large log-gamma values.
        /// </summary>
        /// <param name="n">Population size, ≥ 0.</param>
        /// <param name="k">Number chosen.</param>
        public static double LogChooseAccurate(long n, long k)
        {
            if (k < 0 || k > n)
                return double.NegativeInfinity;
            if (n - k < 2)
                k = n - k;
            if (k == 0)
                return 0.0;
            if (k == 1)
                return Math.Log(n);
            return -Math.Log(n + 1.0) - LogBeta(n - k + 1.0, k + 1.0);
        }

        /// <summary>
        /// ln C(n, k) = <see cref="LogGamma"/>(n+1) − LogGamma(k+1) − LogGamma(n−k+1); −∞ when k &lt; 0 or k &gt; n.
        /// </summary>
        public static double LogChoose(long n, long k)
            => k < 0 || k > n
                ? double.NegativeInfinity
                : LogGamma(n + 1.0) - LogGamma(k + 1.0) - LogGamma(n - k + 1.0);

        /// <summary>
        /// ln P(X = k) of the beta-binomial distribution with n trials and shape parameters α, β:
        /// ln C(n, k) + ln B(k+α, n−k+β) − ln B(α, β) (Apache Commons Math <c>BetaBinomialDistribution</c>);
        /// −∞ outside 0..n.
        /// </summary>
        public static double BetaBinomialLogPmf(long k, long n, double alpha, double beta)
            => k < 0 || k > n
                ? double.NegativeInfinity
                : LogChoose(n, k) + LogBeta(k + alpha, n - k + beta) - LogBeta(alpha, beta);

        /// <summary>
        /// Gamma density with the given shape and scale (R <c>dgamma(x, shape, scale = scale)</c>,
        /// <c>scipy.stats.gamma.pdf(x, shape, scale=scale)</c>); 0 for x &lt; 0, and at x = 0 ∞ / 1/scale / 0 for
        /// shape &lt; 1 / = 1 / &gt; 1.
        /// </summary>
        public static double GammaDensity(double x, double shape, double scale)
        {
            if (x < 0) return 0;
            if (x == 0)
            {
                if (shape < 1) return double.PositiveInfinity;
                return shape == 1 ? 1 / scale : 0;
            }

            return Math.Exp((shape - 1) * Math.Log(x) - x / scale - LogGamma(shape) - shape * Math.Log(scale));
        }

        /// <summary>
        /// Normal density N(x; mean, sd) = exp(−((x − mean)/sd)²/2) / (sd·√(2π)) (R <c>dnorm(x, mean, sd)</c>,
        /// <c>scipy.stats.norm.pdf(x, mean, sd)</c>). NaN for sd ≤ 0 or a NaN argument.
        /// </summary>
        public static double NormalPDF(double x, double mean, double sd)
        {
            if (!(sd > 0)) return double.NaN;
            double z = (x - mean) / sd;
            return Math.Exp(-0.5 * z * z) / (sd * Math.Sqrt(2 * Math.PI));
        }

        /// <summary>
        /// ln P(X = k), X ~ NegativeBinomial(size, prob) (number of failures before <paramref name="size"/> successes with
        /// success probability <paramref name="prob"/>; R <c>dnbinom(k, size, prob, log = TRUE)</c>,
        /// <c>scipy.stats.nbinom.logpmf(k, size, prob)</c>): lnΓ(k + size) − lnΓ(k + 1) − lnΓ(size) + size·ln p + k·ln(1 − p).
        /// −∞ for k &lt; 0 or non-integer k; NaN for size ≤ 0 or prob ∉ (0, 1]; prob = 1 puts all mass at k = 0.
        /// Built on <see cref="LogGamma"/> (about 1e-12 agreement with scipy). GenomeScope parameterisation:
        /// size = kcov·j/bias, prob = 1/(1 + bias).
        /// </summary>
        public static double NegativeBinomialLogPmf(double k, double size, double prob)
        {
            if (double.IsNaN(k) || double.IsNaN(size) || double.IsNaN(prob)) return double.NaN;
            if (!(size > 0) || !(prob > 0) || prob > 1) return double.NaN;
            if (k < 0 || k != Math.Floor(k)) return double.NegativeInfinity;
            if (prob == 1) return k == 0 ? 0.0 : double.NegativeInfinity;
            return LogGamma(k + size) - LogGamma(k + 1) - LogGamma(size) + size * Math.Log(prob) + k * Log1P(-prob);
        }

        /// <summary>
        /// P(X = k), X ~ NegativeBinomial(size, mu) in the mean parametrisation: a literal transcription of R's <c>dnbinom(k, size = size, mu = mu)</c>
        /// (nmath <c>dnbinom_mu</c>, R 4.3.3), which GenomeScope's model uses (<c>dnbinom(x, size = kmercov·j/bias, mu = kmercov·j)</c>).
        /// Unlike <see cref="NegativeBinomialLogPmf"/> (lnΓ differences) it stays accurate for a huge <paramref name="size"/> (mu ≪ size, the
        /// near-Poisson regime reached when GenomeScope's optimiser drives <c>bias</c> to 0): <c>size = ∞</c> is the Poisson(mu) limit,
        /// k = 0 uses the exact log form, k &lt; 1e-10·size the Ihaka expansion, otherwise the Loader saddle-point <c>dbinom_raw</c>
        /// (Stirling-error and bd0 terms) times size/(size + k). NaN for size &lt; 0 or mu &lt; 0; 0 for k &lt; 0 or non-integer k
        /// (R warns and returns 0).
        /// </summary>
        public static double NegativeBinomialMuPmf(double k, double size, double mu)
        {
            if (double.IsNaN(k) || double.IsNaN(size) || double.IsNaN(mu)) return double.NaN;
            if (mu < 0 || size < 0) return double.NaN;
            if (Math.Abs(k - Math.Round(k)) > 1e-7 * Math.Max(1.0, Math.Abs(k))) return 0.0; // R_D_nonint_check
            if (k < 0 || double.IsInfinity(k)) return 0.0;
            if (k == 0 && size == 0) return 1.0;
            k = Math.Round(k);
            if (double.IsPositiveInfinity(size))
                return PoissonRaw(k, mu); // limit case: Poisson
            if (k == 0)
                return Math.Exp(size * (size < mu ? Math.Log(size / (size + mu)) : Log1P(-mu / (size + mu))));
            if (k < 1e-10 * size)
            {
                double lp = size < mu ? Math.Log(size / (1 + size / mu)) : Math.Log(mu / (1 + mu / size));
                return Math.Exp(k * lp - mu - LogGamma(k + 1) + Log1P(k * (k - 1) / (2 * size)));
            }

            double pk = size / (size + k);
            return pk * RealBinomialRaw(size, k + size, size / (size + mu), mu / (size + mu));
        }

        // R nmath dpois_raw(x, lambda), non-log: exp(−stirlerr(x) − bd0(x, λ)) / √(2π·x).
        private static double PoissonRaw(double x, double lambda)
        {
            if (lambda == 0) return x == 0 ? 1.0 : 0.0;
            if (double.IsInfinity(lambda)) return 0.0;
            if (x < 0) return 0.0;
            if (x <= lambda * 2.2250738585072014e-308)
                return Math.Exp(-lambda);
            if (lambda < x * 2.2250738585072014e-308)
            {
                if (double.IsInfinity(x)) return 0.0;
                return Math.Exp(-lambda + x * Math.Log(lambda) - LogGamma(x + 1));
            }

            return Math.Exp(-StirlingErrorReal(x) - BinomialDeviance(x, lambda)) / Math.Sqrt(6.283185307179586 * x);
        }

        // R nmath dbinom_raw for real x, n (p + q = 1), non-log result.
        private static double RealBinomialRaw(double x, double n, double p, double q)
        {
            if (p == 0) return x == 0 ? 1.0 : 0.0;
            if (q == 0) return x == n ? 1.0 : 0.0;
            if (x == 0)
            {
                if (n == 0) return 1.0;
                return Math.Exp(p < 0.1 ? -BinomialDeviance(n, n * q) - n * p : n * Math.Log(q));
            }

            if (x == n)
                return Math.Exp(q < 0.1 ? -BinomialDeviance(n, n * p) - n * q : n * Math.Log(p));
            if (x < 0 || x > n) return 0.0;
            double lc = StirlingErrorReal(n) - StirlingErrorReal(x) - StirlingErrorReal(n - x)
                        - BinomialDeviance(x, n * p) - BinomialDeviance(n - x, n * q);
            double lf = Log2Pi + Math.Log(x) + Log1P(-x / n);
            return Math.Exp(lc - 0.5 * lf);
        }

        // R nmath stirlerr(n) for real n > 0: table for multiples of ½ up to 15, lnΓ otherwise below 15, asymptotic series above (the
        // 4.3.3 thresholds 500 / 80 / 35).
        private static readonly double[] StirlingErrorHalves =
        {
            0.0, 0.15342640972002736, 0.08106146679532726, 0.05481412105191765, 0.0413406959554093, 0.03316287351993629,
            0.02767792568499834, 0.023746163656297496, 0.020790672103765093, 0.018488450532673187, 0.016644691189821193,
            0.015134973221917378, 0.013876128823070748, 0.012810465242920227, 0.01189670994589177, 0.011104559758206917,
            0.010411265261972096, 0.009799416126158804, 0.009255462182712733, 0.008768700134139386, 0.00833056343336287,
            0.00793411456431402, 0.007573675487951841, 0.007244554301320383, 0.00694284010720953, 0.006665247032707682,
            0.006408994188004207, 0.006171712263039458, 0.0059513701127588475, 0.0057462165130101155, 0.005554733551962801,
        };

        private static double StirlingErrorReal(double n)
        {
            const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260, S3 = 1.0 / 1680, S4 = 1.0 / 1188;
            if (n <= 15.0)
            {
                double nn2 = n + n;
                if (nn2 == Math.Floor(nn2)) return StirlingErrorHalves[(int)nn2];
                return LogGamma(n + 1.0) - (n + 0.5) * Math.Log(n) + n - LogSqrt2Pi;
            }

            double nn = n * n;
            if (n > 500) return (S0 - S1 / nn) / n;
            if (n > 80) return (S0 - (S1 - S2 / nn) / nn) / n;
            if (n > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
            return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
        }

        /// <summary>
        /// Regularised lower incomplete gamma P(a, x) = γ(a, x)/Γ(a), a &gt; 0 (R <c>pgamma(x, a)</c>,
        /// <c>scipy.special.gammainc</c>): power series for x &lt; a + 1, modified-Lentz continued fraction for Q otherwise
        /// (Numerical Recipes <c>gser</c>/<c>gcf</c>, tolerance 1e-16). Returns 0 for x ≤ 0.
        /// </summary>
        public static double RegularizedGammaP(double a, double x)
        {
            if (x <= 0) return 0;
            if (x < a + 1)
                return Math.Min(1, GammaSeries(a, x));
            return Math.Max(0, 1 - GammaContinuedFraction(a, x));
        }

        /// <summary>
        /// Regularised upper incomplete gamma Q(a, x) = 1 − P(a, x) (<c>scipy.special.gammaincc</c>), computed directly from the
        /// continued fraction for x ≥ a + 1 so the upper tail does not cancel. Returns 1 for x ≤ 0.
        /// </summary>
        public static double RegularizedGammaQ(double a, double x)
        {
            if (x <= 0) return 1;
            if (x < a + 1)
                return Math.Max(0, 1 - Math.Min(1, GammaSeries(a, x)));
            return Math.Min(1, GammaContinuedFraction(a, x));
        }

        /// <summary>P(a, x) series: e<sup>−x</sup>x<sup>a</sup>/Γ(a) · Σ x<sup>n</sup>/(a(a+1)…(a+n)).</summary>
        private static double GammaSeries(double a, double x)
        {
            double lg = LogGamma(a);
            double ap = a, del = 1 / a, sum = del;
            for (int n = 0; n < 10000; n++)
            {
                ap += 1; del *= x / ap; sum += del;
                if (Math.Abs(del) < Math.Abs(sum) * 1e-16) break;
            }

            return sum * Math.Exp(-x + a * Math.Log(x) - lg);
        }

        /// <summary>Q(a, x) continued fraction (modified Lentz), valid for x ≥ a + 1.</summary>
        private static double GammaContinuedFraction(double a, double x)
        {
            double lg = LogGamma(a);
            const double tiny = 1e-300;
            double b = x + 1 - a, c = 1 / tiny, dd = 1 / b, h = dd;
            for (int i = 1; i < 10000; i++)
            {
                double an = -i * (i - a);
                b += 2;
                dd = an * dd + b; if (Math.Abs(dd) < tiny) dd = tiny;
                c = b + an / c; if (Math.Abs(c) < tiny) c = tiny;
                dd = 1 / dd;
                double delta = dd * c;
                h *= delta;
                if (Math.Abs(delta - 1) < 1e-16) break;
            }

            return Math.Exp(-x + a * Math.Log(x) - lg) * h;
        }

        /// <summary>
        /// Calculates the error function using Horner's method.
        /// </summary>
        public static double Erf(double x)
        {
            double a1 = 0.254829592, a2 = -0.284496736, a3 = 1.421413741;
            double a4 = -1.453152027, a5 = 1.061405429, p = 0.3275911;

            int sign = x < 0 ? -1 : 1;
            x = Math.Abs(x);

            double t = 1.0 / (1.0 + p * x);
            double y = 1.0 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * Math.Exp(-x * x);

            return sign * y;
        }

        /// <summary>
        /// Population variance σ² = Σ(xᵢ − μ)² / N (division by N, not the Bessel-corrected N − 1),
        /// for data that form the complete population. Returns 0 for an empty list.
        /// Matches <c>numpy.var(x)</c> (default <c>ddof=0</c>); e.g. {12, 13, 12, 14, 19} → 6.8.
        /// </summary>
        /// <param name="values">The complete population of values.</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        public static double PopulationVariance(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            if (values.Count == 0) return 0;

            double sum = 0;
            for (int i = 0; i < values.Count; i++) sum += values[i];
            double mean = sum / values.Count;

            double sumSq = 0;
            for (int i = 0; i < values.Count; i++)
            {
                double d = values[i] - mean;
                sumSq += d * d;
            }

            return sumSq / values.Count;
        }

        /// <summary>
        /// Sample median with R's <c>median.default</c> convention: the central order statistic for an odd count,
        /// the mean of the two central order statistics for an even count. Returns <see cref="double.NaN"/> when any
        /// value is NaN (R: <c>median(c(1, NaN))</c> is <c>NA</c>). The input is not mutated.
        /// Matches R <c>median</c> and <c>numpy.median</c>; e.g. {0.2, 0.4, 0.6, 0.8} → 0.5, {3, 1, 2} → 2.
        /// </summary>
        /// <param name="values">The values (at least one).</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="values"/> is empty.</exception>
        public static double Median(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            int n = values.Count;
            if (n == 0)
            {
                throw new ArgumentException("The median of an empty set is undefined.", nameof(values));
            }

            var sorted = new double[n];
            for (int i = 0; i < n; i++)
            {
                double v = values[i];
                if (double.IsNaN(v)) return double.NaN;
                sorted[i] = v;
            }

            Array.Sort(sorted);
            int mid = n / 2;
            if (n % 2 == 1) return sorted[mid];

            double lo = sorted[mid - 1], hi = sorted[mid];
            double m = (lo + hi) / 2.0;
            // Overflow guard for two huge finite central values (R's long-double mean does not overflow).
            return double.IsInfinity(m) && double.IsFinite(lo) && double.IsFinite(hi) ? lo / 2.0 + hi / 2.0 : m;
        }

        /// <summary>
        /// Logistic (sigmoid) link <c>1 / (1 + e^−z)</c> (Hastie, Tibshirani &amp; Friedman, <i>The Elements of
        /// Statistical Learning</i> §4.4.1). Equals <c>scipy.special.expit</c> for moderate |z|; saturates to 0 / 1 for
        /// very negative / positive z.
        /// </summary>
        public static double Sigmoid(double z) => 1.0 / (1.0 + Math.Exp(-z));

        /// <summary>
        /// Solves <c>A·x = b</c> for a symmetric positive-definite <paramref name="a"/> by Cholesky decomposition
        /// <c>A = L·Lᵀ</c> (forward then backward substitution). Only the lower triangle of <paramref name="a"/> is read;
        /// the inputs are not mutated. For a matrix that is not positive definite a pivot is not positive and the result
        /// contains NaN (no exception).
        /// </summary>
        /// <param name="a">Symmetric positive-definite matrix (m × m).</param>
        /// <param name="b">Right-hand side (length m).</param>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="a"/> is not m × m for m = <c>b.Length</c>.</exception>
        public static double[] SolveSymmetricPositiveDefinite(double[,] a, double[] b)
        {
            TrySolveSymmetricPositiveDefinite(a, b, 0.0, out var x);
            return x;
        }

        /// <summary>
        /// As <see cref="SolveSymmetricPositiveDefinite"/>, but reports numerical rank deficiency: returns false when a
        /// Cholesky pivot (squared diagonal of L) is not greater than <paramref name="relativePivotTolerance"/> times the
        /// original diagonal entry <c>a[j, j]</c> (or is not finite), i.e. the column is constant / collinear with the
        /// preceding ones (cf. the QR tolerance of R <c>lm.fit</c>). <paramref name="solution"/> is still filled.
        /// </summary>
        public static bool TrySolveSymmetricPositiveDefinite(double[,] a, double[] b, double relativePivotTolerance, out double[] solution)
        {
            ArgumentNullException.ThrowIfNull(a);
            ArgumentNullException.ThrowIfNull(b);
            int m = b.Length;
            if (a.GetLength(0) != m || a.GetLength(1) != m)
                throw new ArgumentException("The matrix must be square with the dimension of the right-hand side.", nameof(a));

            bool acceptable = TryCholesky(a, relativePivotTolerance, out double[,] l);
            var y = new double[m];
            for (int i = 0; i < m; i++)
            {
                double sum = b[i];
                for (int k = 0; k < i; k++) sum -= l[i, k] * y[k];
                y[i] = sum / l[i, i];
            }
            var x = new double[m];
            for (int i = m - 1; i >= 0; i--)
            {
                double sum = y[i];
                for (int k = i + 1; k < m; k++) sum -= l[k, i] * x[k];
                x[i] = sum / l[i, i];
            }
            solution = x;
            return acceptable && x.All(double.IsFinite);
        }

        /// <summary>
        /// Cholesky factor L (lower triangular, A = L·Lᵀ) of a symmetric matrix, of which only the lower triangle is read. Returns
        /// false when a squared diagonal entry of L is not greater than <paramref name="relativePivotTolerance"/> times the
        /// diagonal entry of A: the matrix is not positive definite, or a column depends on the preceding ones.
        /// </summary>
        /// <exception cref="ArgumentNullException"><paramref name="a"/> is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="a"/> is not square.</exception>
        public static bool TryCholesky(double[,] a, double relativePivotTolerance, out double[,] lower)
        {
            ArgumentNullException.ThrowIfNull(a);
            int m = a.GetLength(0);
            if (a.GetLength(1) != m)
                throw new ArgumentException("The matrix must be square.", nameof(a));

            bool acceptable = true;
            var l = new double[m, m];
            for (int i = 0; i < m; i++)
            {
                for (int j = 0; j <= i; j++)
                {
                    double sum = a[i, j];
                    for (int k = 0; k < j; k++) sum -= l[i, k] * l[j, k];
                    if (i == j && !(sum > relativePivotTolerance * a[i, i])) acceptable = false;
                    l[i, j] = i == j ? Math.Sqrt(sum) : sum / l[j, j];
                }
            }

            lower = l;
            return acceptable;
        }

        /// <summary>Result of <see cref="FitLogisticRegressionIrls"/>.</summary>
        /// <param name="Coefficients">Fitted coefficients, one per design-matrix column.</param>
        /// <param name="Deviance">Residual deviance of the final iteration.</param>
        /// <param name="Iterations">Number of IRLS iterations performed.</param>
        /// <param name="Converged">True when the deviance stop rule was met within <c>maxIterations</c>.</param>
        public readonly record struct LogisticRegressionFit(double[] Coefficients, double Deviance, int Iterations, bool Converged);

        private const double DblEpsilon = 2.220446049250313e-16;

        /// <summary>
        /// Binary logistic regression (logit link, unit weights) by iteratively reweighted least squares, a port of
        /// R <c>glm.fit(family = binomial(link = "logit"))</c>: start <c>mustart = (y + 0.5)/2</c>, <c>eta = logit(mu)</c>;
        /// each iteration forms <c>z = eta + (y − mu)/mu.eta</c>, <c>w = mu.eta²/(mu(1 − mu))</c> with
        /// <c>mu.eta = e^−|η|/(1 + e^−|η|)²</c> (DBL_EPSILON when |η| &gt; 30, R <c>logit_mu_eta</c>), solves the weighted least squares <c>z ~ X</c>, sets
        /// <c>eta = Xβ</c>, <c>mu = </c> R <c>logit_linkinv</c> (η clamped at ±30 to ε/(1+ε) and 1/(1+ε)), and computes
        /// <c>dev = Σ −2·ln(mu or 1 − mu)</c>; stops when <c>|dev − devold|/(|dev| + 0.1) &lt; epsilon</c> (R: 1e−8) or
        /// after <c>maxIterations</c> (R: 25). The weighted least squares uses column-scaled normal equations solved by
        /// Cholesky (same solution as R's pivoted QR for a full-rank design). Reference: Nelder &amp; Wedderburn (1972);
        /// McCullagh &amp; Nelder, <i>Generalized Linear Models</i> §2.5; R <c>stats::glm.fit</c>, <c>binomial()</c>.
        /// </summary>
        /// <param name="x">Design matrix (n × p). The caller supplies the intercept as an explicit column of ones.</param>
        /// <param name="y">Binary response (length n); a value &gt; 0.5 counts as 1.</param>
        /// <param name="maxIterations">IRLS iteration limit (R <c>glm.control(maxit)</c>, default 25).</param>
        /// <param name="epsilon">Relative deviance tolerance (R <c>glm.control(epsilon)</c>, default 1e−8).</param>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="x"/> has no rows or its row count differs from <c>y.Length</c>.</exception>
        /// <exception cref="InvalidOperationException">The design matrix is rank-deficient (a constant or collinear column; relative Cholesky pivot tolerance 1e−11).</exception>
        public static LogisticRegressionFit FitLogisticRegressionIrls(double[,] x, double[] y, int maxIterations = 25, double epsilon = 1e-8)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            int n = y.Length;
            if (n == 0 || x.GetLength(0) != n)
                throw new ArgumentException("The design matrix must have one row per response value (and at least one).", nameof(x));
            ArgumentOutOfRangeException.ThrowIfLessThan(maxIterations, 1);

            var start = new double[n];
            for (int i = 0; i < n; i++)
                start[i] = (y[i] + 0.5) / 2.0; // mustart of the binary response (y holds 0/1 up to the > 0.5 rule)

            return IrlsCore(x, y, priorWeights: null, start, mu => LogisticDeviance(y, mu), SolveWeightedLeastSquares,
                maxIterations, epsilon);
        }

        // The R glm.fit iteration shared by the unit-weight binary fit above and FitBinomialLogitIrls (prior weights).
        private static LogisticRegressionFit IrlsCore(
            double[,] x, double[] y, double[]? priorWeights, double[] mustart, Func<double[], double> deviance,
            Func<double[,], double[], double[], double[]> weightedLeastSquares, int maxIterations, double epsilon)
        {
            int n = y.Length, p = x.GetLength(1);
            var mu = mustart;
            var eta = new double[n];
            for (int i = 0; i < n; i++)
                eta[i] = Math.Log(mu[i] / (1 - mu[i]));

            double devOld = deviance(mu);
            var beta = new double[p];
            double dev = devOld;
            bool converged = false;
            int iteration = 0;
            while (iteration < maxIterations)
            {
                iteration++;
                var z = new double[n];
                var w = new double[n];
                for (int i = 0; i < n; i++)
                {
                    // R logit_mu_eta (family.c): DBL_EPSILON for |eta| > 30, else e^eta/(1+e^eta)^2.
                    double t = Math.Exp(-Math.Abs(eta[i]));
                    double muEta = Math.Abs(eta[i]) > 30 ? DblEpsilon : t / ((1 + t) * (1 + t));
                    double variance = mu[i] * (1 - mu[i]);
                    z[i] = eta[i] + (y[i] - mu[i]) / muEta;
                    w[i] = muEta * muEta / variance;
                    if (priorWeights is not null) w[i] *= priorWeights[i];
                }

                beta = weightedLeastSquares(x, z, w);
                for (int i = 0; i < n; i++)
                {
                    double e = 0;
                    for (int j = 0; j < p; j++) e += x[i, j] * beta[j];
                    eta[i] = e;
                    mu[i] = LogitInverse(e);
                }

                dev = deviance(mu);
                if (Math.Abs(dev - devOld) / (Math.Abs(dev) + 0.1) < epsilon) { converged = true; break; }
                devOld = dev;
            }

            return new LogisticRegressionFit(beta, dev, iteration, converged);
        }

        /// <summary>
        /// Ridge (L2)-penalised binary logistic regression (logit link, unit weights). With <c>ridgeLambda = 0</c> this is
        /// exactly <see cref="FitLogisticRegressionIrls"/> (R <c>glm.fit</c> port, same results and rank-deficiency
        /// exception). With <c>ridgeLambda &gt; 0</c> it maximises
        /// <c>ℓ(β)/n − (λ/2)·Σ_{j ≠ interceptColumn} β_j²</c>, where ℓ is the binomial log-likelihood: the column
        /// <paramref name="interceptColumn"/> (the intercept) is NOT penalised, every other column is. This is
        /// Hastie, Tibshirani &amp; Friedman, <i>The Elements of Statistical Learning</i> 2nd ed., §4.4.4 (L2-penalised
        /// logistic regression; Newton–Raphson / IRLS of §4.4.1 with step halving, "step size halving will guarantee
        /// convergence") and equals scikit-learn <c>LogisticRegression(penalty='l2', C = 1/(λ·n), fit_intercept=True)</c>
        /// on the design without the intercept column (sklearn minimises <c>½‖w‖² + C·Σ loss</c> ⇔ maximises
        /// <c>ℓ/n − (1/(2·C·n))‖w‖²</c>, so λ = 1/(C·n)). The objective is strictly concave in the penalised coefficients, so
        /// the optimum is unique (and finite even for separable data or collinear penalised columns). Start θ = 0;
        /// each Newton step <c>(XᵀWX/n + λ·P)·δ = Xᵀ(y − μ)/n − λ·P·β</c> (P = diag(1 except the intercept)) is halved
        /// (≤ 50 times) until the objective does not decrease. Once the predicted gain <c>gradᵀδ</c> is below
        /// 1e−10·(1 + |objective|), objective differences are rounding noise (they would freeze the coefficients about
        /// √ε short of the optimum), so full Newton steps are taken while they keep shrinking. Stops when the largest
        /// coefficient change is &lt; 1e−13, when that step stops shrinking or when no ascent is possible (or after
        /// <paramref name="maxIterations"/>, default 200).
        /// </summary>
        /// <param name="x">Design matrix (n × p), the intercept as an explicit column.</param>
        /// <param name="y">Binary response (length n); a value &gt; 0.5 counts as 1.</param>
        /// <param name="ridgeLambda">Penalty λ ≥ 0 in the objective above (finite).</param>
        /// <param name="interceptColumn">Index of the unpenalised column (default 0); −1 penalises every column.</param>
        /// <param name="maxIterations">Newton iteration limit (default 200).</param>
        /// <returns>The coefficients; <c>Deviance</c> is −2·ℓ (unpenalised) at the solution.</returns>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="x"/> has no rows or its row count differs from <c>y.Length</c>.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="ridgeLambda"/> is negative or not finite; <paramref name="interceptColumn"/> is outside [−1, p).</exception>
        /// <exception cref="InvalidOperationException">The Hessian is singular (λ = 0 with a rank-deficient design, or collinear unpenalised columns).</exception>
        public static LogisticRegressionFit FitLogisticRegressionIrls(double[,] x, double[] y, double ridgeLambda, int interceptColumn = 0, int maxIterations = 200)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            if (!double.IsFinite(ridgeLambda) || ridgeLambda < 0)
                throw new ArgumentOutOfRangeException(nameof(ridgeLambda), ridgeLambda, "The ridge penalty must be finite and non-negative.");
            int n = y.Length, p = x.GetLength(1);
            if (n == 0 || x.GetLength(0) != n)
                throw new ArgumentException("The design matrix must have one row per response value (and at least one).", nameof(x));
            if (interceptColumn < -1 || interceptColumn >= p)
                throw new ArgumentOutOfRangeException(nameof(interceptColumn), interceptColumn, "Must be −1 or a column index of x.");
            ArgumentOutOfRangeException.ThrowIfLessThan(maxIterations, 1);
            if (ridgeLambda == 0)
                return FitLogisticRegressionIrls(x, y);

            double Eta(double[] t, int i)
            {
                double e = 0;
                for (int j = 0; j < p; j++) e += t[j] * x[i, j];
                return e;
            }

            double Log1pExp(double v) => v > 0 ? v + Math.Log(1 + Math.Exp(-v)) : Math.Log(1 + Math.Exp(v));

            double LogLikelihood(double[] t)
            {
                double ll = 0;
                for (int i = 0; i < n; i++)
                {
                    double e = Eta(t, i);
                    ll -= y[i] > 0.5 ? Log1pExp(-e) : Log1pExp(e);
                }
                return ll;
            }

            double Objective(double[] t)
            {
                double pen = 0;
                for (int j = 0; j < p; j++) if (j != interceptColumn) pen += t[j] * t[j];
                return LogLikelihood(t) / n - 0.5 * ridgeLambda * pen;
            }

            var theta = new double[p];
            double current = Objective(theta);
            int iteration = 0;
            bool converged = false;
            double previousNewtonSize = double.PositiveInfinity;
            while (iteration < maxIterations)
            {
                iteration++;
                var grad = new double[p];
                var info = new double[p, p];
                for (int i = 0; i < n; i++)
                {
                    double mu = Sigmoid(Eta(theta, i)), w = mu * (1 - mu), r = (y[i] > 0.5 ? 1.0 : 0.0) - mu;
                    for (int a = 0; a < p; a++)
                    {
                        grad[a] += r * x[i, a] / n;
                        for (int b = 0; b < p; b++) info[a, b] += w * x[i, a] * x[i, b] / n;
                    }
                }
                for (int j = 0; j < p; j++)
                {
                    if (j == interceptColumn) continue;
                    grad[j] -= ridgeLambda * theta[j];
                    info[j, j] += ridgeLambda;
                }

                if (!TrySolveSymmetricPositiveDefinite(info, grad, 0.0, out var step))
                    throw new InvalidOperationException("The penalised logistic Hessian is singular (collinear unpenalised columns).");

                double predictedGain = 0, size = 0;
                for (int a = 0; a < p; a++)
                {
                    predictedGain += grad[a] * step[a];
                    size = Math.Max(size, Math.Abs(step[a]));
                }
                if (predictedGain < 1e-10 * (1 + Math.Abs(current)))
                {
                    // Quadratic-convergence region: the line search cannot resolve the gain, the gradient still can.
                    if (size >= previousNewtonSize) { converged = true; break; } // rounding floor of the gradient
                    previousNewtonSize = size;
                    for (int a = 0; a < p; a++) theta[a] += step[a];
                    current = Objective(theta);
                    if (size < 1e-13) { converged = true; break; }
                    continue;
                }
                previousNewtonSize = double.PositiveInfinity;

                double scale = 1.0, next = double.NegativeInfinity;
                var trial = new double[p];
                for (int h = 0; h < 50; h++)
                {
                    for (int a = 0; a < p; a++) trial[a] = theta[a] + scale * step[a];
                    next = Objective(trial);
                    if (next >= current) break;
                    scale *= 0.5;
                }

                double change = 0;
                for (int a = 0; a < p; a++) change = Math.Max(change, Math.Abs(trial[a] - theta[a]));
                if (next < current) { converged = true; break; } // no ascent possible: optimum to machine precision
                Array.Copy(trial, theta, p);
                current = next;
                if (change < 1e-13) { converged = true; break; }
            }

            return new LogisticRegressionFit(theta, -2 * LogLikelihood(theta), iteration, converged);
        }

        /// <summary>R <c>logit_linkinv</c> (family.c): η &lt; −30 → ε/(1+ε), η &gt; 30 → 1/(1+ε), else e^η/(1+e^η).</summary>
        public static double LogitInverse(double eta)
        {
            double t;
            if (eta < -30) t = DblEpsilon;
            else if (eta > 30) t = 1.0 / DblEpsilon;
            else t = Math.Exp(eta);
            return t / (1 + t);
        }

        private static double LogisticDeviance(double[] y, double[] mu)
        {
            double dev = 0;
            for (int i = 0; i < y.Length; i++)
                dev += y[i] > 0.5 ? -2 * Math.Log(mu[i]) : -2 * Math.Log(1 - mu[i]);
            return dev;
        }

        private static double[] SolveWeightedLeastSquares(double[,] x, double[] z, double[] w)
        {
            int n = z.Length, p = x.GetLength(1);
            var scale = new double[p];
            for (int j = 0; j < p; j++)
            {
                double sumSquares = 0;
                for (int i = 0; i < n; i++) sumSquares += x[i, j] * x[i, j];
                scale[j] = sumSquares > 0 ? Math.Sqrt(sumSquares / n) : 1.0;
            }

            var a = new double[p, p];
            var rhs = new double[p];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < p; j++)
                {
                    double xj = w[i] * x[i, j] / scale[j];
                    for (int k = 0; k <= j; k++) a[j, k] += xj * x[i, k] / scale[k];
                    rhs[j] += xj * z[i];
                }

            for (int j = 0; j < p; j++)
                for (int k = j + 1; k < p; k++) a[j, k] = a[k, j];

            // Rank deficiency (cf. R's QR tol): a constant / collinear column leaves a Cholesky pivot that is not
            // positive relative to the column's original diagonal.
            if (!TrySolveSymmetricPositiveDefinite(a, rhs, 1e-11, out var beta))
                throw new InvalidOperationException("The logistic design matrix is rank-deficient (a column is constant or collinear).");

            for (int j = 0; j < p; j++) beta[j] /= scale[j];
            return beta;
        }

        /// <summary>
        /// Shannon diversity index H′ = −Σ pᵢ·ln pᵢ (natural logarithm) over class counts, pᵢ = cᵢ / Σc; zero counts
        /// contribute nothing (0·ln 0 = 0). Shannon (1948); identical to scikit-bio
        /// <c>skbio.diversity.alpha.shannon(counts, base=math.e)</c> and <c>scipy.stats.entropy(counts)</c>;
        /// e.g. {2, 2} → ln 2, {1, 1, 1, 1} → ln 4, {5} → 0.
        /// </summary>
        /// <param name="counts">Non-negative class counts with a positive total.</param>
        /// <exception cref="ArgumentNullException"><paramref name="counts"/> is null.</exception>
        /// <exception cref="ArgumentException">a count is negative, or the total is 0.</exception>
        public static double ShannonIndex(IReadOnlyList<int> counts)
        {
            ArgumentNullException.ThrowIfNull(counts);
            long total = 0;
            for (int i = 0; i < counts.Count; i++)
            {
                if (counts[i] < 0)
                {
                    throw new ArgumentException($"Counts must be non-negative; got {counts[i]} at index {i}.", nameof(counts));
                }

                total += counts[i];
            }

            if (total == 0)
            {
                throw new ArgumentException("The total count must be positive.", nameof(counts));
            }

            return ShannonEntropyCore(counts, total);
        }

        /// <summary>
        /// Shannon diversity index H′ = −Σ pᵢ·ln pᵢ (natural logarithm) over non-negative real weights, pᵢ = wᵢ / Σw;
        /// zero weights contribute nothing (0·ln 0 = 0). The real-valued counterpart of
        /// <see cref="ShannonIndex(IReadOnlyList{int})"/> (same accumulation), equal to <c>scipy.stats.entropy(weights)</c>
        /// (which normalises its input the same way); e.g. {0.6, 0.3, 0.1} → 0.8979457248567798, {0.5, 0.5} → ln 2.
        /// </summary>
        /// <param name="weights">Non-negative finite weights (proportions, fractions or abundances) with a positive total.</param>
        /// <exception cref="ArgumentNullException"><paramref name="weights"/> is null.</exception>
        /// <exception cref="ArgumentException">a weight is negative, NaN or infinite, or the total is 0.</exception>
        public static double ShannonIndexOfWeights(IReadOnlyList<double> weights)
        {
            ArgumentNullException.ThrowIfNull(weights);
            double total = 0.0;
            for (int i = 0; i < weights.Count; i++)
            {
                double w = weights[i];
                if (!double.IsFinite(w) || w < 0.0)
                {
                    throw new ArgumentException($"Weights must be finite and non-negative; got {w} at index {i}.", nameof(weights));
                }

                total += w;
            }

            if (total <= 0.0 || !double.IsFinite(total))
            {
                throw new ArgumentException("The total weight must be positive and finite.", nameof(weights));
            }

            return ShannonEntropyCore(weights, total);
        }

        // −Σ pᵢ·ln pᵢ with pᵢ = wᵢ / total over validated non-negative values, zeros skipped (shared by ShannonIndex and
        // ShannonIndexOfWeights; an int count converts to double exactly, as the former (double)count / (long) total did).
        private static double ShannonEntropyCore<T>(IReadOnlyList<T> values, double total)
            where T : System.Numerics.INumberBase<T>
        {
            double h = 0.0;
            for (int i = 0; i < values.Count; i++)
            {
                double w = double.CreateTruncating(values[i]);
                if (w == 0.0) continue;
                double p = w / total;
                h -= p * Math.Log(p);
            }

            return h;
        }

        /// <summary>
        /// Binomial upper tail P(X ≥ <paramref name="successes"/>) for X ~ Binomial(<paramref name="trials"/>, <paramref name="p"/>)
        /// — the "sum of binomials" of RSAT <c>RSAT::stats::binomial_boe</c> / <c>sum_of_binomials</c> (van Helden et al. 1998)
        /// and <c>scipy.stats.binom.sf(successes − 1, trials, p)</c>; e.g. (6, 60, 1/256) → 1.4844942103072820e-07.
        /// Evaluated by <see cref="LogBinomialUpperTail"/> (log space), so values below the double range underflow to 0
        /// only at the very end; use <see cref="LogBinomialUpperTail"/> to keep them.
        /// </summary>
        /// <param name="successes">Observed number of successes (any integer; ≤ 0 gives 1, &gt; trials gives 0).</param>
        /// <param name="trials">Number of Bernoulli trials (≥ 0).</param>
        /// <param name="p">Success probability in [0, 1].</param>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="trials"/> &lt; 0 or <paramref name="p"/> outside [0, 1] / NaN.</exception>
        public static double BinomialUpperTail(long successes, long trials, double p)
        {
            if (!(p >= 0.0 && p <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(p), p, "Probability must be in [0, 1].");
            return Math.Exp(LogBinomialUpperTail(successes, trials, p == 0.0 ? double.NegativeInfinity : Math.Log(p)));
        }

        /// <summary>
        /// Two-sided exact binomial test p-value, as R <c>binom.test(successes, trials, probability)$p.value</c>: the total
        /// probability of all outcomes at most as likely as the observed one (relative tolerance 1 + 1e-7).
        /// Example: (7, 10, 0.2) → 8.643584e-04.
        /// </summary>
        /// <param name="successes">Observed successes, in [0, trials].</param>
        /// <param name="trials">Number of trials (≥ 0).</param>
        /// <param name="probability">Success probability under the null, in [0, 1].</param>
        /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
        public static double BinomialTestTwoSidedPValue(long successes, long trials, double probability)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(trials);
            if (successes < 0 || successes > trials)
                throw new ArgumentOutOfRangeException(nameof(successes), successes, "Successes must be in [0, trials].");
            if (!(probability >= 0.0 && probability <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(probability), probability, "Probability must be in [0, 1].");
            if (probability == 0.0) return successes == 0 ? 1.0 : 0.0;
            if (probability == 1.0) return successes == trials ? 1.0 : 0.0;

            double mean = trials * probability;
            if (successes == mean) return 1.0;

            double logLimit = BinomialLogDensity(successes, trials, probability) + Log1P(1e-7);
            if (successes < mean)
            {
                long upperOutcomes = 0;
                for (long i = trials; i >= (long)Math.Ceiling(mean) && BinomialLogDensity(i, trials, probability) <= logLimit; i--)
                    upperOutcomes++;
                return Math.Min(1.0, BinomialUpperTail(trials - successes, trials, 1.0 - probability)
                    + BinomialUpperTail(trials - upperOutcomes + 1, trials, probability));
            }

            long lowerOutcomes = 0;
            for (long i = 0; i <= (long)Math.Floor(mean) && BinomialLogDensity(i, trials, probability) <= logLimit; i++)
                lowerOutcomes++;
            return Math.Min(1.0, BinomialUpperTail(trials - lowerOutcomes + 1, trials, 1.0 - probability)
                + BinomialUpperTail(successes, trials, probability));
        }

        /// <summary>
        /// Pearson chi-square goodness-of-fit p-value of observed counts against equal category probabilities, as R
        /// <c>chisq.test(counts)$p.value</c>: X² = Σ(O − n/k)²/(n/k), upper tail of χ² with k − 1 degrees of freedom.
        /// </summary>
        /// <param name="counts">Observed counts (at least two categories, non-negative, positive total).</param>
        /// <exception cref="ArgumentNullException"><paramref name="counts"/> is null.</exception>
        /// <exception cref="ArgumentException">fewer than two categories, a negative count or a zero total.</exception>
        public static double ChiSquareUniformPValue(IReadOnlyList<long> counts)
        {
            ArgumentNullException.ThrowIfNull(counts);
            if (counts.Count < 2 || counts.Any(c => c < 0) || counts.All(c => c == 0))
                throw new ArgumentException("At least two non-negative counts with a positive total are required.", nameof(counts));

            double expected = counts.Sum(c => (double)c) / counts.Count;
            double statistic = counts.Sum(c => (c - expected) * (c - expected)) / expected;
            return RegularizedGammaQ((counts.Count - 1) / 2.0, statistic / 2.0);
        }

        /// <summary>
        /// One-sample two-sided Kolmogorov–Smirnov p-value of non-negative values against the exponential distribution with
        /// the given rate, as R 4.3 <c>ks.test(values, "pexp", rate)$p.value</c>: the exact distribution of D (Marsaglia, Tsang
        /// &amp; Wang 2003, <i>J. Stat. Softw.</i> 8(18)) for fewer than 100 values without ties, otherwise the Kolmogorov limit.
        /// </summary>
        /// <param name="values">The sample (at least one finite value).</param>
        /// <param name="rate">Rate of the exponential null distribution (&gt; 0, finite).</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">no value, or a value is not finite.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="rate"/> is not a positive finite number.</exception>
        public static double KolmogorovSmirnovExponentialPValue(IReadOnlyList<double> values, double rate)
        {
            ArgumentNullException.ThrowIfNull(values);
            if (values.Count == 0 || values.Any(v => !double.IsFinite(v)))
                throw new ArgumentException("At least one value is required and all values must be finite.", nameof(values));
            if (!(rate > 0.0) || double.IsInfinity(rate))
                throw new ArgumentOutOfRangeException(nameof(rate), rate, "The rate must be positive and finite.");

            double[] sorted = values.ToArray();
            Array.Sort(sorted);
            int n = sorted.Length;
            double statistic = 0.0;
            bool ties = false;
            for (int i = 0; i < n; i++)
            {
                double above = (sorted[i] <= 0.0 ? 0.0 : -ExpM1(-rate * sorted[i])) - ((double)i / n);
                statistic = Math.Max(statistic, Math.Max(above, (1.0 / n) - above));
                ties |= i > 0 && sorted[i] == sorted[i - 1];
            }

            double p = n < ExactKolmogorovSampleLimit && !ties
                ? 1.0 - KolmogorovExactCdf(statistic, n)
                : KolmogorovLimitUpperTail(Math.Sqrt(n) * statistic);
            return Math.Clamp(p, 0.0, 1.0);
        }

        private const int ExactKolmogorovSampleLimit = 100;

        /// <summary>P(D_n &lt; d), Marsaglia, Tsang &amp; Wang (2003): n!/n^n times the centre element of H^n.</summary>
        private static double KolmogorovExactCdf(double d, int n)
        {
            int k = (int)(n * d) + 1;
            int size = (2 * k) - 1;
            double h = k - (n * d);
            var matrix = new double[size, size];
            for (int i = 0; i < size; i++)
            {
                for (int j = 0; j < size; j++)
                    matrix[i, j] = i - j + 1 < 0 ? 0.0 : 1.0;
            }

            for (int i = 0; i < size; i++)
            {
                matrix[i, 0] -= Math.Pow(h, i + 1);
                matrix[size - 1, i] -= Math.Pow(h, size - i);
            }

            matrix[size - 1, 0] += (2 * h) - 1 > 0 ? Math.Pow((2 * h) - 1, size) : 0.0;
            for (int i = 0; i < size; i++)
            {
                for (int j = 0; j < size; j++)
                {
                    for (int g = 2; g <= i - j + 1; g++)
                        matrix[i, j] /= g;
                }
            }

            // The rows are advanced one step at a time together with n!/n^n, so neither overflows for n < 100.
            var row = new double[size];
            row[k - 1] = 1.0;
            for (int step = 1; step <= n; step++)
            {
                var next = new double[size];
                for (int j = 0; j < size; j++)
                {
                    double sum = 0.0;
                    for (int i = 0; i < size; i++)
                        sum += row[i] * matrix[i, j];
                    next[j] = sum * step / n;
                }

                row = next;
            }

            return row[k - 1];
        }

        /// <summary>Upper tail of the Kolmogorov limit distribution, 2·Σ(−1)^(k−1)·exp(−2k²x²).</summary>
        private static double KolmogorovLimitUpperTail(double x)
        {
            if (x <= 0.0) return 1.0;
            if (x < 1.0)
            {
                // Jacobi-theta form of the CDF, which converges fast for small x.
                double cdf = 0.0;
                for (int k = 1; k <= 19; k += 2)
                    cdf += Math.Exp(-k * k * Math.PI * Math.PI / (8.0 * x * x));
                return 1.0 - (cdf * Math.Sqrt(2.0 * Math.PI) / x);
            }

            double tail = 0.0;
            for (int k = 1; k <= 10; k++)
                tail += (k % 2 == 1 ? 2.0 : -2.0) * Math.Exp(-2.0 * k * k * x * x);
            return tail;
        }

        /// <summary>
        /// Benjamini–Hochberg FDR-adjusted p-values (the "BH step-up" adjustment of
        /// Benjamini &amp; Hochberg 1995; R <c>p.adjust(p, "BH")</c>,
        /// <c>scipy.stats.false_discovery_control(p, method="bh")</c>): with the m p-values sorted ascending,
        /// q(i) = min over j ≥ i of min(1, m·p(j)/j). The result is returned in the input order; tied p-values
        /// receive the same adjusted value. A hypothesis is rejected at false-discovery rate α iff q ≤ α.
        /// </summary>
        /// <param name="pValues">Raw p-values, each in [0, 1].</param>
        /// <param name="ignoreNaN">When true, NaN marks a hypothesis that was not tested (R's <c>NA</c>): it stays NaN and is
        /// not counted in m. By default NaN is rejected.</param>
        /// <returns>Adjusted p-values (same length and order as <paramref name="pValues"/>).</returns>
        /// <exception cref="ArgumentOutOfRangeException">A p-value is outside [0, 1], or NaN without
        /// <paramref name="ignoreNaN"/>.</exception>
        public static double[] BenjaminiHochbergAdjust(IReadOnlyList<double> pValues, bool ignoreNaN = false)
        {
            ArgumentNullException.ThrowIfNull(pValues);
            var adjusted = new double[pValues.Count];
            Array.Fill(adjusted, double.NaN);
            var tested = new List<int>(pValues.Count);
            for (int i = 0; i < pValues.Count; i++)
            {
                if (ignoreNaN && double.IsNaN(pValues[i]))
                    continue;
                if (!(pValues[i] >= 0.0 && pValues[i] <= 1.0))
                    throw new ArgumentOutOfRangeException(nameof(pValues), pValues[i], "p-values must be in [0, 1].");
                tested.Add(i);
            }

            int m = tested.Count;
            var order = tested.OrderBy(i => pValues[i]).ToArray();
            double runningMin = 1.0;
            for (int rank = m; rank >= 1; rank--)
            {
                int idx = order[rank - 1];
                runningMin = Math.Min(runningMin, pValues[idx] * m / rank);
                adjusted[idx] = runningMin;
            }
            return adjusted;
        }

        /// <summary>
        /// Natural logarithm of the hypergeometric probability of a 2×2 contingency table with cells
        /// <c>[[a, b], [c, d]]</c> under fixed margins:
        /// ln[(a+b)!(c+d)!(a+c)!(b+d)! / (a! b! c! d! n!)], n = a+b+c+d (Fisher 1922, 1935). Each ln k! is the
        /// O(1) Stirling-error form (<see cref="LogFactorial"/>), so the cost does not depend on the counts.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
        public static double LogFisherTableProbability(long a, long b, long c, long d)
        {
            if (a < 0 || b < 0 || c < 0 || d < 0)
                throw new ArgumentOutOfRangeException(nameof(a), "Contingency-table cells must be non-negative.");
            long n = a + b + c + d;
            return LogFactorial(a + b) + LogFactorial(c + d) + LogFactorial(a + c) + LogFactorial(b + d)
                 - LogFactorial(a) - LogFactorial(b) - LogFactorial(c) - LogFactorial(d) - LogFactorial(n);
        }

        /// <summary>
        /// Hypergeometric probability of a single 2×2 table <c>[[a, b], [c, d]]</c> with fixed margins (see
        /// <see cref="LogFisherTableProbability"/>); 1 for the empty table.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
        public static double FisherTableProbability(long a, long b, long c, long d)
            => Math.Exp(LogFisherTableProbability(a, b, c, d));

        /// <summary>
        /// Two-sided Fisher's exact test p-value of the 2×2 table <c>[[a, b], [c, d]]</c> (odds-ratio 1, no
        /// confidence interval): the sum of the hypergeometric probabilities of every table with the observed margins
        /// whose probability does not exceed that of the observed table by more than the relative tolerance 1e−7.
        /// Equals R <c>fisher.test(matrix(c(a, c, b, d), 2))$p.value</c> and <c>scipy.stats.fisher_exact(..)</c> (and
        /// methylKit <c>fast.fisher</c>, a cut-down <c>fisher.test</c>), which use the same <c>relErr = 1 + 10^-7</c> rule.
        /// Cost is O(min(a+b, a+c, …)) — one table per admissible top-left cell, each probability O(1).
        /// </summary>
        /// <returns>The p-value in [0, 1]; 1 when a row or column total is 0 (only one table exists) or the table is empty.</returns>
        /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
        public static double FisherExactTwoSidedPValue(long a, long b, long c, long d)
            => FisherExactTwoSidedCore(a, b, c, d, null);

        /// <summary>
        /// <see cref="FisherExactTwoSidedPValue(long, long, long, long)"/> with another tie rule: the tables summed
        /// are those with ln P ≤ <paramref name="logTieThreshold"/>(ln P<sub>obs</sub>) (GATK's
        /// <c>FisherExactTest</c> uses <c>lnP_obs * (1 − 10e-7)</c>).
        /// </summary>
        /// <param name="a">Cell (row 1, column 1), ≥ 0.</param>
        /// <param name="b">Cell (row 1, column 2), ≥ 0.</param>
        /// <param name="c">Cell (row 2, column 1), ≥ 0.</param>
        /// <param name="d">Cell (row 2, column 2), ≥ 0.</param>
        /// <param name="logTieThreshold">Maps ln P<sub>obs</sub> to the largest ln P still summed.</param>
        /// <returns>The p-value in [0, 1]; 1 when only one table has the observed margins.</returns>
        /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
        /// <exception cref="ArgumentNullException"><paramref name="logTieThreshold"/> is null.</exception>
        public static double FisherExactTwoSidedPValue(long a, long b, long c, long d, Func<double, double> logTieThreshold)
        {
            ArgumentNullException.ThrowIfNull(logTieThreshold);
            return FisherExactTwoSidedCore(a, b, c, d, logTieThreshold);
        }

        // The one two-sided enumeration; logTieThreshold == null selects R's relative-error tie rule.
        private static double FisherExactTwoSidedCore(long a, long b, long c, long d, Func<double, double>? logTieThreshold)
        {
            if (a < 0 || b < 0 || c < 0 || d < 0)
                throw new ArgumentOutOfRangeException(nameof(a), "Contingency-table cells must be non-negative.");

            long row1 = a + b, row2 = c + d, col1 = a + c;
            long lo = Math.Max(0, col1 - row2);
            long hi = Math.Min(row1, col1);
            if (hi <= lo)
                return 1.0; // single admissible table (zero margin or empty table)

            // R: logdc = dhyper(support, m, n, k, log = TRUE); d = exp(logdc - max); d / sum(d);
            // p = sum(d[d <= d[x - lo + 1] * (1 + 1e-7)]).
            int count = checked((int)(hi - lo + 1));
            var logPmf = new double[count];
            double max = double.NegativeInfinity;
            for (int i = 0; i < count; i++)
            {
                long x = lo + i;
                logPmf[i] = LogFisherTableProbability(x, row1 - x, col1 - x, row2 - (col1 - x));
                if (logPmf[i] > max)
                    max = logPmf[i];
            }

            int observedIndex = (int)(a - lo);
            double? logThreshold = logTieThreshold?.Invoke(logPmf[observedIndex]);

            var weight = new double[count];
            for (int i = 0; i < count; i++)
                weight[i] = Math.Exp(logPmf[i] - max);

            // R sums in an 80-bit accumulator (sum(d), sum(d[mask])); reproduced exactly (ExtendedPrecisionSum). The tail
            // is divided by the total once, so a tail covering every table is exactly 1 (SLIM compares p < lambda up
            // to lambda = 1: 1 - 2^-52 would change the pi0 estimate).
            double total = ExtendedPrecisionSum(weight);

            const double RelativeTolerance = 1.0 + 1e-7;
            double observed = weight[observedIndex] * RelativeTolerance;
            var tail = new List<double>(count);
            for (int i = 0; i < count; i++)
            {
                if (logThreshold is { } limit ? logPmf[i] <= limit : weight[i] <= observed)
                    tail.Add(weight[i]);
            }

            double sum = ExtendedPrecisionSum(System.Runtime.InteropServices.CollectionsMarshal.AsSpan(tail)) / total;

            return Math.Min(1.0, sum);
        }

        /// <summary>
        /// SLIM q-values (Wang, Tuominen &amp; Tsai 2011, "SLIM: a sliding linear model for estimating the proportion of
        /// true null hypotheses in datasets with dependence structures", Bioinformatics 27:225–231) as used by
        /// methylKit <c>p.adjusted(p, "SLIM")</c> (its default multiple-testing method): the proportion of true nulls
        /// π0 is estimated by <see cref="SlimPi0"/> and q_i = π0 · m · p_(i) / i made monotone from the largest p
        /// (<c>QValuesfun</c>), i.e. π0 times the Benjamini–Hochberg adjustment (<see cref="BenjaminiHochbergAdjust"/>).
        /// </summary>
        /// <remarks>
        /// The estimate is meaningful for many tests only (methylKit applies it genome-wide): with a handful of
        /// p-values the sliding-window slopes are 0 and π0 = 0, so q = 0 for every test — the reference behaviour,
        /// reproduced here. The result is clamped to [0, 1] (the reference may return −1e−50 from a −1e−50 slope).
        /// </remarks>
        /// <param name="pValues">Raw p-values in [0, 1].</param>
        /// <returns>q-values in the order of <paramref name="pValues"/>.</returns>
        /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
        public static double[] SlimQValues(IReadOnlyList<double> pValues)
        {
            double[] bh = BenjaminiHochbergAdjust(pValues);
            if (bh.Length == 0)
                return bh;

            double pi0 = SlimPi0(pValues);
            for (int i = 0; i < bh.Length; i++)
                bh[i] = Math.Clamp(pi0 * bh[i], 0.0, 1.0);
            return bh;
        }

        /// <summary>
        /// SLIM estimate of π0 (methylKit <c>SLIMfunc(rawp, STA = 0.1, Divi = 10, Pz = 0.05, B = 100)$pi0_Est</c>; Wang,
        /// Tuominen &amp; Tsai 2011): the slopes of the cumulative p-value distribution γ(λ) = #{p &lt; λ}/m, fitted by least
        /// squares on <paramref name="divisions"/> sliding λ-segments of [<paramref name="start"/>, 1] (11 points each),
        /// give π0 candidates; the candidate is the <c>q</c>-quantile (R type 7) of the slopes for q = 0.01, 0.02, …, 0.99 and the
        /// q whose BH-type selection rate #{q-value &lt; π0·Pz/(1−(1−Pz)π0)}/m best matches the observed #{p ≤ Pz}/m is kept.
        /// </summary>
        /// <param name="pValues">Raw p-values in [0, 1] (at least one).</param>
        /// <param name="start">λ1 (methylKit STA, default 0.1).</param>
        /// <param name="divisions">Number of λ segments (methylKit Divi, default 10).</param>
        /// <param name="pz">Maximum p-value of the alternative tests (methylKit Pz, default 0.05).</param>
        /// <param name="quantilePoints">Number of quantile points B (methylKit B, default 100; the grid is seq(0.01, 0.99, 1/B)).</param>
        /// <returns>π0 estimate, ≤ 1 (may be marginally negative on degenerate input, as in the reference).</returns>
        /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1]; or a parameter is out of range.</exception>
        /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
        public static double SlimPi0(IReadOnlyList<double> pValues, double start = 0.1, int divisions = 10,
            double pz = 0.05, int quantilePoints = 100)
        {
            ArgumentNullException.ThrowIfNull(pValues);
            if (pValues.Count == 0)
                throw new ArgumentException("At least one p-value is required.", nameof(pValues));
            if (!(start >= 0.0 && start < 1.0))
                throw new ArgumentOutOfRangeException(nameof(start), start, "start must be in [0, 1).");
            ArgumentOutOfRangeException.ThrowIfLessThan(divisions, 1);
            if (!(pz > 0.0 && pz < 1.0))
                throw new ArgumentOutOfRangeException(nameof(pz), pz, "pz must be in (0, 1).");
            if (quantilePoints <= 1)
                quantilePoints = 100; // SLIMfunc: if (B <= 1) B = 100

            int m = pValues.Count;
            for (int i = 0; i < m; i++)
            {
                if (!(pValues[i] >= 0.0 && pValues[i] <= 1.0))
                    throw new ArgumentOutOfRangeException(nameof(pValues), pValues[i], "p-values must be in [0, 1].");
            }

            var sorted = new double[m];
            for (int i = 0; i < m; i++)
                sorted[i] = pValues[i];
            Array.Sort(sorted);

            // f1(cutoff) = #{p < cutoff} / m — strict inequality, via the sorted copy.
            double Gamma(double cutoff)
            {
                int lo = 0, hi = m;
                while (lo < hi)
                {
                    int mid = (lo + hi) >>> 1;
                    if (sorted[mid] < cutoff) lo = mid + 1; else hi = mid;
                }
                return (double)lo / m;
            }

            // Sliding linear model: slope of gamma ~ lambda on 11 points per segment (R: seq(cutoff - itv, cutoff, itv / 10)).
            double itv = (1 - start) / divisions;
            var slopes = new double[divisions];
            for (int i = 1; i <= divisions; i++)
            {
                double cutoff = start + ((double)i / divisions) * (1 - start);
                const int Points = 11;
                double by = itv / 10;
                double sx = 0, sy = 0;
                var xs = new double[Points];
                var ys = new double[Points];
                for (int k = 0; k < Points; k++)
                {
                    xs[k] = (cutoff - itv) + k * by;
                    ys[k] = Gamma(xs[k]);
                    sx += xs[k];
                    sy += ys[k];
                }
                double mx = sx / Points, my = sy / Points, sxy = 0, sxx = 0;
                for (int k = 0; k < Points; k++)
                {
                    sxy += (xs[k] - mx) * (ys[k] - my);
                    sxx += (xs[k] - mx) * (xs[k] - mx);
                }
                slopes[i - 1] = sxy / sxx;
            }

            // Search the quantile grid seq(0.01, 0.99, 1/B) (R seq: from + (0:n) * by, n = floor((to - from)/by + 1e-10)).
            double bStep = 1.0 / quantilePoints;
            int gridCount = (int)((0.99 - 0.01) / bStep + 1e-10) + 1;
            double observedAlt = 0;
            for (int i = 0; i < m; i++)
                if (sorted[i] <= pz) observedAlt++;
            observedAlt /= m;

            double bestAbsDiff = double.PositiveInfinity;
            double bestPi0 = 1.0;
            for (int g = 0; g < gridCount; g++)
            {
                double quantilePoint = Math.Min(0.01 + g * bStep, 0.99);
                double pi0 = Math.Min(SampleQuantileType7(slopes, quantilePoint), 1.0);
                double maxFdr = pz * pi0 / (1 - (1 - pz) * pi0);

                // QValuesfun(sorted p, pi0): pi0 * m * p_(i) / i, reverse cumulative minimum; count q < maxFdr.
                double running = double.PositiveInfinity;
                int selected = 0;
                for (int i = m; i >= 1; i--)
                {
                    running = Math.Min(running, pi0 * m * sorted[i - 1] / i);
                    if (running < maxFdr) selected++;
                }

                double absDiff = Math.Abs(observedAlt - (double)selected / m);
                if (absDiff < bestAbsDiff) // which.min: first minimum
                {
                    bestAbsDiff = absDiff;
                    bestPi0 = pi0;
                }
            }

            return Math.Min(1.0, bestPi0);
        }

        /// <summary>
        /// Natural logarithm of the binomial upper tail ln P(X ≥ <paramref name="successes"/>), X ~ Binomial(n, p), with the
        /// success probability given as <paramref name="logP"/> = ln p (so p may be far below the double range, e.g. the
        /// expected frequency 4^−k of a long oligonucleotide). Equals <c>scipy.stats.binom.logsf(successes − 1, n, p)</c>.
        /// </summary>
        /// <remarks>
        /// Each probability mass term is computed with Loader's saddle-point expansion (C. Loader 2000, "Fast and accurate
        /// computation of binomial probabilities"; the <c>dbinom_raw</c>/<c>stirlerr</c>/<c>bd0</c> algorithm of R nmath),
        /// which is accurate to a few ulps for any n. The tail is summed from the first term outward with the exact
        /// ratio recurrence P(x+1)/P(x) = (n − x)/(x + 1) · p/q until the terms no longer change the sum (the same stopping
        /// rule as RSAT <c>sum_of_binomials</c>). When the requested tail contains the mean (successes ≤ n·p) the
        /// complementary lower tail is summed instead, P(X ≥ s) = 1 − P(X ≤ s − 1), which is then ≥ ~½ and has no
        /// cancellation problem.
        /// </remarks>
        /// <param name="successes">Observed number of successes.</param>
        /// <param name="trials">Number of trials (≥ 0).</param>
        /// <param name="logP">ln p, in [−∞, 0]; −∞ means p = 0.</param>
        /// <returns>ln P(X ≥ successes), in [−∞, 0].</returns>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="trials"/> &lt; 0 or <paramref name="logP"/> &gt; 0 / NaN.</exception>
        public static double LogBinomialUpperTail(long successes, long trials, double logP)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(trials);
            if (double.IsNaN(logP) || logP > 0.0)
                throw new ArgumentOutOfRangeException(nameof(logP), logP, "ln p must be in [-inf, 0].");

            if (successes <= 0) return 0.0;
            if (successes > trials) return double.NegativeInfinity;
            if (double.IsNegativeInfinity(logP)) return double.NegativeInfinity; // p = 0: X ≡ 0
            if (logP == 0.0) return 0.0;                                         // p = 1: X ≡ n ≥ successes

            double p = Math.Exp(logP);
            double q = -ExpM1(logP);           // 1 − p without cancellation
            double logQ = Math.Log(q);
            double mean = trials * p;

            if (successes > mean)
            {
                // Right tail: terms decrease monotonically from x = successes.
                double logFirst = LogBinomialPmf(successes, trials, logP, p, logQ);
                double pOverQ = Math.Exp(logP - logQ);
                double sum = 1.0, term = 1.0;
                for (long x = successes; x < trials; x++)
                {
                    term *= (trials - x) / (x + 1.0) * pOverQ;
                    double next = sum + term;
                    if (next == sum) break;
                    sum = next;
                }
                return logFirst + Math.Log(sum);
            }
            else
            {
                // The tail contains the mean: 1 − P(X ≤ successes − 1), lower terms decrease from x = successes − 1.
                long start = successes - 1;
                double logFirst = LogBinomialPmf(start, trials, logP, p, logQ);
                double qOverP = Math.Exp(logQ - logP);   // ≤ n here, since n·p ≥ successes ≥ 1
                double sum = 1.0, term = 1.0;
                for (long x = start; x > 0; x--)
                {
                    term *= x / (trials - x + 1.0) * qOverP;
                    double next = sum + term;
                    if (next == sum) break;
                    sum = next;
                }
                double lower = Math.Exp(logFirst + Math.Log(sum));
                return lower >= 1.0 ? double.NegativeInfinity : Log1P(-lower);
            }
        }

        /// <summary>
        /// ln P(<paramref name="from"/> ≤ X ≤ <paramref name="to"/>) for X ~ Poisson(<paramref name="lambda"/>) — RSAT
        /// <c>RSAT::stats::sum_of_poisson($lambda, $from, $to)</c> (used by <c>oligo-analysis -calibN</c> with the right tail
        /// from occ to the number of positions); equals <c>log(scipy.stats.poisson.cdf(to, λ) − poisson.cdf(from − 1, λ))</c>
        /// without cancellation. Terms ln P(x) = −λ + x·ln λ − ln x! (exact log-factorial), summed outward from the end of the
        /// range nearest the mode with the ratio recurrence P(x + 1) = P(x)·λ/(x + 1) until the sum stops changing; a range
        /// that contains the mode is 1 − P(X &lt; from) − P(X &gt; to).
        /// </summary>
        /// <param name="from">Lower bound (values &lt; 0 are treated as 0).</param>
        /// <param name="to">Upper bound (inclusive).</param>
        /// <param name="lambda">Mean, finite and &gt; 0.</param>
        /// <returns>ln probability in [−∞, 0] (−∞ for an empty range).</returns>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="lambda"/> is not finite and positive.</exception>
        public static double LogPoissonRangeProbability(long from, long to, double lambda)
        {
            if (!(lambda > 0) || double.IsPositiveInfinity(lambda))
                throw new ArgumentOutOfRangeException(nameof(lambda), lambda, "The Poisson mean must be finite and positive.");
            double logLambda = Math.Log(lambda);
            long mode = Math.Max(0L, (long)Math.Ceiling(lambda - 1));
            return LogDiscreteRangeSum(Math.Max(0L, from), to, mode,
                x => -lambda + x * logLambda - LogFactorial(x),
                x => lambda / (x + 1.0));
        }

        /// <summary>
        /// ln P(<paramref name="from"/> ≤ X ≤ <paramref name="to"/>) for the negative binomial with the given mean m and
        /// variance v &gt; m, parameterised as RSAT <c>RSAT::stats::sum_of_negbin2</c>: p = v/m − 1, k = m/p, q = 1 + p,
        /// P(X = x) = C(k + x − 1, x)·p^x / q^(k + x) (= <c>scipy.stats.nbinom(k, 1/q)</c>). Terms follow RSAT's recurrence
        /// ln P(0) = −k·ln q, ln P(x) = ln P(x − 1) + ln p + ln(k + x − 1) − ln q − ln x; summed as in
        /// <see cref="LogPoissonRangeProbability"/>. RSAT rounds every term to 5 significant digits (<c>LogToEng</c>); the
        /// exact sum is returned here.
        /// </summary>
        /// <param name="from">Lower bound (values &lt; 0 are treated as 0).</param>
        /// <param name="to">Upper bound (inclusive).</param>
        /// <param name="mean">Mean m, finite and &gt; 0.</param>
        /// <param name="variance">Variance v, finite and &gt; m.</param>
        /// <exception cref="ArgumentOutOfRangeException">m ≤ 0, v ≤ m, or a non-finite parameter (RSAT <c>negbin2</c> checks).</exception>
        public static double LogNegativeBinomialRangeProbability(long from, long to, double mean, double variance)
        {
            if (!(mean > 0) || double.IsPositiveInfinity(mean))
                throw new ArgumentOutOfRangeException(nameof(mean), mean, "The mean must be finite and strictly positive.");
            if (!(variance > mean) || double.IsPositiveInfinity(variance))
                throw new ArgumentOutOfRangeException(nameof(variance), variance, "The variance must be finite and greater than the mean.");
            double p = variance / mean - 1;
            double k = mean / p;
            double q = 1 + p;
            double logP = Math.Log(p), logQ = Math.Log(q);
            double theta = p / q;
            double crossing = (k * theta - 1) / (1 - theta);
            long mode = crossing <= 0 ? 0 : (long)Math.Ceiling(crossing);
            return LogDiscreteRangeSum(Math.Max(0L, from), to, mode,
                x =>
                {
                    double log = -logQ * k;
                    for (long i = 1; i <= x; i++)
                        log += logP + Math.Log(k + i - 1) - logQ - Math.Log(i);
                    return log;
                },
                x => (k + x) / (x + 1.0) * theta);
        }

        // ln Σ_{x=from}^{to} P(x) for a unimodal pmf: non-decreasing below mode, non-increasing from mode on, with
        // ratioUp(x) = P(x + 1)/P(x). Each partial sum runs away from the mode so that the terms decrease.
        private static double LogDiscreteRangeSum(long from, long to, long mode, Func<long, double> logPmf, Func<long, double> ratioUp)
        {
            if (from > to) return double.NegativeInfinity;
            if (from == 0 && to == long.MaxValue) return 0.0;

            // Σ_{x=start}^{end} running upward (terms non-increasing for start ≥ mode).
            double Upward(long start, long end)
            {
                double first = logPmf(start), sum = 1.0, term = 1.0;
                for (long x = start; x < end; x++)
                {
                    term *= ratioUp(x);
                    double next = sum + term;
                    if (next == sum) break;
                    sum = next;
                }
                return first + Math.Log(sum);
            }

            // Σ_{x=end}^{start} running downward (terms non-increasing for start ≤ mode).
            double Downward(long start, long end)
            {
                double first = logPmf(start), sum = 1.0, term = 1.0;
                for (long x = start; x > end; x--)
                {
                    term /= ratioUp(x - 1);
                    double next = sum + term;
                    if (next == sum) break;
                    sum = next;
                }
                return first + Math.Log(sum);
            }

            if (from == 0)
            {
                // 1 − P(X > to), never above 1.
                if (to < mode) return Downward(to, 0);
                return Log1P(-Math.Exp(Upward(to + 1, long.MaxValue)));
            }
            if (from >= mode) return Upward(from, to);
            if (to <= mode) return Downward(to, from);

            double lower = from == 0 ? 0.0 : Math.Exp(Downward(from - 1, 0));
            double upper = to == long.MaxValue ? 0.0 : Math.Exp(Upward(to + 1, long.MaxValue));
            return Log1P(-(lower + upper));
        }

        /// <summary>
        /// ln(1 + x) without cancellation for small |x| (Goldberg 1991, "What every computer scientist should know about
        /// floating-point arithmetic", Theorem 4). <c>double.LogP1</c> evaluates ln(x + 1) directly and returns 0 for
        /// x = 1e−20; this returns 1e−20 (= numpy.log1p).
        /// </summary>
        public static double Log1P(double x)
        {
            double u = 1.0 + x;
            return u == 1.0 ? x : Math.Log(u) * x / (u - 1.0);
        }

        /// <summary>
        /// ln(eᵃ + eᵇ) without overflow (numpy <c>logaddexp</c>): max + ln(e^(a−max) + e^(b−max)); when either argument is
        /// −∞ (probability 0) the other is returned exactly, so ln 0 + ln 0 = −∞ (never NaN). As numpy's
        /// <c>npy_logaddexp</c> (numpy/_core/src/npymath/npy_math_internal.h.src), equal arguments give a + ln 2 — so
        /// logaddexp(+∞, +∞) = +∞ — and a +∞ argument gives +∞; NaN propagates.
        /// </summary>
        public static double LogAddExp(double a, double b)
        {
            if (a == b) return a + Math.Log(2.0); // handles infinities of the same sign (numpy); bit-identical for finite a
            if (double.IsNegativeInfinity(a)) return b;
            if (double.IsNegativeInfinity(b)) return a;
            double max = Math.Max(a, b);
            if (double.IsPositiveInfinity(max)) return max; // (+∞, finite): never ∞ − ∞ = NaN
            return max + Math.Log(Math.Exp(a - max) + Math.Exp(b - max));
        }

        /// <summary>
        /// eˣ − 1 without cancellation for small |x| (W. Kahan's expm1 identity). <c>double.ExpM1</c> evaluates eˣ − 1
        /// directly and returns 0 for x = 1e−20; this returns 1e−20 (= numpy.expm1).
        /// </summary>
        public static double ExpM1(double x)
        {
            double u = Math.Exp(x);
            if (u == 1.0) return x;
            double um1 = u - 1.0;
            if (um1 == -1.0 || double.IsPositiveInfinity(u)) return um1;
            return um1 * x / Math.Log(u);
        }

        /// <summary>
        /// Digamma function ψ(x) = d/dx ln Γ(x) for x &gt; 0: upward recurrence ψ(x) = ψ(x + 1) − 1/x until x ≥ 10, then
        /// the asymptotic expansion ψ(x) ~ ln x − 1/(2x) − Σ_{k≥1} B_{2k} / (2k·x^{2k}) (Abramowitz &amp; Stegun 6.3.18)
        /// through B₁₄ (next term &lt; 5e−17 at x = 10). Agrees with <c>scipy.special.digamma</c> / mpmath to ≈ 1e−15
        /// absolute; e.g. ψ(1) = −γ = −0.5772156649015329, ψ(½) = −γ − 2 ln 2.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="x"/> is not a finite positive number.</exception>
        public static double Digamma(double x)
        {
            if (!(x > 0) || double.IsPositiveInfinity(x))
                throw new ArgumentOutOfRangeException(nameof(x), x, "Digamma is implemented for finite x > 0.");

            double result = 0.0;
            while (x < 10.0)
            {
                result -= 1.0 / x;
                x += 1.0;
            }

            double inv2 = 1.0 / (x * x);
            // Σ B_{2k}/(2k) x^{-2k}, k = 1..7: 1/12, −1/120, 1/252, −1/240, 1/132, −691/32760, 1/12.
            double series = inv2 * (1.0 / 12 - inv2 * (1.0 / 120 - inv2 * (1.0 / 252 - inv2 * (1.0 / 240
                - inv2 * (1.0 / 132 - inv2 * (691.0 / 32760 - inv2 / 12))))));
            return result + Math.Log(x) - 0.5 / x - series;
        }

        /// <summary>
        /// ln[Γ(<paramref name="count"/> + <paramref name="size"/>)/(Γ(<paramref name="size"/>)·<paramref name="size"/>^count)], for
        /// an integer count Σ ln(1 + i/size), i &lt; count: the count-dependent factor of the negative binomial likelihood. For a
        /// large size (nearly Poisson data) Stirling's formula is arranged so that the terms of order size cancel exactly; the
        /// difference of two log-gammas would lose the result.
        /// </summary>
        /// <param name="count">Non-negative count.</param>
        /// <param name="size">Positive size (1/dispersion).</param>
        public static double LogRisingFactorialRatio(double count, double size)
        {
            if (size < 10.0)
                return LogGamma(count + size) - LogGamma(size) - count * Math.Log(size);

            return (size + count - 0.5) * Log1P(count / size) - count + LogGammaCorrection(size + count) - LogGammaCorrection(size);
        }

        /// <summary>
        /// Trigamma function ψ′(x) = d²/dx² ln Γ(x) for x &gt; 0: upward recurrence ψ′(x) = ψ′(x + 1) + 1/x² until x ≥ 10,
        /// then the asymptotic expansion 1/x + 1/(2x²) + Σ B₂ₖ/x²ᵏ⁺¹ (Abramowitz &amp; Stegun 6.4.6, 6.4.12) through B₁₄.
        /// Agrees with <c>scipy.special.polygamma(1, x)</c> to 1e−14 relative; ψ′(1) = π²/6.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="x"/> is not a finite positive number.</exception>
        public static double Trigamma(double x)
        {
            ValidatePolygammaArgument(x);
            double result = 0.0;
            for (; x < 10.0; x += 1.0)
                result += 1.0 / (x * x);

            double inv = 1.0 / x, inv2 = inv * inv;
            double series = inv2 * (1.0 / 6 - inv2 * (1.0 / 30 - inv2 * (1.0 / 42 - inv2 * (1.0 / 30
                - inv2 * (5.0 / 66 - inv2 * (691.0 / 2730 - inv2 * 7.0 / 6))))));
            return result + inv * (1.0 + 0.5 * inv + series);
        }

        /// <summary>
        /// Tetragamma function ψ″(x) for x &gt; 0: recurrence ψ″(x) = ψ″(x + 1) − 2/x³ and the asymptotic expansion
        /// (Abramowitz &amp; Stegun 6.4.6, 6.4.13). Agrees with <c>scipy.special.polygamma(2, x)</c> to 1e−13 relative.
        /// </summary>
        private static double Tetragamma(double x)
        {
            double result = 0.0;
            for (; x < 10.0; x += 1.0)
                result -= 2.0 / (x * x * x);

            double inv = 1.0 / x, inv2 = inv * inv;
            double series = inv2 * (1.0 / 2 - inv2 * (1.0 / 6 - inv2 * (1.0 / 6 - inv2 * (3.0 / 10
                - inv2 * (5.0 / 6 - inv2 * (691.0 / 210 - inv2 * 35.0 / 2))))));
            return result - inv2 * (1.0 + inv + series);
        }

        /// <summary>
        /// Solves ψ′(y) = <paramref name="x"/> for y &gt; 0 by the monotonically convergent Newton iteration of Smyth (2004),
        /// Stat Appl Genet Mol Biol 3:3, Appendix: y₀ = ½ + 1/x, δ = ψ′(y)·(1 − ψ′(y)/x)/ψ″(y); 1/√x for x &gt; 10⁷ and 1/x
        /// for x &lt; 10⁻⁶.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="x"/> is not a finite positive number.</exception>
        public static double TrigammaInverse(double x)
        {
            ValidatePolygammaArgument(x);
            if (x > 1e7) return 1.0 / Math.Sqrt(x);
            if (x < 1e-6) return 1.0 / x;

            double y = 0.5 + 1.0 / x;
            for (int i = 0; i < 50; i++)
            {
                double tri = Trigamma(y);
                double step = tri * (1.0 - tri / x) / Tetragamma(y);
                y += step;
                if (-step / y < 1e-8) break;
            }

            return y;
        }

        private static void ValidatePolygammaArgument(double x)
        {
            if (!(x > 0) || double.IsPositiveInfinity(x))
                throw new ArgumentOutOfRangeException(nameof(x), x, "The argument must be a finite positive number.");
        }

        /// <summary>
        /// Upper tail P(X ≥ <paramref name="x"/>) of the hypergeometric distribution: X is the number of successes among
        /// <paramref name="draws"/> items drawn without replacement from <paramref name="populationSize"/> items of which
        /// <paramref name="populationSuccesses"/> are successes (one-sided Fisher exact test; R
        /// <c>phyper(x − 1, M, N − M, n, lower.tail = FALSE)</c>, <c>scipy.stats.hypergeom.sf(x − 1, N, M, n)</c>).
        /// </summary>
        /// <remarks>
        /// The largest term comes from Loader's (2000) saddle-point binomial pmf (as R's <c>dhyper</c>), the others from the
        /// ratio of neighbouring terms, summed away from the mode, so small tails keep their relative accuracy. E.g. N = 100,
        /// M = 20, n = 10, x = 5 ⇒ 0.025464546427043.
        /// </remarks>
        /// <exception cref="ArgumentOutOfRangeException">A count is negative or exceeds the population size.</exception>
        public static double HypergeometricUpperTail(long x, long populationSize, long populationSuccesses, long draws)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(populationSize);
            ThrowIfOutside(populationSuccesses, populationSize, nameof(populationSuccesses));
            ThrowIfOutside(draws, populationSize, nameof(draws));

            long failures = populationSize - populationSuccesses;
            long smallest = Math.Max(0, draws - failures);
            if (x <= smallest) return 1.0;
            if (x > Math.Min(draws, populationSuccesses)) return 0.0;

            // With p = n/N, P(X = k) = b(k; M, p)·b(n − k; N − M, p)/b(n; N, p); 0 < p < 1 here because x > smallest.
            double p = (double)draws / populationSize;
            double logP = Math.Log(p), logQ = Math.Log((double)(populationSize - draws) / populationSize);
            double logDenominator = LogBinomialPmf(draws, populationSize, logP, p, logQ);
            long mode = (long)Math.Floor((draws + 1.0) * (populationSuccesses + 1.0) / (populationSize + 2.0));

            double logTail = LogDiscreteRangeSum(x, long.MaxValue, mode,
                k => LogBinomialPmf(k, populationSuccesses, logP, p, logQ)
                     + LogBinomialPmf(draws - k, failures, logP, p, logQ) - logDenominator,
                k => (double)(populationSuccesses - k) * (draws - k) / ((k + 1.0) * (failures - draws + k + 1.0)));
            return Math.Min(1.0, Math.Exp(logTail));
        }

        private static void ThrowIfOutside(long value, long populationSize, string name)
        {
            if (value < 0 || value > populationSize)
                throw new ArgumentOutOfRangeException(name, value, $"Must lie in [0, {populationSize}].");
        }

        /// <summary>
        /// Pearson product-moment correlation r of two samples (two-pass, clamped to [−1, 1] as R <c>cor</c> and
        /// <c>scipy.stats.pearsonr</c>). <see cref="double.NaN"/> when it is undefined: fewer than two values, a sample whose
        /// values are all equal, or a NaN value.
        /// </summary>
        /// <exception cref="ArgumentNullException">A sample is null.</exception>
        /// <exception cref="ArgumentException">The samples differ in length.</exception>
        public static double PearsonCorrelation(IReadOnlyList<double> x, IReadOnlyList<double> y)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            if (x.Count != y.Count)
                throw new ArgumentException($"The samples must have the same length; got {x.Count} and {y.Count}.", nameof(y));
            // Tested on the values: the rounded mean of a constant sample can differ from the constant.
            if (x.Count < 2 || AllEqual(x) || AllEqual(y))
                return double.NaN;

            double meanX = RMean(x), meanY = RMean(y);
            double sxy = 0, sxx = 0, syy = 0;
            for (int i = 0; i < x.Count; i++)
            {
                double dx = x[i] - meanX, dy = y[i] - meanY;
                sxy += dx * dy;
                sxx += dx * dx;
                syy += dy * dy;
            }

            double product = sxx * syy;
            double r = double.IsNormal(product) ? sxy / Math.Sqrt(product) : sxy / Math.Sqrt(sxx) / Math.Sqrt(syy);
            return Math.Clamp(r, -1.0, 1.0);
        }

        private static bool AllEqual(IReadOnlyList<double> values)
        {
            for (int i = 1; i < values.Count; i++)
            {
                if (values[i] != values[0]) return false;
            }

            return true;
        }

        /// <summary>
        /// LOWESS smoother of Cleveland (1979), J Am Stat Assoc 74:829: at every point a line is fitted by least squares with
        /// tricube weights to its <paramref name="span"/>·n nearest neighbours, then refitted
        /// <paramref name="robustIterations"/> times with bisquare weights of the residuals. Equals R
        /// <c>lowess(x, y, f = span, iter = robustIterations, delta = 0)$y</c>.
        /// </summary>
        /// <param name="x">Abscissae in ascending order.</param>
        /// <param name="y">Ordinates.</param>
        /// <param name="span">Fraction of the points used in each local fit, in (0, 1].</param>
        /// <param name="robustIterations">Number of robust refits (≥ 0).</param>
        /// <exception cref="ArgumentNullException"><paramref name="x"/> or <paramref name="y"/> is null.</exception>
        /// <exception cref="ArgumentException">Different lengths, or <paramref name="x"/> is not ascending.</exception>
        public static double[] Lowess(IReadOnlyList<double> x, IReadOnlyList<double> y, double span = 2.0 / 3, int robustIterations = 3)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            if (x.Count != y.Count)
                throw new ArgumentException("x and y must have the same length.", nameof(y));
            if (!(span > 0 && span <= 1))
                throw new ArgumentOutOfRangeException(nameof(span), span, "The span must lie in (0, 1].");
            ArgumentOutOfRangeException.ThrowIfNegative(robustIterations);
            for (int i = 1; i < x.Count; i++)
            {
                if (!(x[i] >= x[i - 1]))
                    throw new ArgumentException("x must be in ascending order.", nameof(x));
            }

            int n = x.Count;
            if (n < 2) return y.ToArray();

            int neighbours = Math.Clamp((int)(span * n + 1e-7), 2, n);
            var fitted = new double[n];
            var robustness = new double[n];
            Array.Fill(robustness, 1.0);
            for (int refitsLeft = robustIterations; refitsLeft >= 0; refitsLeft--)
            {
                for (int i = 0, left = 0; i < n; i++)
                {
                    while (left + neighbours < n && x[i] - x[left] > x[left + neighbours] - x[i])
                        left++;
                    fitted[i] = LocalLinearFit(x, y, robustness, i, left, left + neighbours - 1);
                }

                if (refitsLeft == 0 || !UpdateBisquareWeights(y, fitted, robustness))
                    break;
            }

            return fitted;
        }

        // Tricube- and robustness-weighted straight line through the neighbours of x[i], evaluated at x[i].
        private static double LocalLinearFit(
            IReadOnlyList<double> x, IReadOnlyList<double> y, double[] robustness, int i, int left, int right)
        {
            double at = x[i], range = x[^1] - x[0];
            double bandwidth = Math.Max(at - x[left], x[right] - at);
            var weights = new List<double>(right - left + 1);
            double total = 0;
            // Points tied with the farthest neighbour lie outside 0.999·bandwidth, so the scan may stop at the first one.
            for (int j = left; j < x.Count; j++)
            {
                double distance = Math.Abs(x[j] - at);
                if (distance > 0.999 * bandwidth)
                {
                    if (x[j] > at) break;
                    weights.Add(0);
                    continue;
                }

                double tricube = distance > 0.001 * bandwidth ? Math.Pow(1 - Math.Pow(distance / bandwidth, 3), 3) : 1.0;
                weights.Add(tricube * robustness[j]);
                total += weights[^1];
            }

            if (total <= 0) return y[i];

            double mean = 0;
            for (int k = 0; k < weights.Count; k++) mean += weights[k] / total * x[left + k];
            double spread = 0;
            for (int k = 0; k < weights.Count; k++) spread += weights[k] / total * Math.Pow(x[left + k] - mean, 2);
            double slope = bandwidth > 0 && Math.Sqrt(spread) > 0.001 * range ? (at - mean) / spread : 0;

            double fit = 0;
            for (int k = 0; k < weights.Count; k++)
                fit += weights[k] / total * (1 + slope * (x[left + k] - mean)) * y[left + k];
            return fit;
        }

        // Bisquare weights with scale 6·median|residual|; false when the fit is already exact.
        private static bool UpdateBisquareWeights(IReadOnlyList<double> y, double[] fitted, double[] robustness)
        {
            int n = fitted.Length;
            var residuals = new double[n];
            for (int i = 0; i < n; i++) residuals[i] = Math.Abs(y[i] - fitted[i]);
            double scale = 6 * Median(residuals);
            if (scale < 1e-7 * residuals.Average()) return false;

            for (int i = 0; i < n; i++)
            {
                double u = residuals[i] / scale;
                robustness[i] = u switch { <= 0.001 => 1.0, <= 0.999 => Math.Pow(1 - u * u, 2), _ => 0.0 };
            }

            return true;
        }

        /// <summary>
        /// Regularized incomplete beta function I_x(a, b) = B(x; a, b) / B(a, b) (R <c>pbeta(x, a, b)</c>,
        /// <c>scipy.special.betainc(a, b, x)</c>), for a, b &gt; 0 and x ∈ [0, 1]. Evaluated by the modified-Lentz continued
        /// fraction (Press et al., <i>Numerical Recipes</i> 3rd ed. §6.4, <c>betacf</c>) on the side
        /// x &lt; (a + 1)/(a + b + 2), else through I_x(a, b) = 1 − I_{1−x}(b, a); the prefactor xᵃ(1 − x)ᵇ/B(a, b) uses
        /// R's <c>lbeta</c> (nmath/lbeta.c: Stirling-correction form for large arguments), or TOMS 708 <c>brcomp</c>'s
        /// large-parameter form when a, b ≥ 8; the continued fraction runs in double-double arithmetic. Agrees with R 4.3.3
        /// <c>pbeta</c> to ≤ 9e−15 relative in 90 % and ≤ 1.5e−13 in all of a 300-case sweep (a, b ∈ [0.01, 3·10⁴];
        /// Evidence ONCO-ASCAT-001 §F39).
        /// </summary>
        /// <param name="x">Upper integration limit, in [0, 1].</param>
        /// <param name="a">Shape a &gt; 0 (finite).</param>
        /// <param name="b">Shape b &gt; 0 (finite).</param>
        /// <exception cref="ArgumentOutOfRangeException">x ∉ [0, 1] or a shape is not a finite positive number.</exception>
        public static double RegularizedIncompleteBeta(double x, double a, double b)
        {
            if (!(x >= 0.0 && x <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(x), x, "x must lie in [0, 1].");
            ValidateBetaShape(a, nameof(a));
            ValidateBetaShape(b, nameof(b));
            return RegularizedIncompleteBetaCore(new DoubleDouble(x), DoubleDouble.Sum(1.0, -x), Math.Log(x), Log1P(-x), a, b);
        }

        /// <summary>
        /// Cumulative distribution function of Student's t distribution with <paramref name="degreesOfFreedom"/> degrees
        /// of freedom (R <c>pt(t, df)</c>, <c>scipy.stats.t.cdf</c>): with q = t²/ν, P(T ≤ t) = ½·I_{1/(1+q)}(ν/2, ½) for
        /// t &lt; 0 and 1 − ½·I_{1/(1+q)}(ν/2, ½) for t ≥ 0 (Abramowitz &amp; Stegun 26.7.1 / 26.5.27; R nmath/pt.c), with
        /// 1/(1+q) and q/(1+q) formed in double-double. Agrees with R 4.3.3 <c>pt</c> to ≤ 2e−14 relative for
        /// probabilities above 1e−30 and ≤ 2e−13 in the far tail (400-case sweep, ν ∈ [1, 3·10⁵]); for ν &gt; 4·10⁵ R switches
        /// to a normal approximation, this keeps the exact form.
        /// </summary>
        /// <param name="t">The quantile (±∞ allowed: 0 / 1).</param>
        /// <param name="degreesOfFreedom">ν &gt; 0 (finite; non-integer allowed).</param>
        /// <exception cref="ArgumentOutOfRangeException">ν is not a finite positive number, or t is NaN.</exception>
        public static double StudentTCdf(double t, double degreesOfFreedom)
        {
            if (double.IsNaN(t))
                throw new ArgumentOutOfRangeException(nameof(t), t, "t must not be NaN.");
            ValidateBetaShape(degreesOfFreedom, nameof(degreesOfFreedom));
            double halfTail = 0.5 * StudentTTwoSidedTail(t, degreesOfFreedom);
            return t < 0.0 ? halfTail : 1.0 - halfTail;
        }

        /// <summary>
        /// Quantile function of Student's t distribution (R <c>qt(p, df)</c>, <c>scipy.stats.t.ppf</c>): the t with
        /// P(T ≤ t) = <paramref name="probability"/>, found by bisection of the two-sided tail P(|T| &gt; t) down to
        /// adjacent doubles. E.g. qt(0.975, 1) = 12.706204736174694, qt(0.975, 9) = 2.262157162798205 (R 4.3.3).
        /// </summary>
        /// <param name="probability">Cumulative probability in (0, 1).</param>
        /// <param name="degreesOfFreedom">ν &gt; 0 (finite; non-integer allowed).</param>
        /// <exception cref="ArgumentOutOfRangeException">p ∉ (0, 1), or ν is not a finite positive number.</exception>
        public static double StudentTQuantile(double probability, double degreesOfFreedom)
        {
            if (!(probability > 0.0 && probability < 1.0))
                throw new ArgumentOutOfRangeException(nameof(probability), probability, "The probability must lie in (0, 1).");
            ValidateBetaShape(degreesOfFreedom, nameof(degreesOfFreedom));
            if (probability == 0.5)
                return 0.0;

            double tail = 2.0 * Math.Min(probability, 1.0 - probability);
            double low = 0.0, high = 1.0;
            while (StudentTTwoSidedTail(high, degreesOfFreedom) > tail)
            {
                low = high;
                high *= 2.0;
                if (double.IsPositiveInfinity(high))
                    break; // the quantile exceeds the double range
            }

            while (true)
            {
                double middle = low + (high - low) / 2.0;
                if (middle <= low || middle >= high)
                    break;
                if (StudentTTwoSidedTail(middle, degreesOfFreedom) > tail) low = middle;
                else high = middle;
            }

            return probability < 0.5 ? -high : high;
        }

        /// <summary>
        /// Quantile function of the F distribution (R <c>qf(p, df1, df2)</c>): f = ν₂·x/(ν₁·(1 − x)) where x solves
        /// I_x(ν₁/2, ν₂/2) = <paramref name="probability"/> (Abramowitz &amp; Stegun 26.6.2), found by bisection down to adjacent
        /// doubles. The smaller of x and 1 − x is the unknown, so neither loses digits. E.g. qf(0.99, 2, 4) = 18.
        /// </summary>
        /// <param name="probability">Cumulative probability in (0, 1).</param>
        /// <param name="numeratorDf">ν₁ &gt; 0.</param>
        /// <param name="denominatorDf">ν₂ &gt; 0.</param>
        /// <exception cref="ArgumentOutOfRangeException">p ∉ (0, 1), or a number of degrees of freedom is not finite and positive.</exception>
        public static double FQuantile(double probability, double numeratorDf, double denominatorDf)
        {
            if (!(probability > 0.0 && probability < 1.0))
                throw new ArgumentOutOfRangeException(nameof(probability), probability, "The probability must lie in (0, 1).");
            ValidateBetaShape(numeratorDf, nameof(numeratorDf));
            ValidateBetaShape(denominatorDf, nameof(denominatorDf));
            double a = numeratorDf / 2, b = denominatorDf / 2;
            bool isUpperHalf = RegularizedIncompleteBeta(0.5, a, b) < probability;
            var (shape1, shape2, target) = isUpperHalf ? (b, a, 1 - probability) : (a, b, probability);

            double low = 0.0, high = 0.5;
            while (true)
            {
                double middle = low + (high - low) / 2.0;
                if (middle <= low || middle >= high)
                    break;
                if (RegularizedIncompleteBeta(middle, shape1, shape2) < target) low = middle;
                else high = middle;
            }

            double odds = high / (1 - high);
            return denominatorDf / numeratorDf * (isUpperHalf ? 1 / odds : odds);
        }

        /// <summary>
        /// Two-sided one-sample Student t-test p-value of H₀: mean = <paramref name="mu"/>, exactly as R
        /// <c>t.test(x, mu = mu, alternative = "two.sided")$p.value</c> (stats/R/t.test.R): t = (x̄ − μ)/√(s²/n),
        /// ν = n − 1, p = 2·pt(−|t|, ν) = I_{ν/(ν+t²)}(ν/2, ½) (s² the n − 1 sample variance). Returns
        /// <see cref="double.NaN"/> in the two cases where R's <c>t.test</c> stops with an error: fewer than two values
        /// ("not enough 'x' observations") and "data are essentially constant" (√(s²/n) &lt; 10·ε·|x̄|, ε = 2⁻⁵²).
        /// E.g. x = {0.61, 0.64, 0.66, 0.59, 0.70}, μ = 0.6 ⇒ p = 0.10608282922154902 (R 4.3.3).
        /// </summary>
        /// <param name="values">The sample (finite values).</param>
        /// <param name="mu">Hypothesised mean (finite).</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">a value or <paramref name="mu"/> is not finite.</exception>
        public static double OneSampleTTestPValue(IReadOnlyList<double> values, double mu)
        {
            ArgumentNullException.ThrowIfNull(values);
            if (!double.IsFinite(mu))
                throw new ArgumentException("mu must be finite.", nameof(mu));
            (double mean, double variance) = RMeanAndVariance(values, nameof(values));
            int n = values.Count;
            if (n < 2)
                return double.NaN; // R: "not enough 'x' observations"

            double stdErr = Math.Sqrt(variance / n);
            if (stdErr < 10.0 * MachineEpsilon * Math.Abs(mean))
                return double.NaN; // R: "data are essentially constant"

            double tStat = (mean - mu) / stdErr;
            return StudentTTwoSidedTail(tStat, n - 1);
        }

        /// <summary>
        /// Two-sided Welch (unequal-variance) two-sample t-test p-value of H₀: mean(x) = mean(y), exactly as R
        /// <c>t.test(x, y)$p.value</c> (stats/R/t.test.R, defaults <c>var.equal = FALSE</c>, <c>mu = 0</c>):
        /// sₓ = √(var(x)/nₓ), s_y = √(var(y)/n_y), s = √(sₓ² + s_y²), ν = s⁴/(sₓ⁴/(nₓ − 1) + s_y⁴/(n_y − 1)),
        /// t = (x̄ − ȳ)/s, p = 2·pt(−|t|, ν) = I_{ν/(ν+t²)}(ν/2, ½) (Welch 1947; Satterthwaite 1946). Returns
        /// <see cref="double.NaN"/> where R's <c>t.test</c> stops with an error: fewer than two values in either sample
        /// ("not enough observations") and "data are essentially constant" (s &lt; 10·ε·max(|x̄|, |ȳ|), ε = 2⁻⁵²). NaN
        /// values must be removed by the caller (R drops <c>NA</c> before testing). For ν &gt; 4·10⁵ R's <c>pt</c> switches to
        /// a normal approximation; this keeps the exact form (see <see cref="StudentTCdf"/>).
        /// E.g. x = {0.61, 0.64, 0.66, 0.59, 0.70}, y = {0.55, 0.58, 0.62, 0.57} ⇒ p = 0.042862029945299411 (R 4.3.3).
        /// </summary>
        /// <param name="x">First sample (finite values).</param>
        /// <param name="y">Second sample (finite values).</param>
        /// <exception cref="ArgumentNullException"><paramref name="x"/> or <paramref name="y"/> is null.</exception>
        /// <exception cref="ArgumentException">a value is not finite.</exception>
        public static double WelchTTestPValue(IReadOnlyList<double> x, IReadOnlyList<double> y)
        {
            ArgumentNullException.ThrowIfNull(x);
            ArgumentNullException.ThrowIfNull(y);
            (double mx, double vx) = RMeanAndVariance(x, nameof(x));
            (double my, double vy) = RMeanAndVariance(y, nameof(y));
            int nx = x.Count, ny = y.Count;
            if (nx < 2 || ny < 2)
                return double.NaN; // R: "not enough 'x' / 'y' observations"

            double stderrX = Math.Sqrt(vx / nx);
            double stderrY = Math.Sqrt(vy / ny);
            double stderr = Math.Sqrt(stderrX * stderrX + stderrY * stderrY);
            double df = Math.Pow(stderr, 4) / (Math.Pow(stderrX, 4) / (nx - 1) + Math.Pow(stderrY, 4) / (ny - 1));
            if (stderr < 10.0 * MachineEpsilon * Math.Max(Math.Abs(mx), Math.Abs(my)))
                return double.NaN; // R: "data are essentially constant"

            return StudentTTwoSidedTail((mx - my) / stderr, df);
        }

        // R mean.default and var (RMean / RSampleVariance) of finite values; NaN mean for n = 0, NaN variance for n < 2.
        private static (double Mean, double Variance) RMeanAndVariance(IReadOnlyList<double> values, string name)
        {
            for (int i = 0; i < values.Count; i++)
            {
                if (!double.IsFinite(values[i]))
                    throw new ArgumentException("Every value must be finite.", name);
            }

            return (RMean(values), RSampleVariance(values));
        }

        /// <summary>
        /// R <c>mean(x)</c> (<c>mean.default</c> → summary.c <c>real_mean</c>): s = Σx/n, then, when s is finite, refined by
        /// the mean residual s + Σ(x − s)/n (R accumulates in 80-bit long double; here in double, left to right — for R's
        /// exact bits use <see cref="ExtendedPrecisionMean"/>).
        /// NaN for an empty list or any NaN value. E.g. {1, 2, 3, 4} → 2.5.
        /// </summary>
        /// <param name="values">The values.</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        public static double RMean(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            int n = values.Count;
            double s = 0.0;
            for (int i = 0; i < n; i++) s += values[i];
            s /= n;
            if (double.IsFinite(s))
            {
                double t = 0.0;
                for (int i = 0; i < n; i++) t += values[i] - s;
                s += t / n;
            }

            return s;
        }

        /// <summary>
        /// R <c>var(x)</c> of a vector: the two-pass Σ(x − x̄)²/(n − 1) about the refined mean <see cref="RMean"/>.
        /// NaN for fewer than two values or any NaN value. E.g. {1, 2, 3, 4} → 1.6666666666666667; R <c>sd(x)</c> is its
        /// square root.
        /// </summary>
        /// <param name="values">The values.</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        public static double RSampleVariance(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            int n = values.Count;
            if (n < 2)
                return double.NaN;
            double mean = RMean(values);
            double sumSq = 0.0;
            for (int i = 0; i < n; i++)
            {
                double d = values[i] - mean;
                sumSq += d * d;
            }

            return sumSq / (n - 1);
        }

        private const double MachineEpsilon = 2.220446049250313e-16; // 2⁻⁵² (R .Machine$double.eps)

        // P(|T| ≥ |t|) = I_{ν/(ν+t²)}(ν/2, ½), with x = 1/(1+q), 1 − x = q/(1+q), q = t²/ν (R nmath/pt.c); x and 1 − x are
        // formed in double-double so the continued fraction sees the exact pair.
        private static double StudentTTwoSidedTail(double t, double df)
        {
            if (double.IsNaN(t))
                return double.NaN; // R: an all-zero sample tested against mu = 0 gives t = 0/0
            double r = t / Math.Sqrt(df);
            double q = r * r;
            if (double.IsPositiveInfinity(q))
                return 0.0;
            if (q == 0.0)
                return 1.0;
            DoubleDouble onePlusQ = DoubleDouble.Sum(1.0, q);
            DoubleDouble x = DoubleDouble.One / onePlusQ;
            DoubleDouble y = new DoubleDouble(q) / onePlusQ;
            return RegularizedIncompleteBetaCore(x, y, -Log1P(q), Math.Log(y.Hi), 0.5 * df, 0.5);
        }

        private static void ValidateBetaShape(double value, string name)
        {
            if (!(value > 0.0) || double.IsPositiveInfinity(value))
                throw new ArgumentOutOfRangeException(name, value, "Must be a finite positive number.");
        }

        // I_x(a, b) given x and y = 1 − x (double-double, so neither carries the other's cancellation) and ln x, ln y.
        // Continued fraction on the side where it converges fast (NR betacf), else the complement.
        private static double RegularizedIncompleteBetaCore(
            DoubleDouble x, DoubleDouble y, double logX, double logY, double a, double b)
        {
            if (x.Hi <= 0.0) return 0.0;
            if (y.Hi <= 0.0) return 1.0;
            double front = BetaPrefactor(x, y, logX, logY, a, b);
            if (x.Hi < (a + 1.0) / (a + b + 2.0))
                return front * BetaContinuedFraction(x, a, b) / a;
            // Symmetry I_x(a, b) = 1 − I_{1−x}(b, a): the shapes are swapped on purpose.
#pragma warning disable S2234
            return 1.0 - front * BetaContinuedFraction(y, b, a) / b;
#pragma warning restore S2234
        }

        // xᵃ·yᵇ / B(a, b). For a, b ≥ 8 the TOMS 708 brcomp form (Didonato & Morris 1992; R nmath/toms708.c), which
        // avoids the cancellation of a·ln x + b·ln y − ln B(a, b) between large terms; otherwise exp of that sum.
        private static double BetaPrefactor(DoubleDouble x, DoubleDouble y, double logX, double logY, double a, double b)
        {
            if (a < 8.0 || b < 8.0)
                return Math.Exp(a * logX + b * logY - LogBeta(a, b));

            double h, x0, y0, lambda;
            if (a > b)
            {
                h = b / a;
                x0 = 1.0 / (1.0 + h);
                y0 = h / (1.0 + h);
                lambda = (DoubleDouble.Sum(a, b) * y - new DoubleDouble(b)).ToDouble();
            }
            else
            {
                h = a / b;
                x0 = h / (1.0 + h);
                y0 = 1.0 / (1.0 + h);
                lambda = (new DoubleDouble(a) - DoubleDouble.Sum(a, b) * x).ToDouble();
            }

            double e = -lambda / a;
            double u = Math.Abs(e) > 0.6 ? e - (logX - Math.Log(x0)) : Rlog1(e);
            e = lambda / b;
            double v = Math.Abs(e) > 0.6 ? e - (logY - Math.Log(y0)) : Rlog1(e);
            double z = Math.Exp(-(a * u + b * v));
            double bcorr = LogGammaCorrection(a) + LogGammaCorrection(b) - LogGammaCorrection(a + b);
            return InvSqrt2Pi * Math.Sqrt(b * x0) * z * Math.Exp(-bcorr);
        }

        // rlog1(x) = x − ln(1 + x) for |x| ≤ 0.6 without cancellation: with r = x/(2 + x), ln(1 + x) = 2·atanh r, so
        // x − ln(1 + x) = r·x − 2(r³/3 + r⁵/5 + …) (r² ≤ 0.18, summed to machine precision).
        private static double Rlog1(double x)
        {
            double r = x / (2.0 + x);
            double r2 = r * r;
            double power = r * r2;
            double series = 0.0;
            for (int k = 3; k < 200; k += 2)
            {
                double term = power / k;
                series += term;
                if (Math.Abs(term) <= 1e-17 * Math.Abs(series))
                    break;
                power *= r2;
            }

            return r * x - 2.0 * series;
        }

        // Modified Lentz evaluation of the incomplete-beta continued fraction (NR 3rd ed. §6.4, betacf) in
        // double-double arithmetic: near x ≈ (a + 1)/(a + b + 2) with large shapes the recurrence 1 + aa·d cancels by
        // several orders of magnitude, which plain doubles turn into ~1e−11 relative error.
        private static double BetaContinuedFraction(DoubleDouble x, double a, double b)
        {
            const double Tiny = 1e-300;
            const int MaxIterations = 1_000_000;
            DoubleDouble one = DoubleDouble.One;
            DoubleDouble da = new(a), qab = DoubleDouble.Sum(a, b), qap = DoubleDouble.Sum(a, 1.0), qam = DoubleDouble.Sum(a, -1.0);
            DoubleDouble c = one;
            DoubleDouble d = one - qab * x / qap;
            if (Math.Abs(d.Hi) < Tiny) d = new DoubleDouble(Tiny);
            d = one / d;
            DoubleDouble h = d;
            for (int m = 1; m <= MaxIterations; m++)
            {
                double m2 = 2.0 * m;
                DoubleDouble aa = new DoubleDouble(m) * DoubleDouble.Sum(b, -m) * x / ((qam + m2) * (da + m2));
                d = one + aa * d;
                if (Math.Abs(d.Hi) < Tiny) d = new DoubleDouble(Tiny);
                c = one + aa / c;
                if (Math.Abs(c.Hi) < Tiny) c = new DoubleDouble(Tiny);
                d = one / d;
                h = h * d * c;
                aa = -(DoubleDouble.Sum(a, m) * (qab + m) * x / ((da + m2) * (qap + m2)));
                d = one + aa * d;
                if (Math.Abs(d.Hi) < Tiny) d = new DoubleDouble(Tiny);
                c = one + aa / c;
                if (Math.Abs(c.Hi) < Tiny) c = new DoubleDouble(Tiny);
                d = one / d;
                DoubleDouble del = d * c;
                h *= del;
                if (Math.Abs((del - one).Hi) <= 1e-17)
                    break;
            }

            return h.ToDouble();
        }

        // Double-double number Hi + Lo (|Lo| ≤ ½ ulp(Hi)), ~106-bit significand (Dekker 1971; Hida, Li &amp; Bailey 2001 QD).
        private readonly struct DoubleDouble
        {
            public DoubleDouble(double hi, double lo = 0.0)
            {
                Hi = hi;
                Lo = lo;
            }

            public double Hi { get; }

            public double Lo { get; }

            public static DoubleDouble One => new(1.0);

            public double ToDouble() => Hi + Lo;

            // Exact a + b.
            public static DoubleDouble Sum(double a, double b)
            {
                double s = a + b;
                double bb = s - a;
                return new DoubleDouble(s, (a - (s - bb)) + (b - bb));
            }

            private static DoubleDouble QuickSum(double a, double b)
            {
                double s = a + b;
                return new DoubleDouble(s, b - (s - a));
            }

            public static DoubleDouble operator -(DoubleDouble v) => new(-v.Hi, -v.Lo);

            public static DoubleDouble operator +(DoubleDouble l, DoubleDouble r)
            {
                DoubleDouble s = Sum(l.Hi, r.Hi);
                DoubleDouble t = Sum(l.Lo, r.Lo);
                DoubleDouble u = QuickSum(s.Hi, s.Lo + t.Hi);
                return QuickSum(u.Hi, u.Lo + t.Lo);
            }

            public static DoubleDouble operator +(DoubleDouble l, double r) => l + new DoubleDouble(r);

            public static DoubleDouble operator -(DoubleDouble l, DoubleDouble r) => l + -r;

            public static DoubleDouble operator *(DoubleDouble l, DoubleDouble r)
            {
                double p = l.Hi * r.Hi;
                double e = Math.FusedMultiplyAdd(l.Hi, r.Hi, -p);
                e += l.Hi * r.Lo + l.Lo * r.Hi;
                return QuickSum(p, e);
            }

            public static DoubleDouble operator /(DoubleDouble l, DoubleDouble r)
            {
                double q1 = l.Hi / r.Hi;
                DoubleDouble rem = l - r * new DoubleDouble(q1);
                double q2 = rem.Hi / r.Hi;
                rem -= r * new DoubleDouble(q2);
                double q3 = rem.Hi / r.Hi;
                return QuickSum(q1, q2) + new DoubleDouble(q3);
            }
        }

        // ln B(a, b) as R nmath/lbeta.c: Stirling-correction forms when an argument is ≥ 10, else ln Γ(p)Γ(q)/Γ(p+q).
        private static double LogBeta(double a, double b)
        {
            double p = Math.Min(a, b), q = Math.Max(a, b);
            if (p >= 10.0)
            {
                double corr = LogGammaCorrection(p) + LogGammaCorrection(q) - LogGammaCorrection(p + q);
                return Math.Log(q) * -0.5 + LogSqrt2Pi + corr + (p - 0.5) * Math.Log(p / (p + q)) + q * Log1P(-p / (p + q));
            }

            if (q >= 10.0)
            {
                double corr = LogGammaCorrection(q) - LogGammaCorrection(p + q);
                return LogGammaSmall(p) + corr + p - p * Math.Log(p + q) + (q - 0.5) * Log1P(-p / (p + q));
            }

            return LogGammaSmall(p) + LogGammaSmall(q) - LogGammaSmall(p + q);
        }

        // lgammacor(x) = ln Γ(x) − ((x − ½)·ln x − x + ln √(2π)) for x ≥ 10: Stirling series through B₁₄ (next term
        // < 3e−17 at x = 10).
        private static double LogGammaCorrection(double x)
        {
            double inv2 = 1.0 / (x * x);
            return (1.0 / 12 - inv2 * (1.0 / 360 - inv2 * (1.0 / 1260 - inv2 * (1.0 / 1680 - inv2 * (1.0 / 1188
                - inv2 * (691.0 / 360360 - inv2 / 156)))))) / x;
        }

        // ln Γ(x) for 0 < x < 20: shift to z = x + n ≥ 10, Stirling with lgammacor, minus ln Π_{k<n}(x + k).
        private static double LogGammaSmall(double x)
        {
            double product = 1.0;
            while (x < 10.0)
            {
                product *= x;
                x += 1.0;
            }

            return (x - 0.5) * Math.Log(x) - x + LogSqrt2Pi + LogGammaCorrection(x) - Math.Log(product);
        }

        // ln P(X = x), X ~ Binomial(n, p), 0 ≤ x ≤ n, 0 < p < 1 — Loader (2000) / R nmath dbinom_raw.
        private static double LogBinomialPmf(long x, long n, double logP, double p, double logQ)
        {
            double q = -ExpM1(logP);
            double np = n * p;
            if (!(np > 0.0) || !double.IsNormal(np) || !double.IsNormal(n * q))
            {
                // p (or q) is so small that n·p is not a normal double: exact log-factorial form, where the
                // cancellation of large terms is irrelevant because x·ln p dominates.
                return LogFactorial(n) - LogFactorial(x) - LogFactorial(n - x) + x * logP + (n - x) * logQ;
            }

            if (x == 0)
                return p < 0.1 ? -BinomialDeviance(n, n * q) - np : n * logQ;
            if (x == n)
                return q < 0.1 ? -BinomialDeviance(n, np) - n * q : n * logP;

            return LoaderInteriorLogPmf(x, n, p, q);
        }

        // Loader (2000) saddle-point ln P(X = x) for 0 < x < n (R nmath dbinom_raw interior branch):
        // lc = stirlerr(n) − stirlerr(x) − stirlerr(n − x) − bd0(x, n·p) − bd0(n − x, n·q); result lc − ½·ln(2π·x·(1 − x/n)).
        private static double LoaderInteriorLogPmf(long x, long n, double p, double q)
        {
            double lc = StirlingError(n) - StirlingError(x) - StirlingError(n - x)
                        - BinomialDeviance(x, n * p) - BinomialDeviance(n - x, n * q);
            double lf = Log2Pi + Math.Log(x) + Log1P(-(double)x / n);
            return lc - 0.5 * lf;
        }

        private const double Log2Pi = 1.8378770664093454835606594728112;      // ln(2π)
        private const double LogSqrt2Pi = 0.91893853320467274178032973640562;  // ln √(2π)

        // ln n! = stirlerr(n) + (n + ½)·ln n − n + ln √(2π) (definition of the Stirling error), exact for n = 0.
        /// <summary>
        /// ln n! by the Stirling-error form ln n! = stirlerr(n) + (n + ½)·ln n − n + ln √(2π) (R nmath <c>stirlerr</c>); O(1), accurate to
        /// a few ulps for any n ≥ 0.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="n"/> is negative.</exception>
        public static double LogFactorial(long n)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(n);
            return n == 0 ? 0.0 : StirlingError(n) + (n + 0.5) * Math.Log(n) - n + LogSqrt2Pi;
        }

        // stirlerr(n) = ln n! − (n + ½)·ln n + n − ln √(2π) for integer n ≥ 1 (R nmath stirlerr.c; table values for
        // n ≤ 15 re-derived with mpmath at 40 digits).
        private static readonly double[] StirlingErrorTable =
        {
            0.0,
            0.08106146679532725821967026, 0.04134069595540929409382208, 0.02767792568499833914878929,
            0.02079067210376509311152277, 0.01664469118982119216319487, 0.01387612882307074799874573,
            0.01189670994589177009505572, 0.01041126526197209649747857, 0.009255462182712732917728637,
            0.008330563433362871256469319, 0.007573675487951840794972024, 0.006942840107209529865664153,
            0.006408994188004207068439631, 0.005951370112758847735624416, 0.00555473355196280137103869,
        };

        private static double StirlingError(long n)
        {
            const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260, S3 = 1.0 / 1680, S4 = 1.0 / 1188;
            if (n <= 15) return StirlingErrorTable[n];
            double nd = n, nn = nd * nd;
            if (nd > 500) return (S0 - S1 / nn) / nd;
            if (nd > 80) return (S0 - (S1 - S2 / nn) / nn) / nd;
            if (nd > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / nd;
            return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / nd;
        }

        // bd0(x, np) = x·ln(x/np) + np − x, evaluated by a series when x ≈ np (Loader 2000; R nmath bd0.c).
        private static double BinomialDeviance(double x, double np)
        {
            if (Math.Abs(x - np) < 0.1 * (x + np))
            {
                double v = (x - np) / (x + np);
                double s = (x - np) * v;
                if (Math.Abs(s) < 2.2250738585072014e-308) return s; // |s| < DBL_MIN
                double ej = 2 * x * v;
                v *= v;
                for (int j = 1; j < 1000; j++)
                {
                    ej *= v;
                    double s1 = s + ej / ((j << 1) + 1);
                    if (s1 == s) return s1;
                    s = s1;
                }
            }
            return x * Math.Log(x / np) + np - x;
        }
        /// <summary>
        /// R <c>sum(x)</c> on x86-64: the values are accumulated left to right in an x87 80-bit <c>long double</c>
        /// (64-bit significand, round-to-nearest-even after every addition; R <c>summary.c</c> <c>rsum</c>, also
        /// <c>colSums</c> and the <c>matprod = "internal"</c> dot product) and the total is rounded once more to double.
        /// The accumulator is emulated exactly with integer arithmetic, so the result is bit-identical to R's (± overflow
        /// to ±∞ as R). With <paramref name="skipNaN"/> (R <c>na.rm = TRUE</c>) NaN values are skipped, otherwise a NaN
        /// makes the sum NaN; +∞ and −∞ together give NaN.
        /// </summary>
        /// <param name="values">Values in summation order.</param>
        /// <param name="skipNaN">Skip NaN values (R <c>na.rm = TRUE</c>).</param>
        /// <returns>The sum rounded to double.</returns>
        public static double ExtendedPrecisionSum(ReadOnlySpan<double> values, bool skipNaN = false)
        {
            System.Numerics.BigInteger mantissa = System.Numerics.BigInteger.Zero; // value = mantissa · 2^exponent
            int exponent = 0;
            bool nan = false, positiveInfinity = false, negativeInfinity = false;
            foreach (double v in values)
            {
                if (double.IsNaN(v))
                {
                    if (!skipNaN) nan = true;
                    continue;
                }

                if (double.IsPositiveInfinity(v)) { positiveInfinity = true; continue; }
                if (double.IsNegativeInfinity(v)) { negativeInfinity = true; continue; }
                if (v == 0.0) continue;

                (mantissa, exponent) = LongDoubleAdd((mantissa, exponent), LongDoubleOf(v));
            }

            if (nan || (positiveInfinity && negativeInfinity)) return double.NaN;
            if (positiveInfinity) return double.PositiveInfinity;
            if (negativeInfinity) return double.NegativeInfinity;
            return LongDoubleToDouble((mantissa, exponent));
        }

        /// <summary>
        /// R <c>cumsum(x)</c> on x86-64 for finite values: every prefix sum is accumulated in the emulated x87 80-bit
        /// <c>long double</c> of <see cref="ExtendedPrecisionSum"/> and rounded to double (R <c>cum.c</c>).
        /// </summary>
        /// <param name="values">Finite values in summation order.</param>
        /// <returns>The prefix sums, one per value.</returns>
        /// <exception cref="ArgumentException">A value is NaN or infinite.</exception>
        public static double[] ExtendedPrecisionCumulativeSum(ReadOnlySpan<double> values)
        {
            var result = new double[values.Length];
            System.Numerics.BigInteger mantissa = System.Numerics.BigInteger.Zero;
            int exponent = 0;
            for (int i = 0; i < values.Length; i++)
            {
                double v = values[i];
                if (!double.IsFinite(v))
                    throw new ArgumentException("Values must be finite.", nameof(values));
                if (v != 0.0)
                    (mantissa, exponent) = LongDoubleAdd((mantissa, exponent), LongDoubleOf(v));
                result[i] = LongDoubleToDouble((mantissa, exponent));
            }

            return result;
        }

        /// <summary>
        /// R <c>mean(x)</c> on x86-64, bit-identical: summary.c <c>real_mean</c> accumulates s = Σx in an x87 80-bit
        /// <c>long double</c>, divides by n, and — when s is finite — adds the mean residual Σ(x − s)/n, every step in
        /// long double (emulated exactly as in <see cref="ExtendedPrecisionSum"/>); the result is rounded once to double.
        /// When Σx overflows a double, R's fallback Σ(x/n) (then Σ((x − s)/n)) is followed. With
        /// <paramref name="skipNaN"/> this is R <c>mean(x, na.rm = TRUE)</c> (<c>mean.default</c> drops the NA values
        /// first, n = number kept). NaN for no values or (without <paramref name="skipNaN"/>) any NaN; ±∞ as R
        /// (+∞ with −∞ ⇒ NaN). <see cref="RMean"/> is the same algorithm accumulated in double.
        /// E.g. {1, 2, 3, 4} → 2.5; {0.1, 0.2, 0.3} → 0.20000000000000001 (R; plain Σx/n gives 0.20000000000000004).
        /// </summary>
        /// <param name="values">Values in summation order.</param>
        /// <param name="skipNaN">Skip NaN values (R <c>na.rm = TRUE</c>).</param>
        /// <returns>The mean rounded to double.</returns>
        public static double ExtendedPrecisionMean(ReadOnlySpan<double> values, bool skipNaN = false)
        {
            int n = 0;
            bool positiveInfinity = false, negativeInfinity = false;
            foreach (double v in values)
            {
                if (double.IsNaN(v))
                {
                    if (!skipNaN) return double.NaN;
                    continue;
                }

                positiveInfinity |= double.IsPositiveInfinity(v);
                negativeInfinity |= double.IsNegativeInfinity(v);
                n++;
            }

            if (n == 0 || (positiveInfinity && negativeInfinity)) return double.NaN; // R: 0/0; Inf − Inf
            if (positiveInfinity) return double.PositiveInfinity;
            if (negativeInfinity) return double.NegativeInfinity;
            return LongDoubleToDouble(LongDoubleRefinedMean(values, n, overflowFallback: true));
        }

        /// <summary>
        /// R <c>var(x)</c> of a vector on x86-64, bit-identical (stats cov.c, <c>use = "everything"</c> /
        /// <c>"na.or.complete"</c> on complete data): the mean x̄ is the two-pass long-double mean of
        /// <see cref="ExtendedPrecisionMean"/> rounded to double, then Σ (x − x̄)·(x − x̄) and the division by n − 1 are
        /// carried out in 80-bit <c>long double</c> (<c>sum += (LDOUBLE)(xx[k] − xxm) * (yy[k] − yym)</c>, xxm a long
        /// double) and the result is rounded once to double. R <c>sd(x)</c> is its square root. NaN for fewer than two
        /// values or any non-finite value (R gives NA / NaN). <see cref="RSampleVariance"/> is the same algorithm in
        /// double. E.g. {1, 2, 3, 4} → 1.6666666666666667.
        /// </summary>
        /// <param name="values">The values.</param>
        /// <returns>The sample variance (n − 1 divisor) rounded to double.</returns>
        public static double ExtendedPrecisionVariance(ReadOnlySpan<double> values)
        {
            int n = values.Length;
            if (n < 2) return double.NaN;
            foreach (double v in values)
            {
                if (!double.IsFinite(v)) return double.NaN;
            }

            // cov.c MEAN_: no overflow fallback; xm[i] = (double) tmp, then xxm (long double) = xm[i].
            var mean = LongDoubleOf(LongDoubleToDouble(LongDoubleRefinedMean(values, n, overflowFallback: false)));
            var negativeMean = (-mean.Mantissa, mean.Exponent);
            (System.Numerics.BigInteger Mantissa, int Exponent) sum = (System.Numerics.BigInteger.Zero, 0);
            foreach (double v in values)
            {
                var d = LongDoubleAdd(LongDoubleOf(v), negativeMean);
                sum = LongDoubleAdd(sum, LongDoubleMultiply(d, d));
            }

            return LongDoubleToDouble(LongDoubleDivide(sum, n - 1));
        }

        // R real_mean / cov.c MEAN_ in long double over the non-NaN finite values (n of them): s = Σx/n, refined by Σ(x − s)/n
        // when s is finite. With overflowFallback (real_mean only), a sum that overflows a double is replaced by Σ(x/n).
        private static (System.Numerics.BigInteger Mantissa, int Exponent) LongDoubleRefinedMean(
            ReadOnlySpan<double> values, int n, bool overflowFallback)
        {
            (System.Numerics.BigInteger Mantissa, int Exponent) s = (System.Numerics.BigInteger.Zero, 0);
            foreach (double v in values)
            {
                if (!double.IsNaN(v)) s = LongDoubleAdd(s, LongDoubleOf(v));
            }

            bool finiteSum = double.IsFinite(LongDoubleToDouble(s));
            if (finiteSum || !overflowFallback)
            {
                s = LongDoubleDivide(s, n);
            }
            else
            {
                s = (System.Numerics.BigInteger.Zero, 0);
                foreach (double v in values)
                {
                    if (!double.IsNaN(v)) s = LongDoubleAdd(s, LongDoubleDivide(LongDoubleOf(v), n));
                }
            }

            if (!double.IsFinite(LongDoubleToDouble(s))) return s;
            var negativeS = (-s.Mantissa, s.Exponent);
            (System.Numerics.BigInteger Mantissa, int Exponent) t = (System.Numerics.BigInteger.Zero, 0);
            foreach (double v in values)
            {
                if (double.IsNaN(v)) continue;
                var residual = LongDoubleAdd(LongDoubleOf(v), negativeS);
                t = LongDoubleAdd(t, finiteSum || !overflowFallback ? residual : LongDoubleDivide(residual, n));
            }

            return LongDoubleAdd(s, finiteSum || !overflowFallback ? LongDoubleDivide(t, n) : t);
        }

        // ── x87 80-bit long double emulation (finite values; value = Mantissa·2^Exponent, ≤ 64 significant bits after each
        // operation, round to nearest, ties to even; the exponent range is unbounded, R's long double never overflows here).

        private static (System.Numerics.BigInteger Mantissa, int Exponent) LongDoubleOf(double v)
        {
            if (v == 0.0) return (System.Numerics.BigInteger.Zero, 0);
            long bits = BitConverter.DoubleToInt64Bits(v);
            int biased = (int)((bits >> 52) & 0x7FF);
            long fraction = bits & 0xFFFFFFFFFFFFFL;
            long m = biased == 0 ? fraction : fraction | (1L << 52);
            int e = biased == 0 ? -1074 : biased - 1075;
            return (v < 0 ? -(System.Numerics.BigInteger)m : m, e);
        }

        private static (System.Numerics.BigInteger Mantissa, int Exponent) LongDoubleAdd(
            (System.Numerics.BigInteger Mantissa, int Exponent) a, (System.Numerics.BigInteger Mantissa, int Exponent) b)
        {
            if (b.Mantissa.IsZero) return a;
            if (a.Mantissa.IsZero) return b;
            int e = Math.Min(a.Exponent, b.Exponent);
            System.Numerics.BigInteger sum = (a.Mantissa << (a.Exponent - e)) + (b.Mantissa << (b.Exponent - e));
            return RoundToSignificantBits(sum, e, 64);
        }

        private static (System.Numerics.BigInteger Mantissa, int Exponent) LongDoubleMultiply(
            (System.Numerics.BigInteger Mantissa, int Exponent) a, (System.Numerics.BigInteger Mantissa, int Exponent) b) =>
            RoundToSignificantBits(a.Mantissa * b.Mantissa, a.Exponent + b.Exponent, 64);

        // a / divisor (divisor ≥ 1): a quotient with ≥ 66 significant bits plus a sticky bit, then one rounding to 64 bits.
        private static (System.Numerics.BigInteger Mantissa, int Exponent) LongDoubleDivide(
            (System.Numerics.BigInteger Mantissa, int Exponent) a, long divisor)
        {
            if (a.Mantissa.IsZero) return a;
            System.Numerics.BigInteger magnitude = System.Numerics.BigInteger.Abs(a.Mantissa);
            int shift = (int)Math.Max(0L, 67 + (64 - long.LeadingZeroCount(divisor)) - magnitude.GetBitLength());
            System.Numerics.BigInteger quotient = System.Numerics.BigInteger.DivRem(magnitude << shift, divisor, out var remainder);
            int exponent = a.Exponent - shift;
            if (!remainder.IsZero)
            {
                quotient = (quotient << 1) | System.Numerics.BigInteger.One; // sticky bit below the rounding position
                exponent--;
            }

            return RoundToSignificantBits(a.Mantissa.Sign < 0 ? -quotient : quotient, exponent, 64);
        }

        private static double LongDoubleToDouble((System.Numerics.BigInteger Mantissa, int Exponent) a)
        {
            if (a.Mantissa.IsZero) return 0.0;
            (System.Numerics.BigInteger mantissa, int exponent) = RoundToSignificantBits(a.Mantissa, a.Exponent, 53);
            return Math.ScaleB((double)mantissa, exponent); // |mantissa| ≤ 2^53: exact; ScaleB overflows to ±∞ as R
        }

        // Rounds mantissa·2^exponent to `bits` significant bits, ties to even.
        private static (System.Numerics.BigInteger Mantissa, int Exponent) RoundToSignificantBits(
            System.Numerics.BigInteger mantissa, int exponent, int bits)
        {
            if (mantissa.IsZero) return (mantissa, 0);
            bool negative = mantissa.Sign < 0;
            System.Numerics.BigInteger magnitude = System.Numerics.BigInteger.Abs(mantissa);
            long length = magnitude.GetBitLength();
            if (length > bits)
            {
                int shift = (int)(length - bits);
                System.Numerics.BigInteger quotient = magnitude >> shift;
                System.Numerics.BigInteger remainder = magnitude - (quotient << shift);
                System.Numerics.BigInteger half = System.Numerics.BigInteger.One << (shift - 1);
                if (remainder > half || (remainder == half && !quotient.IsEven)) quotient += 1;
                magnitude = quotient;
                exponent += shift;
                if (magnitude.GetBitLength() > bits)
                {
                    magnitude >>= 1; // rounding carried to a power of two: exact
                    exponent += 1;
                }
            }

            // Drop trailing zero bits so the exponent stays bounded (does not change the value).
            while (!magnitude.IsZero && magnitude.IsEven)
            {
                int tz = (int)System.Numerics.BigInteger.TrailingZeroCount(magnitude);
                magnitude >>= tz;
                exponent += tz;
            }

            return (negative ? -magnitude : magnitude, exponent);
        }

        /// <summary>
        /// R <c>dbinom(x, size, prob, log = TRUE)</c> (R 4.3 nmath <c>dbinom.c</c> → <c>dbinom_raw(x, n, p, 1 − p)</c>:
        /// Loader's saddle-point form with <c>stirlerr</c> and <c>bd0</c>): ln P(X = x), X ~ Binomial(size, prob).
        /// NaN arguments propagate; prob ∉ [0, 1] or a negative / non-integer size give NaN; x &lt; 0, non-integer
        /// or &gt; size give −∞.
        /// </summary>
        /// <param name="x">Number of successes.</param>
        /// <param name="size">Number of trials.</param>
        /// <param name="prob">Success probability.</param>
        /// <returns>The log probability.</returns>
        public static double BinomialLogDensity(double x, double size, double prob)
        {
            if (double.IsNaN(x) || double.IsNaN(size) || double.IsNaN(prob)) return x + size + prob;
            if (prob < 0 || prob > 1 || size < 0 || Math.Abs(size - Math.Round(size)) > 1e-7 * Math.Max(1.0, Math.Abs(size)))
                return double.NaN;
            if (Math.Abs(x - Math.Round(x)) > 1e-7 * Math.Max(1.0, Math.Abs(x))) return double.NegativeInfinity; // R_D_nonint_check
            if (x < 0 || double.IsInfinity(x)) return double.NegativeInfinity;
            double n = Math.Round(size), k = Math.Round(x), p = prob, q = 1 - prob;

            if (p == 0) return k == 0 ? 0.0 : double.NegativeInfinity;
            if (q == 0) return k == n ? 0.0 : double.NegativeInfinity;
            if (k == 0)
            {
                if (n == 0) return 0.0;
                return p < 0.1 ? -BinomialDeviance(n, n * q) - n * p : n * Math.Log(q);
            }

            if (k == n) return q < 0.1 ? -BinomialDeviance(n, n * p) - n * q : n * Math.Log(p);
            if (k < 0 || k > n) return double.NegativeInfinity;
            return LoaderInteriorLogPmf((long)k, (long)n, p, q);
        }

        /// <summary>
        /// Silverman's rule-of-thumb bandwidth for a Gaussian kernel density estimate, exactly as R
        /// <c>stats::bw.nrd0</c>: <c>h = 0.9 · lo · n^(−1/5)</c> with <c>lo = min(sd(x), IQR(x)/1.34)</c> (sample SD,
        /// n − 1 divisor; IQR from R's default type-7 quantiles); when that is 0, <c>lo</c> falls back to sd(x), then
        /// to |x₁| (the first value as supplied), then to 1 (R: <c>(lo &lt;- hi) || (lo &lt;- abs(x[1L])) || (lo &lt;- 1)</c>).
        /// Silverman (1986) <i>Density Estimation</i>, eq. 3.31. sd(x) is R's long-double <c>var</c>
        /// (<see cref="ExtendedPrecisionVariance"/>), so the result is bit-identical to R 4.3.3 <c>bw.nrd0</c> on x86-64.
        /// </summary>
        /// <param name="values">The sample (at least two finite values).</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">fewer than two values, or a value is not finite.</exception>
        public static double BandwidthNrd0(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            int n = values.Count;
            if (n < 2)
            {
                throw new ArgumentException("bw.nrd0 needs at least 2 data points.", nameof(values));
            }

            var sorted = new double[n];
            for (int i = 0; i < n; i++)
            {
                if (!double.IsFinite(values[i]))
                {
                    throw new ArgumentException("All values must be finite.", nameof(values));
                }

                sorted[i] = values[i];
            }

            double hi = Math.Sqrt(ExtendedPrecisionVariance(sorted)); // sd(x) = sqrt(var(x)), R's long-double cov.c (F66)
            Array.Sort(sorted);
            // R's 1-based index 1 + (n − 1)·p is exact for p = ¼, ¾, so this is the same arithmetic as the former 0-based form.
            double iqr = QuantileType7(sorted, 0.75) - QuantileType7(sorted, 0.25);

            double lo = Math.Min(hi, iqr / 1.34);
            if (lo == 0.0)
            {
                lo = hi;
                if (lo == 0.0) lo = Math.Abs(values[0]);
                if (lo == 0.0) lo = 1.0;
            }

            return 0.9 * lo * Math.Pow(n, -0.2);
        }

        /// <summary>
        /// 1-based ranks in ascending order; equal values share the mean of their ranks. Matches R <c>rank(x)</c> with the default
        /// <c>ties.method = "average"</c>, e.g. {3, 1, 3, 2} → {3.5, 1, 3.5, 2}.
        /// </summary>
        /// <param name="values">The values, without NaN.</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">A value is NaN.</exception>
        public static double[] AverageRanks(IReadOnlyList<double> values)
        {
            ArgumentNullException.ThrowIfNull(values);
            double[] sorted = values.ToArray();
            if (sorted.Any(double.IsNaN))
                throw new ArgumentException("NaN has no rank.", nameof(values));
            int[] order = Enumerable.Range(0, sorted.Length).ToArray();
            Array.Sort(sorted, order);

            var ranks = new double[sorted.Length];
            for (int first = 0, next; first < sorted.Length; first = next)
            {
                next = first + 1;
                while (next < sorted.Length && sorted[next] == sorted[first]) next++;
                for (int i = first; i < next; i++) ranks[order[i]] = (first + 1 + next) / 2.0;
            }

            return ranks;
        }

        /// <summary>
        /// R <c>quantile(x, probability, type = 7, names = FALSE)</c> (stats/R/quantile.R, Hyndman &amp; Fan 1996 type 7),
        /// with R's own 1-based arithmetic: <c>index = 1 + (n − 1)·p</c>, <c>lo = floor(index)</c>, <c>hi = ceiling(index)</c>,
        /// <c>qs = x[lo]</c>, and <c>(1 − h)·qs + h·x[hi]</c> (h = index − lo) only when <c>index &gt; lo</c> and
        /// <c>x[hi] ≠ qs</c>. E.g. x = {3, 1, 4, 1, 5}, p = 0.85 ⇒ 4.4 (R 4.3.3). Added for Battenberg's
        /// <c>filterMarkS4</c> (FIN-B24 F40).
        /// </summary>
        /// <param name="values">The sample (unsorted; at least one finite value).</param>
        /// <param name="probability">Probability p ∈ [0, 1].</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">empty sample or a non-finite value.</exception>
        /// <exception cref="ArgumentOutOfRangeException">p outside [0, 1].</exception>
        public static double SampleQuantileType7(IReadOnlyList<double> values, double probability)
        {
            ArgumentNullException.ThrowIfNull(values);
            if (!(probability >= 0.0 && probability <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(probability), probability, "p must lie in [0, 1].");
            int n = values.Count;
            if (n == 0)
                throw new ArgumentException("The sample must not be empty.", nameof(values));
            var x = new double[n];
            for (int i = 0; i < n; i++)
            {
                if (!double.IsFinite(values[i]))
                    throw new ArgumentException("Every value must be finite.", nameof(values));
                x[i] = values[i];
            }

            Array.Sort(x);
            return QuantileType7(x, probability);
        }

        // R stats::quantile type 7 on an ascending-sorted sample, R's 1-based arithmetic: index = 1 + (n − 1)·p,
        // lo = floor(index), hi = ceiling(index); interpolate (1 − h)·x[lo] + h·x[hi] only when index > lo and
        // x[hi] ≠ x[lo] (R quantile.default).
        private static double QuantileType7(double[] sorted, double probability)
        {
            int n = sorted.Length;
            double index = 1.0 + (n - 1) * probability;
            double lo = Math.Floor(index);
            double hi = Math.Ceiling(index);
            double qs = sorted[(int)lo - 1];
            double xHi = sorted[(int)hi - 1];
            if (index > lo && xHi != qs)
            {
                double h = index - lo;
                qs = ((1 - h) * qs) + (h * xHi);
            }

            return qs;
        }

        /// <summary>
        /// Gaussian kernel density estimate exactly as R <c>stats::density.default(x, bw = "nrd0", adjust, kernel =
        /// "gaussian", n, cut)</c> with unit weights: bandwidth <c>bw = adjust · bw.nrd0(x)</c>; output grid
        /// <c>seq(min(x) − cut·bw, max(x) + cut·bw, length.out = n)</c>; the data are linearly binned
        /// (<c>C_BinDist</c>, weight 1/N) onto <c>N_g = max(n, 512)</c> (rounded up to a power of two above 512) points
        /// spanning <c>[from − 4·bw, to + 4·bw]</c>, convolved with the Gaussian kernel, clamped at 0 and linearly
        /// interpolated (<c>approx</c>) onto the output grid. R evaluates the circular convolution by FFT; here it is
        /// evaluated directly (the binned mass occupies only the first half of the zero-padded 2·N_g buffer, so the
        /// circular and linear sums coincide), which agrees with R to ≈ 1e−15 absolute.
        /// <para>
        /// Kernel lattice: R ≥ 4.4 (default <c>old.coords = FALSE</c>) evaluates the kernel at multiples of the bin
        /// spacing (up − lo)/(N_g − 1); R ≤ 4.3 (or <c>old.coords = TRUE</c>) used 2·(up − lo)/(2·N_g − 1), which
        /// rescales densities by ≈ 0.999 (R PR#18337). <paramref name="legacyCoordinates"/> selects the R ≤ 4.3 lattice.
        /// </para>
        /// </summary>
        /// <param name="values">The sample (at least two finite values).</param>
        /// <param name="adjust">Bandwidth multiplier (R <c>adjust</c>), &gt; 0.</param>
        /// <param name="points">Number of output grid points (R <c>n</c>, default 512), ≥ 2.</param>
        /// <param name="cut">Grid extension beyond the data in bandwidths (R <c>cut</c>, default 3), ≥ 0.</param>
        /// <param name="legacyCoordinates">true reproduces R ≤ 4.3 (<c>old.coords = TRUE</c>) values.</param>
        /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
        /// <exception cref="ArgumentException">fewer than two values or a non-finite value.</exception>
        /// <exception cref="ArgumentOutOfRangeException">invalid <paramref name="adjust"/>, <paramref name="points"/> or <paramref name="cut"/>.</exception>
        public static KernelDensityEstimate GaussianKernelDensity(
            IReadOnlyList<double> values,
            double adjust = 1.0,
            int points = 512,
            double cut = 3.0,
            bool legacyCoordinates = false)
        {
            ArgumentNullException.ThrowIfNull(values);
            if (!(adjust > 0.0) || double.IsPositiveInfinity(adjust))
                throw new ArgumentOutOfRangeException(nameof(adjust), adjust, "adjust must be a finite positive number.");
            if (points < 2)
                throw new ArgumentOutOfRangeException(nameof(points), points, "At least two grid points are required.");
            if (!(cut >= 0.0) || double.IsPositiveInfinity(cut))
                throw new ArgumentOutOfRangeException(nameof(cut), cut, "cut must be a finite non-negative number.");

            double bw = adjust * BandwidthNrd0(values);
            int nx = values.Count;
            double min = double.PositiveInfinity, max = double.NegativeInfinity;
            for (int i = 0; i < nx; i++)
            {
                min = Math.Min(min, values[i]);
                max = Math.Max(max, values[i]);
            }

            return KernelDensityOnGrid(
                values, _ => 1.0 / nx, bw, min - (cut * bw), max + (cut * bw), points, legacyCoordinates);
        }

        /// <summary>
        /// Weighted Gaussian kernel density estimate on a fixed output range, exactly as R
        /// <c>stats::density.default(x, bw = bandwidth, weights = weights, from = from, to = to, n = points)</c>: as
        /// <see cref="GaussianKernelDensity"/>, but observation i carries mass <paramref name="weights"/>[i] instead of 1/N and
        /// the output grid is <c>seq(from, to, length.out = points)</c>. Observations outside
        /// <c>[from − 4·bw, to + 4·bw]</c> do not contribute; the result is not renormalised.
        /// </summary>
        /// <param name="values">The observations (at least one finite value).</param>
        /// <param name="weights">Finite non-negative weight per observation (R expects them to sum to 1).</param>
        /// <param name="bandwidth">Kernel standard deviation, &gt; 0.</param>
        /// <param name="from">Left end of the output grid.</param>
        /// <param name="to">Right end of the output grid (&gt; <paramref name="from"/>).</param>
        /// <param name="points">Number of output grid points (default 512), ≥ 2.</param>
        /// <param name="legacyCoordinates">true reproduces R ≤ 4.3 (<c>old.coords = TRUE</c>) values.</param>
        /// <exception cref="ArgumentNullException">values or weights is null.</exception>
        /// <exception cref="ArgumentException">empty input, unequal lengths, or an invalid value or weight.</exception>
        /// <exception cref="ArgumentOutOfRangeException">invalid bandwidth, range or <paramref name="points"/>.</exception>
        public static KernelDensityEstimate WeightedGaussianKernelDensity(
            IReadOnlyList<double> values,
            IReadOnlyList<double> weights,
            double bandwidth,
            double from,
            double to,
            int points = 512,
            bool legacyCoordinates = false)
        {
            ArgumentNullException.ThrowIfNull(values);
            ArgumentNullException.ThrowIfNull(weights);
            if (values.Count == 0 || values.Count != weights.Count)
                throw new ArgumentException("One weight per observation is required, and at least one observation.", nameof(weights));
            if (!values.All(double.IsFinite))
                throw new ArgumentException("Every value must be finite.", nameof(values));
            if (!weights.All(w => w >= 0.0 && double.IsFinite(w)))
                throw new ArgumentException("Every weight must be finite and non-negative.", nameof(weights));
            if (!(bandwidth > 0.0) || double.IsPositiveInfinity(bandwidth))
                throw new ArgumentOutOfRangeException(nameof(bandwidth), bandwidth, "The bandwidth must be a finite positive number.");
            if (!(to > from) || !double.IsFinite(to - from))
                throw new ArgumentOutOfRangeException(nameof(to), to, "The output range must be finite with from < to.");
            if (points < 2)
                throw new ArgumentOutOfRangeException(nameof(points), points, "At least two grid points are required.");
            return KernelDensityOnGrid(values, i => weights[i], bandwidth, from, to, points, legacyCoordinates);
        }

        // Shared part of R density.default after the choice of bw, from and to (see GaussianKernelDensity).
        private static KernelDensityEstimate KernelDensityOnGrid(
            IReadOnlyList<double> values, Func<int, double> weightOf, double bw, double from, double to, int points, bool legacyCoordinates)
        {
            int nx = values.Count;
            int ng = Math.Max(points, 512);
            if (ng > 512) ng = 1 << (int)Math.Ceiling(Math.Log2(ng));

            double lo = from - (4 * bw);
            double up = to + (4 * bw);

            // C_BinDist: linear binning of the weights onto ng points over [lo, up].
            var binned = new double[ng];
            double xdelta = (up - lo) / (ng - 1);
            int ixmax = ng - 2;
            for (int i = 0; i < nx; i++)
            {
                double xpos = (values[i] - lo) / xdelta;
                int ix = (int)Math.Floor(xpos);
                double fx = xpos - ix;
                double weight = weightOf(i);
                if (ix >= 0 && ix <= ixmax)
                {
                    binned[ix] += (1 - fx) * weight;
                    binned[ix + 1] += fx * weight;
                }
                else if (ix == -1)
                {
                    binned[0] += fx * weight;
                }
                else if (ix == ixmax + 1)
                {
                    binned[ix] += (1 - fx) * weight;
                }
            }

            // Kernel ordinates kords = seq.int(0, L, length.out = 2·ng) with L = ((2ng − 1)/(ng − 1))·(up − lo)
            // (R ≥ 4.4) or 2·(up − lo) (old.coords); the lag-d kernel weight is dnorm(d·step, sd = bw).
            double span = legacyCoordinates ? 2 * (up - lo) : (2.0 * ng - 1) / (ng - 1) * (up - lo);
            double step = span / ((2 * ng) - 1);
            var kernel = new double[ng];
            for (int d = 0; d < ng; d++)
            {
                double z = d * step / bw;
                kernel[d] = InvSqrt2Pi * Math.Exp(-0.5 * z * z) / bw; // R dnorm4: M_1_SQRT_2PI·exp(−x²/2)/σ
            }

            var kords = new double[ng];
            for (int j = 0; j < ng; j++)
            {
                double acc = 0.0;
                for (int m = 0; m < ng; m++)
                {
                    if (binned[m] != 0.0) acc += binned[m] * kernel[Math.Abs(m - j)];
                }

                kords[j] = Math.Max(0.0, acc);
            }

            double[] xords = RSequence(lo, up, ng);
            double[] gridX = RSequence(from, to, points);
            var gridY = new double[points];
            for (int k = 0; k < points; k++)
            {
                gridY[k] = LinearInterpolate(xords, kords, gridX[k]);
            }

            return new KernelDensityEstimate(gridX, gridY, bw);
        }

        private const double InvSqrt2Pi = 0.398942280401432677939946059934; // R M_1_SQRT_2PI

        // R seq.int(from, to, length.out = n): from + i·((to − from)/(n − 1)), last element exactly `to`.
        private static double[] RSequence(double from, double to, int n)
        {
            var seq = new double[n];
            double by = (to - from) / (n - 1);
            seq[0] = from;
            for (int i = 1; i < n - 1; i++) seq[i] = from + (i * by);
            seq[n - 1] = to;
            return seq;
        }

        // R stats approx1 (method = "linear", rule = 1): bisection, exact knots returned verbatim.
        private static double LinearInterpolate(double[] x, double[] y, double v)
        {
            int i = 0, j = x.Length - 1;
            if (v < x[i] || v > x[j]) return double.NaN;
            while (i < j - 1)
            {
                int ij = (i + j) / 2;
                if (v < x[ij]) j = ij; else i = ij;
            }

            if (v == x[j]) return y[j];
            if (v == x[i]) return y[i];
            return y[i] + ((y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i])));
        }

        /// <summary>
        /// Smooth-peak detection of R <c>peakPick::peakpick</c> (v0.11; Weber, Ramachandran &amp; Henikoff 2014,
        /// <i>Mol Cell</i> 53:819) on one series: (1) centred derivative <c>der[i] = (v[i+1] − v[i−1])/2</c>; a candidate is
        /// a point adjacent to a non-flat +→− derivative sign change with <c>|der| &lt; derivativeLimit</c>; (2) candidates
        /// within <paramref name="peakPositions"/> of either end are dropped, and a candidate survives only if
        /// <c>v[i] &gt; mean + peakMinSd · sd / √(2·npos + 1)</c> over its ±npos window (R's long-double <c>mean</c> / <c>sd</c>,
        /// <see cref="ExtendedPrecisionMean"/> / <see cref="ExtendedPrecisionVariance"/>); (3) while two candidates are
        /// ≤ <paramref name="neighborLimit"/> apart, the lower of the closest pair is removed (first on ties).
        /// Returns a boolean peak mask of the same length.
        /// </summary>
        /// <param name="series">The series (e.g. a density's y values).</param>
        /// <param name="neighborLimit">peakpick <c>neighlim</c> (≥ 0).</param>
        /// <param name="derivativeLimit">peakpick <c>deriv.lim</c> (default 0.04).</param>
        /// <param name="peakMinSd">peakpick <c>peak.min.sd</c> (default 0.5).</param>
        /// <param name="peakPositions">peakpick <c>peak.npos</c> (default 10).</param>
        /// <exception cref="ArgumentNullException"><paramref name="series"/> is null.</exception>
        /// <exception cref="ArgumentOutOfRangeException">negative <paramref name="neighborLimit"/> or <paramref name="peakPositions"/>.</exception>
        public static bool[] PeakPick(
            IReadOnlyList<double> series,
            int neighborLimit,
            double derivativeLimit = 0.04,
            double peakMinSd = 0.5,
            int peakPositions = 10)
        {
            ArgumentNullException.ThrowIfNull(series);
            if (neighborLimit < 0)
                throw new ArgumentOutOfRangeException(nameof(neighborLimit), neighborLimit, "neighlim must be non-negative.");
            if (peakPositions < 0)
                throw new ArgumentOutOfRangeException(nameof(peakPositions), peakPositions, "peak.npos must be non-negative.");

            int n = series.Count;
            var candidates = new bool[n];
            if (n < 3) return candidates;

            // der = rbind(NA, diff(mat, lag = 2)/2, NA); NaN plays R's NA.
            var der = new double[n];
            der[0] = double.NaN;
            der[n - 1] = double.NaN;
            for (int i = 1; i < n - 1; i++) der[i] = (series[i + 1] - series[i - 1]) / 2;

            // pos2neg[i] = der[i] ≥ 0 & der[i+1] ≤ 0 & !(der[i] == 0 & der[i+1] == 0), R three-valued logic.
            var pos2neg = new bool?[n - 1];
            for (int i = 0; i < n - 1; i++)
            {
                bool? a = Cmp(der[i], v => v >= 0), b = Cmp(der[i + 1], v => v <= 0);
                bool? bothZero = And(Cmp(der[i], v => v == 0), Cmp(der[i + 1], v => v == 0));
                pos2neg[i] = And(And(a, b), Not(bothZero));
            }

            for (int j = 0; j < n; j++)
            {
                bool? sign = Or(j < n - 1 ? pos2neg[j] : null, j > 0 ? pos2neg[j - 1] : null);
                bool? small = Cmp(der[j], v => Math.Abs(v) < derivativeLimit);
                candidates[j] = And(small, sign) == true;
            }

            // smallpeaks: drop the npos head/tail positions, then candidates not rising above mean + nsd·SEM.
            for (int j = 0; j < Math.Min(peakPositions, n); j++)
            {
                candidates[j] = false;
                candidates[n - 1 - j] = false;
            }

            var toDelete = new List<int>();
            for (int pos = 0; pos < n; pos++)
            {
                if (!candidates[pos]) continue;
                int count = (2 * peakPositions) + 1;
                if (count == 1)
                {
                    continue; // R: sd() of one value is NA, ifelse(NA) is NA and which() drops it — kept
                }

                var window = new double[count];
                for (int k = 0; k < count; k++) window[k] = series[pos - peakPositions + k];
                double mean = ExtendedPrecisionMean(window, skipNaN: true); // mean(vec[postocheck], na.rm = TRUE)
                double sd = Math.Sqrt(ExtendedPrecisionVariance(window)); // sd(vec[postocheck], na.rm = TRUE)
                double limit = mean + (peakMinSd * sd / Math.Sqrt(count));
                if (!(series[pos] > limit)) toDelete.Add(pos);
            }

            foreach (int pos in toDelete) candidates[pos] = false;

            // keepmax: repeatedly drop the lower member of the closest pair while any pair is ≤ neighlim apart.
            while (true)
            {
                var positions = new List<int>();
                for (int k = 0; k < n; k++) if (candidates[k]) positions.Add(k);
                int best = -1, bestDist = int.MaxValue;
                for (int k = 0; k + 1 < positions.Count; k++)
                {
                    int dist = positions[k + 1] - positions[k];
                    if (dist < bestDist)
                    {
                        bestDist = dist;
                        best = k;
                    }
                }

                if (best < 0 || bestDist > neighborLimit) return candidates;
                int p1 = positions[best], p2 = positions[best + 1];
                candidates[series[p2] < series[p1] ? p2 : p1] = false;
            }
        }

        private static bool? Cmp(double v, Func<double, bool> predicate) => double.IsNaN(v) ? null : predicate(v);

        // R three-valued `&`: FALSE dominates, then NA.
        private static bool? And(bool? a, bool? b)
        {
            if (a == false || b == false) return false;
            if (a == true && b == true) return true;
            return null;
        }

        // R three-valued `|`: TRUE dominates, then NA.
        private static bool? Or(bool? a, bool? b)
        {
            if (a == true || b == true) return true;
            if (a == false && b == false) return false;
            return null;
        }

        private static bool? Not(bool? a) => a.HasValue ? !a.Value : null;

        /// <summary>
        /// Root of <paramref name="f"/> in [<paramref name="a"/>, <paramref name="b"/>] by Brent's method, statement for statement the C routine of
        /// <c>scipy.optimize.brentq</c> (scipy/optimize/Zeros/brentq.c; Brent 1973, <i>Algorithms for Minimization without Derivatives</i>, ch. 4), so that the same bracket gives the
        /// same root to the last digit: interpolation / extrapolation steps accepted only when short, bisection otherwise; converged when
        /// |bisection step| &lt; (xtol + rtol·|x|)/2.
        /// </summary>
        /// <param name="f">The function; f(a) and f(b) must have different signs.</param>
        /// <param name="a">Lower bracket end.</param>
        /// <param name="b">Upper bracket end.</param>
        /// <param name="xtol">Absolute tolerance (scipy default 2e-12, must be positive).</param>
        /// <param name="rtol">Relative tolerance (scipy default 4·ε = 8.881784197001252e-16, at least 4·ε).</param>
        /// <param name="maxIterations">Iteration limit (scipy default 100).</param>
        /// <returns>The root.</returns>
        /// <exception cref="ArgumentException">f(a) and f(b) have the same sign (scipy: "f(a) and f(b) must have different signs"), or a tolerance is invalid.</exception>
        /// <exception cref="InvalidOperationException">No convergence within <paramref name="maxIterations"/> iterations.</exception>
        public static double BrentRoot(Func<double, double> f, double a, double b, double xtol = 2e-12, double rtol = 8.881784197001252e-16, int maxIterations = 100)
        {
            ArgumentNullException.ThrowIfNull(f);
            if (!(xtol > 0.0)) throw new ArgumentException("xtol must be positive.", nameof(xtol));
            if (!(rtol >= 8.881784197001252e-16)) throw new ArgumentException("rtol too small (4 * machine epsilon).", nameof(rtol));
            double xpre = a, xcur = b, xblk = 0.0, fpre = f(xpre), fcur = f(xcur), fblk = 0.0, spre = 0.0, scur = 0.0;
            if (fpre == 0.0) return xpre;
            if (fcur == 0.0) return xcur;
            if (double.IsNegative(fpre) == double.IsNegative(fcur))
                throw new ArgumentException("f(a) and f(b) must have different signs.");
            for (int i = 0; i < maxIterations; i++)
            {
                if (fpre != 0.0 && fcur != 0.0 && double.IsNegative(fpre) != double.IsNegative(fcur))
                {
                    xblk = xpre;
                    fblk = fpre;
                    spre = scur = xcur - xpre;
                }

                if (Math.Abs(fblk) < Math.Abs(fcur))
                {
                    xpre = xcur;
                    xcur = xblk;
                    xblk = xpre;
                    fpre = fcur;
                    fcur = fblk;
                    fblk = fpre;
                }

                double delta = (xtol + rtol * Math.Abs(xcur)) / 2.0;
                double sbis = (xblk - xcur) / 2.0;
                if (fcur == 0.0 || Math.Abs(sbis) < delta)
                    return xcur;

                if (Math.Abs(spre) > delta && Math.Abs(fcur) < Math.Abs(fpre))
                {
                    double stry;
                    if (xpre == xblk)
                    {
                        stry = -fcur * (xcur - xpre) / (fcur - fpre); // interpolate
                    }
                    else
                    {
                        double dpre = (fpre - fcur) / (xpre - xcur); // extrapolate
                        double dblk = (fblk - fcur) / (xblk - xcur);
                        stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
                    }

                    if (2.0 * Math.Abs(stry) < Math.Min(Math.Abs(spre), 3.0 * Math.Abs(sbis) - delta))
                    {
                        spre = scur; // good short step
                        scur = stry;
                    }
                    else
                    {
                        spre = sbis; // bisect
                        scur = sbis;
                    }
                }
                else
                {
                    spre = sbis; // bisect
                    scur = sbis;
                }

                xpre = xcur;
                fpre = fcur;
                if (Math.Abs(scur) > delta)
                    xcur += scur;
                else
                    xcur += sbis > 0.0 ? delta : -delta;
                fcur = f(xcur);
            }

            throw new InvalidOperationException($"Brent's method did not converge in {maxIterations} iterations.");
        }

        /// <summary>
        /// Cumulative distribution function P(X ≤ k) of the binomial distribution (<c>scipy.stats.binom.cdf(k, n, p)</c>; a non-integer k is floored), through
        /// P(X ≤ k) = I_{1−p}(n − k, k + 1) (<see cref="RegularizedIncompleteBeta"/>).
        /// </summary>
        /// <param name="k">Number of successes (any real number).</param>
        /// <param name="trials">Number of trials n ≥ 0.</param>
        /// <param name="p">Success probability in [0, 1].</param>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="trials"/> &lt; 0 or <paramref name="p"/> outside [0, 1] / NaN.</exception>
        public static double BinomialCdf(double k, long trials, double p)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(trials);
            if (!(p >= 0.0 && p <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(p), p, "Probability must be in [0, 1].");
            double kf = Math.Floor(k);
            if (double.IsNaN(kf)) return double.NaN;
            if (kf < 0.0) return 0.0;
            if (kf >= trials) return 1.0;
            if (p == 0.0) return 1.0;
            if (p == 1.0) return 0.0;
            return RegularizedIncompleteBeta(1.0 - p, trials - kf, kf + 1.0);
        }

        private const double Fd_erx = 8.45062911510467529297e-01;
        private const double Fd_efx = 1.28379167095512586316e-01;
        private const double Fd_efx8 = 1.02703333676410069053e+00;
        private const double Fd_pp0 = 1.28379167095512558561e-01;
        private const double Fd_pp1 = -3.25042107247001499370e-01;
        private const double Fd_pp2 = -2.84817495755985104766e-02;
        private const double Fd_pp3 = -5.77027029648944159157e-03;
        private const double Fd_pp4 = -2.37630166566501626084e-05;
        private const double Fd_qq1 = 3.97917223959155352819e-01;
        private const double Fd_qq2 = 6.50222499887672944485e-02;
        private const double Fd_qq3 = 5.08130628187576562776e-03;
        private const double Fd_qq4 = 1.32494738004321644526e-04;
        private const double Fd_qq5 = -3.96022827877536812320e-06;
        private const double Fd_pa0 = -2.36211856075265944077e-03;
        private const double Fd_pa1 = 4.14856118683748331666e-01;
        private const double Fd_pa2 = -3.72207876035701323847e-01;
        private const double Fd_pa3 = 3.18346619901161753674e-01;
        private const double Fd_pa4 = -1.10894694282396677476e-01;
        private const double Fd_pa5 = 3.54783043256182359371e-02;
        private const double Fd_pa6 = -2.16637559486879084300e-03;
        private const double Fd_qa1 = 1.06420880400844228286e-01;
        private const double Fd_qa2 = 5.40397917702171048937e-01;
        private const double Fd_qa3 = 7.18286544141962662868e-02;
        private const double Fd_qa4 = 1.26171219808761642112e-01;
        private const double Fd_qa5 = 1.36370839120290507362e-02;
        private const double Fd_qa6 = 1.19844998467991074170e-02;
        private const double Fd_ra0 = -9.86494403484714822705e-03;
        private const double Fd_ra1 = -6.93858572707181764372e-01;
        private const double Fd_ra2 = -1.05586262253232909814e+01;
        private const double Fd_ra3 = -6.23753324503260060396e+01;
        private const double Fd_ra4 = -1.62396669462573470355e+02;
        private const double Fd_ra5 = -1.84605092906711035994e+02;
        private const double Fd_ra6 = -8.12874355063065934246e+01;
        private const double Fd_ra7 = -9.81432934416914548592e+00;
        private const double Fd_sa1 = 1.96512716674392571292e+01;
        private const double Fd_sa2 = 1.37657754143519042600e+02;
        private const double Fd_sa3 = 4.34565877475229228821e+02;
        private const double Fd_sa4 = 6.45387271733267880336e+02;
        private const double Fd_sa5 = 4.29008140027567833386e+02;
        private const double Fd_sa6 = 1.08635005541779435134e+02;
        private const double Fd_sa7 = 6.57024977031928170135e+00;
        private const double Fd_sa8 = -6.04244152148580987438e-02;
        private const double Fd_rb0 = -9.86494292470009928597e-03;
        private const double Fd_rb1 = -7.99283237680523006574e-01;
        private const double Fd_rb2 = -1.77579549177547519889e+01;
        private const double Fd_rb3 = -1.60636384855821916062e+02;
        private const double Fd_rb4 = -6.37566443368389627722e+02;
        private const double Fd_rb5 = -1.02509513161107724954e+03;
        private const double Fd_rb6 = -4.83519191608651397019e+02;
        private const double Fd_sb1 = 3.03380607434824582924e+01;
        private const double Fd_sb2 = 3.25792512996573918826e+02;
        private const double Fd_sb3 = 1.53672958608443695994e+03;
        private const double Fd_sb4 = 3.19985821950859553908e+03;
        private const double Fd_sb5 = 2.55305040643316442583e+03;
        private const double Fd_sb6 = 4.74528541206955367215e+02;
        private const double Fd_sb7 = -2.24409524465858183362e+01;

        /// <summary>
        /// Error function rounded like the C library's <c>erf</c> (Sun fdlibm <c>s_erf.c</c>, the code behind CPython's <c>math.erf</c> / glibc;
        /// transcribed from the Go port of the same file). Unlike <see cref="Erf"/> (A&amp;S 7.1.26, 1.5e-7) and <see cref="ErfAccurate"/>
        /// it reproduces <c>math.erf</c> bit for bit (except last-bit differences of <c>exp</c>); used where a derivative-based root search
        /// differences values that equal 1 up to 1e-16 (BESST log-normal gap estimator). Moved from Alignment/FdlibmErf.cs (A21-15).
        /// </summary>
        public static double ErfFdlibm(double x)
        {
            const double veryTiny = 2.848094538889218e-306, small = 1.0 / (1 << 28);
            if (double.IsNaN(x)) return double.NaN;
            if (double.IsPositiveInfinity(x)) return 1;
            if (double.IsNegativeInfinity(x)) return -1;
            bool sign = false;
            if (x < 0) { x = -x; sign = true; }
            if (x < 0.84375)
            {
                double temp;
                if (x < small)
                    temp = x < veryTiny ? 0.125 * (8.0 * x + Fd_efx8 * x) : x + Fd_efx * x;
                else
                {
                    double z = x * x;
                    double r = Fd_pp0 + z * (Fd_pp1 + z * (Fd_pp2 + z * (Fd_pp3 + z * Fd_pp4)));
                    double s = 1 + z * (Fd_qq1 + z * (Fd_qq2 + z * (Fd_qq3 + z * (Fd_qq4 + z * Fd_qq5))));
                    temp = x + x * (r / s);
                }
                return sign ? -temp : temp;
            }
            if (x < 1.25)
            {
                double s = x - 1;
                double p = Fd_pa0 + s * (Fd_pa1 + s * (Fd_pa2 + s * (Fd_pa3 + s * (Fd_pa4 + s * (Fd_pa5 + s * Fd_pa6)))));
                double q = 1 + s * (Fd_qa1 + s * (Fd_qa2 + s * (Fd_qa3 + s * (Fd_qa4 + s * (Fd_qa5 + s * Fd_qa6)))));
                return sign ? -Fd_erx - p / q : Fd_erx + p / q;
            }
            if (x >= 6) return sign ? -1 : 1;
            double t = 1 / (x * x), rr, ss;
            if (x < 1 / 0.35)
            {
                rr = Fd_ra0 + t * (Fd_ra1 + t * (Fd_ra2 + t * (Fd_ra3 + t * (Fd_ra4 + t * (Fd_ra5 + t * (Fd_ra6 + t * Fd_ra7))))));
                ss = 1 + t * (Fd_sa1 + t * (Fd_sa2 + t * (Fd_sa3 + t * (Fd_sa4 + t * (Fd_sa5 + t * (Fd_sa6 + t * (Fd_sa7 + t * Fd_sa8)))))));
            }
            else
            {
                rr = Fd_rb0 + t * (Fd_rb1 + t * (Fd_rb2 + t * (Fd_rb3 + t * (Fd_rb4 + t * (Fd_rb5 + t * Fd_rb6)))));
                ss = 1 + t * (Fd_sb1 + t * (Fd_sb2 + t * (Fd_sb3 + t * (Fd_sb4 + t * (Fd_sb5 + t * (Fd_sb6 + t * Fd_sb7))))));
            }
            double zz = BitConverter.Int64BitsToDouble(BitConverter.DoubleToInt64Bits(x) & unchecked((long)0xffffffff00000000UL));
            double e = Math.Exp(-zz * zz - 0.5625) * Math.Exp((zz - x) * (zz + x) + rr / ss);
            return sign ? e / x - 1 : 1 - e / x;
        }

        #region Welch limit

        /// <summary>
        /// <see cref="WelchTTestPValue"/> with a p-value in [0, 1] for every input: 1 when either sample has fewer
        /// than two values (untestable); where the data are essentially constant (R stops), the limit of t: 1 for
        /// equal means and 0 for different means (the latter is <c>scipy.stats.ttest_ind(equal_var=False)</c>).
        /// </summary>
        /// <exception cref="ArgumentNullException">A sample is null.</exception>
        /// <exception cref="ArgumentException">A value is not finite.</exception>
        public static double WelchTTestPValueOrLimit(IReadOnlyList<double> x, IReadOnlyList<double> y)
        {
            double p = WelchTTestPValue(x, y);
            if (!double.IsNaN(p))
                return p;
            if (x.Count < 2 || y.Count < 2)
                return 1.0;

            double meanX = RMean(x), meanY = RMean(y);
            const double relativeRounding = 1e-14;
            return Math.Abs(meanX - meanY) <= relativeRounding * Math.Max(Math.Abs(meanX), Math.Abs(meanY)) ? 1.0 : 0.0;
        }

        #endregion
    }

    /// <summary>
    /// A kernel density estimate on an evenly spaced grid (R <c>density</c> object: <c>$x</c>, <c>$y</c>, <c>$bw</c>).
    /// </summary>
    /// <param name="X">Grid abscissae.</param>
    /// <param name="Y">Density ordinates at <paramref name="X"/>.</param>
    /// <param name="Bandwidth">The kernel standard deviation used (after <c>adjust</c>).</param>
    public sealed record KernelDensityEstimate(IReadOnlyList<double> X, IReadOnlyList<double> Y, double Bandwidth)
    {
        /// <summary>
        /// Integral of the linearly interpolated density over [<paramref name="from"/>, <paramref name="to"/>] (the exact value of R
        /// <c>integrate(approxfun(density), from, to)</c>). Both limits must lie on the grid range.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">the interval is reversed or leaves the grid range.</exception>
        public double Integrate(double from, double to)
        {
            if (!(from >= X[0] && from <= to && to <= X[^1]))
                throw new ArgumentOutOfRangeException(nameof(from), from, "The interval must lie inside the grid range.");

            double integral = 0.0;
            for (int i = 1; i < X.Count; i++)
            {
                double left = Math.Max(from, X[i - 1]);
                double right = Math.Min(to, X[i]);
                if (right > left)
                {
                    double slope = (Y[i] - Y[i - 1]) / (X[i] - X[i - 1]);
                    double middle = Y[i - 1] + (slope * (((left + right) / 2) - X[i - 1]));
                    integral += (right - left) * middle;
                }
            }

            return integral;
        }
    }
}
