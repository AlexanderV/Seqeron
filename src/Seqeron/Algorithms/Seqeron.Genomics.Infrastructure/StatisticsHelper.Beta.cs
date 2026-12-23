namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Natural log of the Beta(a, b) density, the computation of R <c>dbeta(x, a, b, log = TRUE)</c> (nmath/dbeta.c):
    /// <c>(a−1)·ln x + (b−1)·ln(1−x) − lbeta(a, b)</c> when a ≤ 2 or b ≤ 2, otherwise
    /// <c>ln(a+b−1) + dbinom_raw(a−1, a+b−2, x, 1−x)</c> (Loader 2000), which stays accurate for large shapes.
    /// NaN for a negative or NaN shape or a NaN x; −∞ outside [0, 1]; zero and infinite shapes give R's point-mass limits.
    /// </summary>
    /// <param name="values">The points x.</param>
    /// <param name="a">Shape a &gt; 0.</param>
    /// <param name="b">Shape b &gt; 0.</param>
    /// <param name="logDensities">Receives ln f(x) per point (at least as long as <paramref name="values"/>).</param>
    public static void BetaLogDensities(ReadOnlySpan<double> values, double a, double b, Span<double> logDensities)
    {
        if (logDensities.Length < values.Length)
            throw new ArgumentException("The destination is shorter than the input.", nameof(logDensities));

        if (double.IsNaN(a) || double.IsNaN(b) || a < 0.0 || b < 0.0)
        {
            logDensities[..values.Length].Fill(double.NaN);
            return;
        }

        if (a == 0.0 || b == 0.0 || double.IsPositiveInfinity(a) || double.IsPositiveInfinity(b))
        {
            // R's limit cases: point mass(es) — at {0, 1} for a = b = 0, at 0 (a → 0), at 1 (b → 0), at ½ (a = b = ∞).
            for (int i = 0; i < values.Length; i++)
            {
                double x = values[i];
                bool atom;
                if (a == 0.0 && b == 0.0) atom = x == 0.0 || x == 1.0;
                else if (a == 0.0 || a / b == 0.0) atom = x == 0.0;
                else if (b == 0.0 || b / a == 0.0) atom = x == 1.0;
                else atom = x == 0.5;
                double value = atom ? double.PositiveInfinity : double.NegativeInfinity;
                logDensities[i] = double.IsNaN(x) ? double.NaN : value;
            }

            return;
        }

        bool direct = a <= 2.0 || b <= 2.0;
        double x0 = a - 1.0, n = a + b - 2.0;
        double constant = direct
            ? -LogBeta(a, b)
            : Math.Log(a + b - 1.0) + StirlingErrorReal(n) - StirlingErrorReal(x0) - StirlingErrorReal(n - x0);

        for (int i = 0; i < values.Length; i++)
        {
            double x = values[i];
            if (double.IsNaN(x)) logDensities[i] = double.NaN;
            else if (x < 0.0 || x > 1.0) logDensities[i] = double.NegativeInfinity;
            else if (x == 0.0) logDensities[i] = BetaLogDensityAtEnd(a, b);
            else if (x == 1.0) logDensities[i] = BetaLogDensityAtEnd(b, a);
            else if (direct) logDensities[i] = x0 * Math.Log(x) + (b - 1.0) * Log1P(-x) + constant;
            else
            {
                double q = 1.0 - x;
                double lc = -BinomialDeviance(x0, n * x) - BinomialDeviance(n - x0, n * q);
                double lf = LogTwoPi + Math.Log(x0) + Log1P(-x0 / n);
                logDensities[i] = constant + lc - 0.5 * lf;
            }
        }
    }

    // dbeta at the end of the support next to the shape `near` (x = 0: near = a; x = 1: near = b).
    private static double BetaLogDensityAtEnd(double near, double far)
    {
        if (near > 1.0) return double.NegativeInfinity;
        return near < 1.0 ? double.PositiveInfinity : Math.Log(far);
    }

    /// <summary>ln f(x) of Beta(a, b); see <see cref="BetaLogDensities"/>.</summary>
    public static double BetaLogDensity(double x, double a, double b)
    {
        Span<double> result = stackalloc double[1];
        BetaLogDensities([x], a, b, result);
        return result[0];
    }

    private const double LogTwoPi = 1.837877066409345483560659472811235; // R M_LN_2PI

    /// <summary>
    /// Beta(a, b) distribution function, either tail (R <c>pbeta(x, a, b, lower.tail)</c>). The upper tail is evaluated
    /// as I<sub>1−x</sub>(b, a) with 1 − x carried in double-double, so it keeps full relative accuracy when it is small.
    /// </summary>
    /// <param name="x">Quantile; values ≤ 0 / ≥ 1 give the limits.</param>
    /// <param name="a">Shape a &gt; 0.</param>
    /// <param name="b">Shape b &gt; 0.</param>
    /// <param name="lowerTail">true: P(X ≤ x); false: P(X &gt; x).</param>
    public static double BetaCdf(double x, double a, double b, bool lowerTail = true)
    {
        ValidateBetaShape(a, nameof(a));
        ValidateBetaShape(b, nameof(b));
        if (double.IsNaN(x)) return double.NaN;
        if (x <= 0.0) return lowerTail ? 0.0 : 1.0;
        if (x >= 1.0) return lowerTail ? 1.0 : 0.0;

        var direct = new DoubleDouble(x);
        var complement = DoubleDouble.Sum(1.0, -x);
        double logX = Math.Log(x), logY = Log1P(-x);
        return lowerTail
            ? RegularizedIncompleteBetaCore(direct, complement, logX, logY, a, b)
#pragma warning disable S2234 // I_{1−x}(b, a): arguments deliberately swapped.
            : RegularizedIncompleteBetaCore(complement, direct, logY, logX, b, a);
#pragma warning restore S2234
    }

    /// <summary>
    /// Beta(a, b) quantile, either tail (R <c>qbeta(p, a, b, lower.tail)</c>): solves <see cref="BetaCdf"/> = p by
    /// Newton steps safeguarded by bisection, to the resolution of a double.
    /// </summary>
    /// <param name="p">Tail probability in [0, 1].</param>
    /// <param name="a">Shape a &gt; 0.</param>
    /// <param name="b">Shape b &gt; 0.</param>
    /// <param name="lowerTail">true: p = P(X ≤ q); false: p = P(X &gt; q).</param>
    /// <exception cref="ArgumentOutOfRangeException">p outside [0, 1] or an invalid shape.</exception>
    public static double BetaQuantile(double p, double a, double b, bool lowerTail = true)
    {
        if (!(p >= 0.0 && p <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(p), p, "p must lie in [0, 1].");
        ValidateBetaShape(a, nameof(a));
        ValidateBetaShape(b, nameof(b));
        if (p == 0.0) return lowerTail ? 0.0 : 1.0;
        if (p == 1.0) return lowerTail ? 1.0 : 0.0;

        // Work with the smaller tail probability so the residual keeps relative accuracy.
        if (p > 0.5)
        {
            p = 1.0 - p;
            lowerTail = !lowerTail;
        }

        double lo = 0.0, hi = 1.0;
        double x = a / (a + b);
        for (int iteration = 0; iteration < 400; iteration++)
        {
            double residual = BetaCdf(x, a, b, lowerTail) - p;
            if (residual == 0.0) return x;

            // The lower tail increases with x, the upper tail decreases.
            if ((residual < 0.0) == lowerTail) lo = x;
            else hi = x;

            double density = Math.Exp(BetaLogDensity(x, a, b));
            double next = lowerTail ? x - residual / density : x + residual / density;
            if (!(next > lo && next < hi)) next = Bisect(lo, hi);

            if (Math.Abs(next - x) <= 2e-16 * x || next <= lo || next >= hi) return next;
            x = next;
        }

        return x;
    }

    // Bisection step, geometric when the bracket spans orders of magnitude (quantiles near 0).
    private static double Bisect(double lo, double hi)
    {
        if (lo == 0.0) return hi / 16.0;
        return hi > 4.0 * lo ? Math.Sqrt(lo * hi) : lo + (hi - lo) / 2.0;
    }
}
