namespace Seqeron.Genomics.Alignment;

// ─────────────────────────────────────────────────────────────────────────────────────────────
// ASSEMBLY-SCAFFOLD-001 R2-WP8 (A19-16 remainder): BESST's log-normal gap estimator.
// Source: mathstats 0.2.6.5 `mathstats/log_normal_param_est.py` (GapEstimator, get_d_ML_Newton_Raphson, get_d_ML_linear_search,
// calc_gd / gd, calc_g_prim_d / g_prim_d, calc_log_norm), called by BESST 2.2.8 MakeScaffolds.py / order_contigs.py when
// `param.lognormal` (μ = ln median, σ = √(ln median − ln mode) from libmetrics.get_metrics = EstimateInsertSize).
// Transcribed from the authors' code (read, not executed); every source quirk is kept and listed on the public method.
// ─────────────────────────────────────────────────────────────────────────────────────────────
public static partial class SequenceAssembler
{
    /// <summary>Root-finding strategy of BESST's log-normal gap estimator (<c>method</c> argument of <c>GapEstimator</c>).</summary>
    public enum LogNormalGapMethod
    {
        /// <summary>"NR" (BESST default): secant-style Newton–Raphson on the finite-difference tangents at x and x+1, falling back to the linear search when it ends at the lower bound.</summary>
        NewtonRaphson,
        /// <summary>"linear": scan of the bracket in steps of <c>stepSize</c> (testing only in BESST).</summary>
        Linear,
    }

    /// <summary>
    /// Gap size between two contigs when the library insert size is log-normal: BESST 2.2.8 <c>log_normal_param_est.GapEstimator</c>
    /// (mathstats 0.2.6.5), the truncated log-normal analogue of <see cref="EstimateGapSize"/>.
    /// </summary>
    /// <remarks>
    /// <para>The estimate is the crossing of <c>n·g′(d)/g(d)</c> and <c>Σ (μ − σ² − ln(o+d))/(σ²·(o+d))</c> (derivative of the log-likelihood of the
    /// observed o), where g and g′ are the closed-form integrals of the trapezoid weight against the log-normal density, evaluated at
    /// the six break points clamped at <c>cutoff = e^{μ+σ²/2} + 5000·sd</c>. The bracket is
    /// [max(−⌊o<sub>min</sub>/2⌋+1, −c<sub>min</sub>+⌊2r⌋, e^{μ−σ²}−o<sub>max</sub>), ⌊q − mean(three largest o)⌋] with q = mean + 5·sd of the log-normal;
    /// when the lower bound exceeds the upper one the lower bound is returned.</para>
    /// <para><b>Source quirks kept (documented, not "fixed"):</b> (1) the weight of the plateau piece is <c>max((c<sub>min</sub>−r+1)/2, 1)</c>
    /// and the sloped pieces carry a factor 1/2 (their antiderivative is ½·erf-based), so g agrees with the numerical integral of the
    /// trapezoid weight only to ≈ 1 % (integer break points x−1 / x+1); (2) the lower clamp at 0 of the break points x1..x5 is dead code
    /// (the second assignment overwrites the first), negative break points go through <c>ln(x)</c> = −∞; (3) <c>g′</c> is the plain
    /// pdf mass without the weight; (4) NR derivative step is 1 bp, stops when |x′−x| &lt; 0.5, when x′ &lt; x (returns x) or when x′ exceeds the upper bound (returns it);
    /// a zero g(x) at the first point ends NR at x (the source prints a message), a zero g(x+1), a zero slope difference, o+d ≤ 0 (math domain error)
    /// raise in Python and throw <see cref="InvalidOperationException"/> here; (5) fallback to the linear search when the NR result is ≤ lower+1; the linear
    /// search iterates <c>range(⌊lower⌋, ⌊upper⌋, ⌊stepSize⌋)</c> with the integer step but reports (d + (d − stepSize))/2 with the fractional step, returns the
    /// first crossing or the closest approach from above, and a step ⌊stepSize⌋ = 0 raises; (6) default <c>stepSize</c> = min(sd/10, 300);
    /// (7) the source's <c>observations.sort()</c> mutates the caller's list — here a copy is sorted; (8) a non-finite NR iterate (source: endless loop) throws.
    /// <see cref="GapEstimate.StdDevGivenGap"/> is NaN: the log-normal module of mathstats defines no <c>stddev_given_d</c>.
    /// <see cref="GapEstimate.NaiveGap"/> = e<sup>μ+σ²/2</sup> − mean(o) (the naive estimate with the log-normal mean; BESST itself has none here).</para>
    /// </remarks>
    /// <param name="mu">Log-normal μ = ln(median) (<see cref="InsertSizeEstimate.LogNormalMu"/>).</param>
    /// <param name="sigma">Log-normal σ &gt; 0 (<see cref="InsertSizeEstimate.LogNormalSigma"/>).</param>
    /// <param name="readLength">Read length r ≥ 1.</param>
    /// <param name="contig1Length">Length of the first contig (≥ 1).</param>
    /// <param name="contig2Length">Length of the second contig (≥ 1).</param>
    /// <param name="observedDistances">Spanning-pair distances o = o₁ + o₂ (as for <see cref="EstimateGapSize"/>); at least one.</param>
    /// <param name="method">Root finder; BESST default Newton–Raphson.</param>
    /// <param name="stepSize">Linear-search step; 0 (default) = BESST default min(sd/10, 300).</param>
    /// <exception cref="ArgumentNullException"><paramref name="observedDistances"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range or an observation is not finite, or e^σ² overflows.</exception>
    /// <exception cref="InvalidOperationException">The estimator hits a situation in which the BESST source raises (division by zero, log of a non-positive number) or diverges.</exception>
    public static GapEstimate EstimateGapSizeLogNormal(
        double mu, double sigma, int readLength, int contig1Length, int contig2Length,
        IReadOnlyList<double> observedDistances, LogNormalGapMethod method = LogNormalGapMethod.NewtonRaphson, double stepSize = 0)
    {
        ArgumentNullException.ThrowIfNull(observedDistances);
        if (!double.IsFinite(mu))
            throw new ArgumentOutOfRangeException(nameof(mu), mu, "Log-normal mu must be finite.");
        if (!(sigma > 0) || !double.IsFinite(sigma))
            throw new ArgumentOutOfRangeException(nameof(sigma), sigma, "Log-normal sigma must be positive.");
        ArgumentOutOfRangeException.ThrowIfLessThan(readLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig1Length, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig2Length, 1);
        if (!double.IsFinite(stepSize) || stepSize < 0)
            throw new ArgumentOutOfRangeException(nameof(stepSize), stepSize, "Step size must be finite and non-negative.");
        if (observedDistances.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(observedDistances), "At least one spanning pair is required.");
        foreach (double o in observedDistances)
            if (!double.IsFinite(o))
                throw new ArgumentOutOfRangeException(nameof(observedDistances), o, "Observations must be finite.");

        double s2 = sigma * sigma;
        double logNormalMean = Math.Exp(mu + 0.5 * s2);
        double logNormalSd = Math.Sqrt((Math.Exp(s2) - 1) * Math.Exp(2 * mu + s2));
        double cutoff = logNormalMean + 5000 * logNormalSd;
        double upperQuantile = logNormalMean + 5 * logNormalSd;
        double mode = Math.Exp(mu - s2);
        if (!double.IsFinite(cutoff) || !double.IsFinite(mode) || !double.IsFinite(logNormalSd))
            throw new ArgumentOutOfRangeException(nameof(sigma), sigma, "exp(sigma^2) / exp(mu) overflows (OverflowError in the BESST source).");
        double step = stepSize > 0 ? stepSize : Math.Min(logNormalSd / 10.0, 300);

        var obs = observedDistances.OrderBy(o => o).ToArray();
        int n = obs.Length;
        double r = readLength, cMin = Math.Min(contig1Length, contig2Length), cMax = Math.Max(contig1Length, contig2Length);
        double sum = 0;
        foreach (double o in obs) sum += o;
        double naive = logNormalMean - sum / n;

        double maxObsMean = 0;
        for (int i = Math.Max(0, n - 3); i < n; i++) maxObsMean += obs[i];
        maxObsMean /= 3.0; // sum(observations[-3:]) / 3.0 — divides by 3 even for fewer than three observations (source)

        double minGap = Math.Max(Math.Max(-Trunc(obs[0] / 2) + 1, -cMin + Trunc(2 * r)), mode - obs[^1]);
        double qDiff = Trunc(upperQuantile - maxObsMean);
        double maxGap = qDiff > 0 ? qDiff : qDiff / 2;
        if (!double.IsFinite(minGap) || !double.IsFinite(maxGap))
            throw new ArgumentOutOfRangeException(nameof(observedDistances), "The gap bracket is not finite.");
        if (minGap > maxGap)
            return new GapEstimate(minGap, naive, n, false);

        double gap = method == LogNormalGapMethod.Linear
            ? LogNormalLinearSearch(mu, sigma, r, cMin, obs, cMax, minGap, maxGap, step, cutoff)
            : LogNormalNewtonRaphson(mu, sigma, r, cMin, obs, cMax, minGap, maxGap, cutoff);
        if (method == LogNormalGapMethod.NewtonRaphson && gap <= minGap + 1)
            gap = LogNormalLinearSearch(mu, sigma, r, cMin, obs, cMax, minGap, maxGap, step, cutoff);
        return new GapEstimate(gap, naive, n, true);
    }

    /// <summary>
    /// <see cref="EstimateGapSizeLogNormal(double, double, int, int, int, IReadOnlyList{double}, LogNormalGapMethod, double)"/> with the
    /// parameters estimated by <see cref="EstimateInsertSize(IEnumerable{int}, IReadOnlyList{int}?, int, int)"/> (BESST uses it only when that
    /// estimate says the library is log-normal).
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="library"/> is not log-normal.</exception>
    public static GapEstimate EstimateGapSizeLogNormal(
        InsertSizeEstimate library, int readLength, int contig1Length, int contig2Length,
        IReadOnlyList<double> observedDistances, LogNormalGapMethod method = LogNormalGapMethod.NewtonRaphson, double stepSize = 0)
    {
        if (!library.LogNormal)
            throw new ArgumentException("The insert-size estimate is not log-normal (BESST uses the normal GapEst model then).", nameof(library));
        return EstimateGapSizeLogNormal(library.LogNormalMu, library.LogNormalSigma, readLength, contig1Length, contig2Length,
            observedDistances, method, stepSize);
    }

    private static double Trunc(double v) => Math.Truncate(v); // Python int()

    private static InvalidOperationException PythonError(string what) =>
        new($"BESST log-normal gap estimator: {what} (the mathstats source raises here).");

    private static double LnErf(double x) => StatisticsHelper.ErfFdlibm(x); // math.erf (C library erf), see StatisticsHelper.ErfFdlibm

    private static double LnLogIfPositive(double x) => x > 0 ? Math.Log(x) : double.NegativeInfinity;

    private static double LnObservationTerm(double[] obs, double d, double mu, double sigma)
    {
        double s2 = sigma * sigma, val = 0;
        foreach (double o in obs)
        {
            if (!(o + d > 0)) throw PythonError("math domain error: log of a non-positive number");
            val += (mu - s2 - Math.Log(o + d)) / (s2 * (o + d));
        }

        return val;
    }

    private static double LnGPrimePiece(double x, double d, double mu, double s, double cMin, double cMax, double r)
    {
        if (cMax + d + r - x >= 0 && cMin + d + r - x <= 0) return 0;
        if (cMax + d + r - x < 0 && cMin + cMax + d - x > -1) return 0.5 * LnErf((LnLogIfPositive(x) - mu) / (Math.Sqrt(2) * s));
        if (d + 2 * r - x < 1 && cMin + d + r - x > 0) return -0.5 * LnErf((LnLogIfPositive(x) - mu) / (Math.Sqrt(2) * s));
        return 0;
    }

    private static double LnGPiece(double x, double d, double mu, double s, double cMin, double cMax, double r)
    {
        double sq2 = Math.Sqrt(2.0);
        if (cMax + d + r - x >= 0 && cMin + d + r - x <= 0)
            return Math.Max((cMin - r + 1) / 2.0, 1) * LnErf((LnLogIfPositive(x) - mu) / (sq2 * s));
        if (cMax + d + r - x < 0 && cMin + cMax + d - x > -1)
            return 1 / 2.0 * (Math.Exp(s * s / 2.0 + mu) * LnErf((mu - LnLogIfPositive(x) + s * s) / (sq2 * s))
                              - (cMin + cMax + d + 1) * LnErf((mu - LnLogIfPositive(x)) / (sq2 * s)));
        if (d + 2 * r - x < 1 && cMin + d + r - x > 0)
            return -1 / 2.0 * (Math.Exp(s * s / 2.0 + mu) * LnErf(((mu - LnLogIfPositive(x)) + s * s) / (sq2 * s))
                               - (d + 2 * r - 1) * LnErf((mu - LnLogIfPositive(x)) / (sq2 * s)));
        return 0.0;
    }

    // The six break points: only the upper clamp is effective (see the quirk list).
    private static (double x1, double x2, double x3, double x4, double x5, double x6) LnBreakPoints(double d, double cMin, double cMax, double r, double cutoff)
    {
        double Up(double v) => v < cutoff ? v : cutoff;
        return (Up(d + 2 * r), Up(cMin + d + r - 1), Up(cMin + d + r), Up(cMax + d + r), Up(cMax + d + r + 1), Up(cMin + cMax + d));
    }

    private static double LnCalcG(double d, double mu, double s, double cMin, double cMax, double r, double cutoff)
    {
        var (x1, x2, x3, x4, x5, x6) = LnBreakPoints(d, cMin, cMax, r, cutoff);
        return (LnGPiece(x2, d, mu, s, cMin, cMax, r) - LnGPiece(x1, d, mu, s, cMin, cMax, r))
             + (LnGPiece(x4, d, mu, s, cMin, cMax, r) - LnGPiece(x3, d, mu, s, cMin, cMax, r))
             + (LnGPiece(x6, d, mu, s, cMin, cMax, r) - LnGPiece(x5, d, mu, s, cMin, cMax, r));
    }

    private static double LnCalcGPrime(double d, double mu, double s, double cMin, double cMax, double r, double cutoff)
    {
        var (x1, x2, x3, x4, x5, x6) = LnBreakPoints(d, cMin, cMax, r, cutoff);
        return (LnGPrimePiece(x2, d, mu, s, cMin, cMax, r) - LnGPrimePiece(x1, d, mu, s, cMin, cMax, r))
             + (LnGPrimePiece(x4, d, mu, s, cMin, cMax, r) - LnGPrimePiece(x3, d, mu, s, cMin, cMax, r))
             + (LnGPrimePiece(x6, d, mu, s, cMin, cMax, r) - LnGPrimePiece(x5, d, mu, s, cMin, cMax, r));
    }

    private static double LogNormalNewtonRaphson(double mu, double sigma, double r, double cMin, double[] obs, double cMax,
        double dLower, double dUpper, double cutoff)
    {
        int n = obs.Length;
        double x = dLower;
        for (int iteration = 0; iteration <= 100_000; iteration++)
        {
            double o1 = LnObservationTerm(obs, x, mu, sigma);
            double o2 = LnObservationTerm(obs, x + 1, mu, sigma);

            double den1 = LnCalcG(x, mu, sigma, cMin, cMax, r, cutoff);
            double num1 = LnCalcGPrime(x, mu, sigma, cMin, cMax, r, cutoff);
            if (den1 == 0)
            {
                return Math.Min(x, dUpper); // ZeroDivisionError caught by the source: "Setting gap to x"

            }

            double g1 = n * num1 / den1;
            double den2 = LnCalcG(x + 1, mu, sigma, cMin, cMax, r, cutoff);
            double num2 = LnCalcGPrime(x + 1, mu, sigma, cMin, cMax, r, cutoff);
            if (den2 == 0) throw PythonError("division by zero");
            double g2 = n * num2 / den2;

            double oPrime = (o2 - o1) / (x + 1 - x);
            double gPrime = (g2 - g1) / (x + 1 - x);
            double interceptO = (o1 + o2) / 2.0 - oPrime * (x + (x + 1)) / 2.0;
            double interceptG = (g1 + g2) / 2.0 - gPrime * (x + (x + 1)) / 2.0;
            double denom = gPrime - oPrime;
            if (denom == 0) throw PythonError("division by zero");
            double xPrime = (interceptO - interceptG) / denom;
            if (double.IsNaN(xPrime)) throw PythonError("non-finite iterate (endless loop)");

            if (xPrime < x) return Math.Min(x, dUpper);
            if (xPrime > dUpper) return dUpper;
            if (Math.Abs(xPrime - x) < 0.5) return Math.Min(xPrime, dUpper);
            x = xPrime;
        }

        throw PythonError("no convergence");
    }

    private static double LogNormalLinearSearch(double mu, double sigma, double r, double cMin, double[] obs, double cMax,
        double dLower, double dUpper, double stepSize, double cutoff)
    {
        int n = obs.Length;
        long istep = (long)Math.Truncate(stepSize);
        if (istep == 0) throw PythonError("range() step is zero");
        double dMl = dLower;
        bool crossed = false;
        double closest = 4294967296.0; // 2**32
        long start = (long)Math.Truncate(dLower), stop = (long)Math.Truncate(dUpper);
        for (long d = start; istep > 0 ? d < stop : d > stop; d += istep)
        {
            if (crossed) break;
            double gD = LnCalcG(d, mu, sigma, cMin, cMax, r, cutoff);
            double gPrimeD = LnCalcGPrime(d, mu, sigma, cMin, cMax, r, cutoff);
            if (gD == 0) throw PythonError("division by zero");
            double ratio = n * gPrimeD / gD;
            double other = LnObservationTerm(obs, d, mu, sigma);
            if (other < ratio)
            {
                dMl = (d + (d - stepSize)) / 2.0;
                crossed = true;
            }
            else if (other > ratio && other - ratio < closest)
            {
                closest = other - ratio;
                dMl = (d + (d - stepSize)) / 2.0;
            }
        }

        return dMl;
    }
}
