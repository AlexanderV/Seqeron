namespace Seqeron.Genomics.Infrastructure;

/// <summary>P-value adjustment methods of R <c>stats::p.adjust</c>.</summary>
public enum PAdjustMethod
{
    /// <summary>Holm (1979) step-down family-wise error rate.</summary>
    Holm,
    /// <summary>Hochberg (1988) step-up family-wise error rate.</summary>
    Hochberg,
    /// <summary>Hommel (1988) family-wise error rate.</summary>
    Hommel,
    /// <summary>Bonferroni family-wise error rate.</summary>
    Bonferroni,
    /// <summary>Benjamini–Hochberg (1995) false discovery rate (R <c>"BH"</c> and its alias <c>"fdr"</c>).</summary>
    BenjaminiHochberg,
    /// <summary>Benjamini–Yekutieli (2001) false discovery rate under dependence.</summary>
    BenjaminiYekutieli,
    /// <summary>No adjustment.</summary>
    None
}

public static partial class StatisticsHelper
{
    /// <summary>
    /// R <c>p.adjust(p, method)</c> (stats/R/p.adjust.R) for complete p-value vectors (n = length); results in input order.
    /// As in R a single value is returned unchanged and Hommel with two values equals Hochberg.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="pValues"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1], or the method is undefined.</exception>
    public static double[] AdjustPValues(IReadOnlyList<double> pValues, PAdjustMethod method)
    {
        ArgumentNullException.ThrowIfNull(pValues);
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown adjustment method.");
        int n = pValues.Count;
        var p = new double[n];
        for (int i = 0; i < n; i++)
        {
            p[i] = pValues[i];
            if (!(p[i] >= 0.0 && p[i] <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(pValues), p[i], "p-values must be in [0, 1].");
        }

        if (method == PAdjustMethod.BenjaminiHochberg)
            return BenjaminiHochbergAdjust(p);
        if (n <= 1 || method == PAdjustMethod.None)
            return p;
        if (n == 2 && method == PAdjustMethod.Hommel)
            method = PAdjustMethod.Hochberg;

        var result = new double[n];
        if (method == PAdjustMethod.Bonferroni)
        {
            for (int i = 0; i < n; i++)
                result[i] = Math.Min(1.0, n * p[i]);
            return result;
        }

        var order = Enumerable.Range(0, n).OrderBy(i => p[i]).ToArray(); // ascending, stable
        switch (method)
        {
            case PAdjustMethod.Holm:
                {
                    double running = 0;
                    for (int i = 0; i < n; i++)
                    {
                        running = Math.Max(running, (n - i) * p[order[i]]);
                        result[order[i]] = Math.Min(1.0, running);
                    }
                    break;
                }
            case PAdjustMethod.Hochberg:
                {
                    double running = double.PositiveInfinity;
                    for (int i = n - 1; i >= 0; i--)
                    {
                        running = Math.Min(running, (n - i) * p[order[i]]);
                        result[order[i]] = Math.Min(1.0, running);
                    }
                    break;
                }
            case PAdjustMethod.BenjaminiYekutieli:
                {
                    double harmonic = 0;
                    for (int i = 1; i <= n; i++) harmonic += 1.0 / i;
                    double running = double.PositiveInfinity;
                    for (int i = n - 1; i >= 0; i--)
                    {
                        running = Math.Min(running, harmonic * n / (i + 1) * p[order[i]]);
                        result[order[i]] = Math.Min(1.0, running);
                    }
                    break;
                }
            default: // Hommel
                {
                    var s = order.Select(i => p[i]).ToArray();
                    double first = double.PositiveInfinity;
                    for (int i = 0; i < n; i++) first = Math.Min(first, n * s[i] / (i + 1));
                    var q = new double[n];
                    var pa = new double[n];
                    Array.Fill(q, first);
                    Array.Fill(pa, first);
                    for (int j = n - 1; j >= 2; j--)
                    {
                        // ij = 1..(n−j+1), i2 = (n−j+2)..n (R, 1-based); q1 = min(j·p[i2]/(2..j)).
                        double q1 = double.PositiveInfinity;
                        for (int k = n - j + 1, d = 2; k < n; k++, d++) q1 = Math.Min(q1, j * s[k] / d);
                        for (int k = 0; k <= n - j; k++) q[k] = Math.Min(j * s[k], q1);
                        for (int k = n - j + 1; k < n; k++) q[k] = q[n - j];
                        for (int k = 0; k < n; k++) pa[k] = Math.Max(pa[k], q[k]);
                    }
                    for (int i = 0; i < n; i++) result[order[i]] = Math.Max(pa[i], s[i]);
                    break;
                }
        }
        return result;
    }

    /// <summary>
    /// Two-sided mid-p value of the 2×2 table [[a, b], [c, d]] under the central hypergeometric distribution
    /// (methylKit <c>midPval</c>): 2·min(P(X &lt; a) + ½P(X = a), P(X &gt; a) + ½P(X = a)).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A cell is negative.</exception>
    public static double FisherMidPValue(long a, long b, long c, long d)
    {
        if (a < 0 || b < 0 || c < 0 || d < 0)
            throw new ArgumentOutOfRangeException(nameof(a), "Contingency-table cells must be non-negative.");
        long row1 = a + b, row2 = c + d, col1 = a + c;
        long lo = Math.Max(0, col1 - row2), hi = Math.Min(row1, col1);
        double half = 0.5 * FisherTableProbability(a, b, c, d);
        double left = half, right = half;
        for (long x = a - 1; x >= lo; x--)
        {
            double term = FisherTableProbability(x, row1 - x, col1 - x, row2 - (col1 - x));
            left += term;
            if (term < 1e-18 * left && x < (double)row1 * col1 / Math.Max(1, row1 + row2)) break; // past the mode: negligible
        }
        for (long x = a + 1; x <= hi; x++)
        {
            double term = FisherTableProbability(x, row1 - x, col1 - x, row2 - (col1 - x));
            right += term;
            if (term < 1e-18 * right && x > (double)row1 * col1 / Math.Max(1, row1 + row2)) break;
        }
        return Math.Min(1.0, 2.0 * Math.Min(left, right));
    }

    // ---------------------------------------------------------------- Storey q-values (Bioconductor qvalue)

    /// <summary>
    /// Proportion of true null hypotheses by Storey &amp; Tibshirani (2003) as Bioconductor <c>qvalue::pi0est</c> with its
    /// defaults: π0(λ) = #{p ≥ λ}/(m(1 − λ)) for λ = 0.05, 0.10, …, 0.95, smoothed by a cubic smoothing spline with 3
    /// degrees of freedom (R <c>smooth.spline(lambda, pi0, df = 3)</c>), π0 = min(fit at λ = 0.95, 1).
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
    /// <exception cref="InvalidOperationException">The estimate is ≤ 0 (qvalue's "The estimated pi0 &lt;= 0" error).</exception>
    public static double StoreyPi0(IReadOnlyList<double> pValues)
    {
        ArgumentNullException.ThrowIfNull(pValues);
        int m = pValues.Count;
        if (m == 0)
            throw new ArgumentException("At least one p-value is required.", nameof(pValues));
        for (int i = 0; i < m; i++)
        {
            if (!(pValues[i] >= 0.0 && pValues[i] <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(pValues), pValues[i], "p-values must be in [0, 1].");
        }

        const int count = 19;
        var lambda = new double[count];
        var pi0 = new double[count];
        for (int k = 0; k < count; k++)
        {
            lambda[k] = 0.05 + k * 0.05; // R seq(0.05, 0.95, 0.05)
            int atLeast = 0;
            for (int i = 0; i < m; i++)
                if (pValues[i] >= lambda[k]) atLeast++;
            pi0[k] = atLeast / (m * (1 - lambda[k]));
        }

        double estimate = Math.Min(SmoothingSplineFit(lambda, pi0, 3.0)[count - 1], 1.0);
        if (!(estimate > 0))
            throw new InvalidOperationException("The estimated pi0 <= 0: the p-values do not support Storey's estimate.");
        return estimate;
    }

    /// <summary>
    /// Storey q-values (Bioconductor <c>qvalue::qvalue(p)$qvalues</c> with defaults, the methylKit <c>adjust = "qvalue"</c>):
    /// <see cref="StoreyPi0"/> times the Benjamini–Hochberg adjustment.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
    /// <exception cref="InvalidOperationException">π0 ≤ 0.</exception>
    public static double[] StoreyQValues(IReadOnlyList<double> pValues)
    {
        double[] q = BenjaminiHochbergAdjust(pValues);
        if (q.Length == 0)
            return q;
        double pi0 = StoreyPi0(pValues);
        for (int i = 0; i < q.Length; i++)
            q[i] *= pi0;
        return q;
    }

    // R smooth.spline(x, y, df = df) for strictly increasing x, unit weights and fewer than 50 points (all x are knots):
    // fitted values at x. Port of stats/src/sbart.c, sgram.f, stxwx.f and sslvrg.f (R 4.3.3): cubic B-spline basis on the
    // scaled x, penalty matrix with sgram's linear approximation of B'' (its 0.3330 constant), lambda =
    // tr(X'X)/tr(Sigma) * 16^(6 spar − 2) over indices 3..nk−3, spar found by Brent's fmin on (df − sum of leverages)²
    // in [−1.5, 1.5] with tol 1e-4, eps 2e-8.
    private static double[] SmoothingSplineFit(double[] x, double[] y, double df)
    {
        int n = x.Length, nk = n + 2;
        double range = x[n - 1] - x[0];
        var knot = new double[nk + 4];
        for (int i = 0; i < n; i++)
            knot[i + 3] = (x[i] - x[0]) / range;
        for (int i = n + 3; i < nk + 4; i++)
            knot[i] = knot[n + 2];

        var design = new double[n, nk];
        for (int i = 0; i < n; i++)
        {
            int left = Math.Min(i + 3, nk - 1); // knot[left] = x_i (the last point uses the interval to its left)
            var b = BSplineValues(knot, left, knot[i + 3]);
            for (int r = 0; r < 4; r++)
                design[i, left - 3 + r] = b[r];
        }

        var gram = new double[nk, nk];
        for (int left = 3; left < nk; left++)
        {
            double h = knot[left + 1] - knot[left];
            if (h <= 0) continue;
            double[] d1 = BSplineSecondDerivatives(knot, left, knot[left]);
            double[] d2 = BSplineSecondDerivatives(knot, left, knot[left + 1]);
            for (int r = 0; r < 4; r++)
                for (int s = 0; s < 4; s++)
                {
                    double yr = d1[r], ys = d1[s], sr = d2[r] - yr, ss = d2[s] - ys;
                    gram[left - 3 + r, left - 3 + s] += h * (yr * ys + (sr * ys + ss * yr) * 0.5 + sr * ss * 0.3330);
                }
        }

        var xtx = new double[nk, nk];
        var xty = new double[nk];
        for (int i = 0; i < n; i++)
            for (int a = 0; a < nk; a++)
            {
                xty[a] += design[i, a] * y[i];
                for (int b = 0; b < nk; b++) xtx[a, b] += design[i, a] * design[i, b];
            }

        double traceData = 0, tracePenalty = 0;
        for (int i = 2; i < nk - 3; i++)
        {
            traceData += xtx[i, i];
            tracePenalty += gram[i, i];
        }
        double ratio = traceData / tracePenalty;

        (double[] Fitted, double Criterion) Evaluate(double spar)
        {
            var fitted = new double[n];
            double lam = ratio * Math.Pow(16.0, spar * 6.0 - 2.0);
            var a = new double[nk, nk];
            for (int i = 0; i < nk; i++)
                for (int j = 0; j < nk; j++) a[i, j] = xtx[i, j] + lam * gram[i, j];

            double[] coefficients = SolveSymmetricPositiveDefinite(a, xty);
            double trace = 0;
            var column = new double[nk];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < nk; j++) column[j] = design[i, j];
                double[] inverseColumn = SolveSymmetricPositiveDefinite(a, column);
                double value = 0;
                for (int j = 0; j < nk; j++)
                {
                    trace += column[j] * inverseColumn[j];
                    value += column[j] * coefficients[j];
                }
                fitted[i] = value;
            }
            return (fitted, 3 + (df - trace) * (df - trace));
        }

        // As sbart.c, the returned fit is that of the LAST spar evaluated by the search, not of the best one.
        double[] last = Array.Empty<double>();
        SbartMinimize(spar =>
        {
            var (fitted, criterion) = Evaluate(spar);
            last = fitted;
            return criterion;
        }, -1.5, 1.5, 1e-4, 2e-8, 500);
        return last;
    }

    // Values of the four cubic B-splines that are non-zero on [t[left], t[left+1]], at u.
    private static double[] BSplineValues(double[] t, int left, double u, int order = 4)
    {
        var v = new double[order];
        v[0] = 1.0;
        for (int k = 1; k < order; k++)
        {
            double saved = 0.0;
            for (int r = 0; r < k; r++)
            {
                double right = t[left + r + 1] - u, leftDelta = u - t[left + r + 1 - k];
                double temp = v[r] / (right + leftDelta);
                v[r] = saved + right * temp;
                saved = leftDelta * temp;
            }
            v[k] = saved;
        }
        return v;
    }

    // Second derivatives of those four cubic B-splines at u (from the linear B-splines on the same interval).
    private static double[] BSplineSecondDerivatives(double[] t, int left, double u)
    {
        double[] linear = BSplineValues(t, left, u, 2); // B_{left−1,2}, B_{left,2}
        var quadraticDerivative = new double[3];        // B'_{left−2..left, 3}
        for (int r = 0; r < 3; r++)
        {
            int j = left - 2 + r;
            double first = r >= 1 ? linear[r - 1] / (t[j + 2] - t[j]) : 0.0;
            double second = r <= 1 ? linear[r] / (t[j + 3] - t[j + 1]) : 0.0;
            quadraticDerivative[r] = 2.0 * (first - second);
        }

        var result = new double[4];                     // B''_{left−3..left, 4}
        for (int r = 0; r < 4; r++)
        {
            int j = left - 3 + r;
            double first = r >= 1 ? quadraticDerivative[r - 1] / (t[j + 3] - t[j]) : 0.0;
            double second = r <= 2 ? quadraticDerivative[r] / (t[j + 4] - t[j + 1]) : 0.0;
            result[r] = 3.0 * (first - second);
        }
        return result;
    }

    // The golden-section / parabolic search of sbart.c (Brent fmin with tolerance eps·|x| + tol/3 and an iteration limit).
    private static void SbartMinimize(Func<double, double> f, double a, double b, double tol, double eps, int maxIterations)
    {
        const double golden = 0.381966011250105151795413165634;
        double v = a + golden * (b - a), w = v, x = v, e = 0.0, d = 0.0;
        double fx = f(x), fv = fx, fw = fx;
        int iteration = 0;
        while (true)
        {
            double middle = (a + b) * 0.5;
            double tol1 = eps * Math.Abs(x) + tol / 3.0, tol2 = tol1 * 2.0;
            ++iteration;
            if (Math.Abs(x - middle) <= tol2 - (b - a) * 0.5 || iteration > maxIterations)
                return;

            bool parabolic = false;
            if (Math.Abs(e) > tol1)
            {
                double r = (x - w) * (fx - fv);
                double q = (x - v) * (fx - fw);
                double p = (x - v) * q - (x - w) * r;
                q = (q - r) * 2.0;
                if (q > 0) p = -p;
                q = Math.Abs(q);
                r = e;
                e = d;
                if (!(Math.Abs(p) >= Math.Abs(0.5 * q * r) || q == 0) && !(p <= q * (a - x) || p >= q * (b - x)))
                {
                    d = p / q;
                    double candidate = x + d;
                    if (candidate - a < tol2 || b - candidate < tol2)
                        d = CopySignOf(tol1, middle - x);
                    parabolic = true;
                }
            }
            if (!parabolic)
            {
                e = x >= middle ? a - x : b - x;
                d = golden * e;
            }

            double u = x + (Math.Abs(d) >= tol1 ? d : CopySignOf(tol1, d));
            double fu = f(u);
            if (fu <= fx)
            {
                if (u >= x) a = x; else b = x;
                v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
            }
            else
            {
                if (u < x) a = u; else b = u;
                if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
                else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
            }
        }

        static double CopySignOf(double magnitude, double sign) => sign >= 0 ? Math.Abs(magnitude) : -Math.Abs(magnitude);
    }

    // ---------------------------------------------------------------- limma variance squeezing (Smyth 2004)

    /// <summary>
    /// Trigamma function ψ′(x), x &gt; 0: recurrence ψ′(x) = ψ′(x + 1) + 1/x² up to x ≥ 10, then the asymptotic series
    /// 1/x + 1/(2x²) + Σ B₂ₖ/x^(2k+1) through B₁₄.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="x"/> is not a finite positive number.</exception>
    public static double Trigamma(double x)
    {
        if (!(x > 0) || double.IsPositiveInfinity(x))
            throw new ArgumentOutOfRangeException(nameof(x), x, "Trigamma is implemented for finite x > 0.");
        double result = 0.0;
        while (x < 10.0)
        {
            result += 1.0 / (x * x);
            x += 1.0;
        }
        double inv = 1.0 / x, inv2 = inv * inv;
        double series = 1.0 / 6 - inv2 * (1.0 / 30 - inv2 * (1.0 / 42 - inv2 * (1.0 / 30
            - inv2 * (5.0 / 66 - inv2 * (691.0 / 2730 - inv2 * (7.0 / 6))))));
        return result + inv + 0.5 * inv2 + inv * inv2 * series;
    }

    // ψ″(x), x > 0 (only used for the Newton step of TrigammaInverse).
    private static double Tetragamma(double x)
    {
        double result = 0.0;
        while (x < 10.0)
        {
            result -= 2.0 / (x * x * x);
            x += 1.0;
        }
        double inv = 1.0 / x, inv2 = inv * inv;
        return result - inv2 - inv * inv2 - inv2 * inv2 * (0.5 - inv2 * (1.0 / 6 - inv2 * (1.0 / 6 - inv2 * (3.0 / 10 - inv2 * (5.0 / 6)))));
    }

    // limma trigammaInverse: solve trigamma(y) = x.
    private static double TrigammaInverse(double x)
    {
        if (x > 1e7) return 1.0 / Math.Sqrt(x);
        if (x < 1e-6) return 1.0 / x;
        double y = 0.5 + 1.0 / x;
        for (int iteration = 0; iteration <= 50; iteration++)
        {
            double tri = Trigamma(y);
            double step = tri * (1 - tri / x) / Tetragamma(y);
            y += step;
            if (-step / y < 1e-8) break;
        }
        return y;
    }

    /// <summary>Result of <see cref="EstimateVariancePrior"/>.</summary>
    /// <param name="DegreesOfFreedom">Prior degrees of freedom d₀ (may be +∞).</param>
    /// <param name="Variance">Prior variance s₀².</param>
    public readonly record struct VariancePrior(double DegreesOfFreedom, double Variance);

    /// <summary>
    /// Empirical-Bayes prior of a set of residual variances: the hyper-parameters <c>df.prior</c>, <c>var.prior</c> of
    /// limma <c>squeezeVar(var, df)</c> (Smyth 2004; limma 4.0.1). When all positive df are equal the moment estimator
    /// <c>fitFDist</c> is used, otherwise the maximum-likelihood <c>fitFDistUnequalDF1</c> (R <c>optimize</c> on
    /// [0.5, 0.9998]). Fewer than three variances give d₀ = 0 (no squeezing).
    /// </summary>
    /// <param name="variances">Sample variances (≥ 0; entries with df = 0 are ignored).</param>
    /// <param name="degreesOfFreedom">Residual df of each variance (≥ 0).</param>
    public static VariancePrior EstimateVariancePrior(IReadOnlyList<double> variances, IReadOnlyList<double> degreesOfFreedom)
    {
        ArgumentNullException.ThrowIfNull(variances);
        ArgumentNullException.ThrowIfNull(degreesOfFreedom);
        int n = variances.Count;
        if (n != degreesOfFreedom.Count)
            throw new ArgumentException("One degrees-of-freedom value per variance is required.", nameof(degreesOfFreedom));
        if (n < 3)
            return new VariancePrior(0, 0);

        var df = degreesOfFreedom.ToArray();
        var v = new double[n];
        for (int i = 0; i < n; i++)
        {
            v[i] = df[i] == 0 ? 0 : variances[i];
            if (!(df[i] >= 0) || !(v[i] >= 0) || double.IsPositiveInfinity(v[i]))
                throw new ArgumentOutOfRangeException(nameof(variances), variances[i], "Variances must be finite and non-negative with df ≥ 0.");
        }

        var positive = df.Where(d => d > 0).ToArray();
        if (positive.Length == 0)
            return new VariancePrior(0, 0);
        return positive.Min() == positive.Max() ? FitFDistMoments(v, df) : FitFDistMaximumLikelihood(v, df);
    }

    private static double LogMinusDigamma(double x) => Math.Log(x) - Digamma(x);

    // limma fitFDist without covariate.
    private static VariancePrior FitFDistMoments(double[] variances, double[] df)
    {
        var index = Enumerable.Range(0, df.Length).Where(i => double.IsFinite(df[i]) && df[i] > 1e-15).ToArray();
        if (index.Length == 1)
            return new VariancePrior(0, variances[index[0]]);

        var x = index.Select(i => variances[i]).ToArray();
        double median = Median(x);
        if (median == 0) median = 1;
        for (int k = 0; k < x.Length; k++)
            x[k] = Math.Max(x[k], 1e-5 * median);

        var e = new double[x.Length];
        for (int k = 0; k < x.Length; k++)
            e[k] = Math.Log(x[k]) + LogMinusDigamma(df[index[k]] / 2);
        double mean = RMean(e);
        double spread = e.Sum(t => (t - mean) * (t - mean)) / (x.Length - 1);
        spread -= index.Average(i => Trigamma(df[i] / 2));

        if (spread > 0)
        {
            double df2 = 2 * TrigammaInverse(spread);
            return new VariancePrior(df2, Math.Exp(mean - LogMinusDigamma(df2 / 2)));
        }
        return new VariancePrior(double.PositiveInfinity, RMean(x));
    }

    // limma fitFDistUnequalDF1 without covariate, robustness or prior weights of its own.
    private static VariancePrior FitFDistMaximumLikelihood(double[] variances, double[] degreesOfFreedom)
    {
        int n = variances.Length;
        var df1 = (double[])degreesOfFreedom.Clone();
        var weight = new double[n];
        for (int i = 0; i < n; i++)
        {
            weight[i] = 1;
            if (df1[i] < 0.01) { weight[i] = 0; df1[i] = 1; }
        }

        var informative = Enumerable.Range(0, n).Where(i => variances[i] > 0 && weight[i] != 0).ToArray();
        if (informative.Length < 2)
            return new VariancePrior(0, 0); // limma: NA (no information to squeeze towards)

        double median = Median(informative.Select(i => variances[i]).ToArray());
        var x = variances.Select(v => Math.Max(v, 1e-12 * median)).ToArray();
        var d1 = df1.Select(d => d / 2).ToArray();
        double sumW = 0, sumWe = 0;
        for (int i = 0; i < n; i++)
        {
            double w = (informative.Length == 2 ? 1.0 : weight[i]) / Trigamma(d1[i]);
            sumW += w;
            sumWe += w * (Math.Log(x[i]) + LogMinusDigamma(d1[i]));
        }
        double emean = sumWe / sumW;

        double MinusTwiceLogLikelihood(double parameter)
        {
            double d2 = parameter / (1 - parameter);
            double d2s20 = d2 * Math.Exp(emean - LogMinusDigamma(d2));
            var terms = new double[n];
            for (int i = 0; i < n; i++)
            {
                terms[i] = (informative.Length == 2 ? 1.0 : weight[i])
                    * (-(d1[i] + d2) * Log1P(d1[i] * x[i] / d2s20) - d1[i] * Math.Log(d2s20) + LogGamma(d1[i] + d2) - LogGamma(d2));
            }
            return -2 * ExtendedPrecisionSum(terms);
        }

        double minimum = ROptimize(MinusTwiceLogLikelihood, 0.5, 0.9998, Math.Pow(Math.Pow(2, -52), 0.25));
        double half = minimum / (1 - minimum);
        return new VariancePrior(2 * half, Math.Exp(emean - LogMinusDigamma(half)));
    }

    // R optimize(): Brent_fmin (stats/src/optimize.c).
    private static double ROptimize(Func<double, double> f, double a, double b, double tol)
    {
        double c = (3.0 - Math.Sqrt(5.0)) * 0.5;
        double eps = Math.Sqrt(Math.Pow(2, -52));
        double v = a + c * (b - a), w = v, x = v, d = 0, e = 0;
        double fx = f(x), fv = fx, fw = fx, tol3 = tol / 3.0;
        while (true)
        {
            double middle = (a + b) * 0.5, tol1 = eps * Math.Abs(x) + tol3, t2 = tol1 * 2.0;
            if (Math.Abs(x - middle) <= t2 - (b - a) * 0.5)
                return x;
            double p = 0, q = 0, r = 0;
            if (Math.Abs(e) > tol1)
            {
                r = (x - w) * (fx - fv);
                q = (x - v) * (fx - fw);
                p = (x - v) * q - (x - w) * r;
                q = (q - r) * 2.0;
                if (q > 0) p = -p; else q = -q;
                r = e;
                e = d;
            }
            double u;
            if (Math.Abs(p) >= Math.Abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x))
            {
                e = x < middle ? b - x : a - x;
                d = c * e;
            }
            else
            {
                d = p / q;
                u = x + d;
                if (u - a < t2 || b - u < t2)
                    d = x >= middle ? -tol1 : tol1;
            }
            if (Math.Abs(d) >= tol1)
                u = x + d;
            else
                u = x + Math.CopySign(tol1, d > 0 ? 1.0 : -1.0);
            double fu = f(u);
            if (fu <= fx)
            {
                if (u < x) b = x; else a = x;
                v = w; w = x; x = u; fv = fw; fw = fx; fx = fu;
            }
            else
            {
                if (u < x) a = u; else b = u;
                if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
                else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
            }
        }
    }
}
