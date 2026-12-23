namespace Seqeron.Genomics.Infrastructure;

/// <summary>Result of <see cref="StatisticsHelper.MinimizeNelderMeadR"/> / <see cref="StatisticsHelper.MinimizeBfgsR"/>.</summary>
/// <param name="Parameters">The best point found (<c>optim(...)$par</c>).</param>
/// <param name="Value">The objective there (<c>$value</c>).</param>
/// <param name="FunctionEvaluations">Number of objective evaluations counted by the algorithm (<c>$counts[1]</c>).</param>
public sealed record OptimResult(double[] Parameters, double Value, int FunctionEvaluations);

public static partial class StatisticsHelper
{
    /// <summary>
    /// R <c>optim(par, fn, method = "Nelder-Mead", control = list(maxit = maxEvaluations))</c>: the routine <c>nmmin</c>
    /// (R src/appl/optim.c; Nash 1990, <i>Compact Numerical Methods for Computers</i>, Algorithm 19) with R's
    /// coefficients α = 1, β = ½, γ = 2 and relative tolerance. A non-finite objective value counts as 1e35, except at
    /// the start, where R stops with an error.
    /// </summary>
    /// <param name="objective">Function to minimise.</param>
    /// <param name="start">Initial parameters (not modified).</param>
    /// <param name="maxEvaluations">R <c>maxit</c> (default 500).</param>
    /// <param name="relativeTolerance">R <c>reltol</c> (default √ε ≈ 1.49e−8).</param>
    /// <exception cref="ArgumentException">A start value or the objective at the start is not finite.</exception>
    public static OptimResult MinimizeNelderMeadR(
        Func<double[], double> objective,
        IReadOnlyList<double> start,
        int maxEvaluations = 500,
        double relativeTolerance = 1.4901161193847656e-8)
    {
        const double Alpha = 1.0, Beta = 0.5, Gamma = 2.0, Big = 1.0e35;
        ArgumentNullException.ThrowIfNull(objective);
        var b = CopyFiniteStart(start);
        int n = b.Length;

        double f = objective((double[])b.Clone());
        if (!double.IsFinite(f))
            throw new ArgumentException("The function cannot be evaluated at the initial parameters.", nameof(start));
        if (maxEvaluations <= 0) return new OptimResult(b, f, 0);

        // Simplex P: column j = vertex j (n coordinates) + value in row n; column n + 1 = centroid.
        var p = new double[n + 1, n + 2];
        int funcount = 1;
        double convergence = relativeTolerance * (Math.Abs(f) + relativeTolerance);
        int n1 = n + 1, c = n + 2;
        p[n, 0] = f;
        for (int i = 0; i < n; i++) p[i, 0] = b[i];

        int l = 1;
        double step = 0.0;
        for (int i = 0; i < n; i++) step = Math.Max(step, 0.1 * Math.Abs(b[i]));
        if (step == 0.0) step = 0.1;

        double size = 0.0;
        for (int j = 2; j <= n1; j++)
        {
            for (int i = 0; i < n; i++) p[i, j - 1] = b[i];
            double trystep = step;
            while (p[j - 2, j - 1] == b[j - 2])
            {
                p[j - 2, j - 1] = b[j - 2] + trystep;
                trystep *= 10;
            }

            size += trystep;
        }

        double oldSize = size;
        bool calculateVertices = true;
        do
        {
            if (calculateVertices)
            {
                for (int j = 0; j < n1; j++)
                {
                    if (j + 1 == l) continue;
                    for (int i = 0; i < n; i++) b[i] = p[i, j];
                    f = Evaluate(b);
                    p[n, j] = f;
                }

                calculateVertices = false;
            }

            double vl = p[n, l - 1], vh = vl;
            int h = l;
            for (int j = 1; j <= n1; j++)
            {
                if (j == l) continue;
                f = p[n, j - 1];
                if (f < vl) { l = j; vl = f; }
                if (f > vh) { h = j; vh = f; }
            }

            if (vh <= vl + convergence) break;

            for (int i = 0; i < n; i++)
            {
                double temp = -p[i, h - 1];
                for (int j = 0; j < n1; j++) temp += p[i, j];
                p[i, c - 1] = temp / n;
            }

            for (int i = 0; i < n; i++) b[i] = (1.0 + Alpha) * p[i, c - 1] - Alpha * p[i, h - 1];
            f = Evaluate(b);
            double vr = f;
            if (vr < vl)
            {
                p[n, c - 1] = f;
                for (int i = 0; i < n; i++)
                {
                    f = Gamma * b[i] + (1 - Gamma) * p[i, c - 1];
                    p[i, c - 1] = b[i];
                    b[i] = f;
                }

                f = Evaluate(b);
                if (f < vr)
                {
                    for (int i = 0; i < n; i++) p[i, h - 1] = b[i];
                    p[n, h - 1] = f;
                }
                else
                {
                    for (int i = 0; i < n; i++) p[i, h - 1] = p[i, c - 1];
                    p[n, h - 1] = vr;
                }
            }
            else
            {
                if (vr < vh)
                {
                    for (int i = 0; i < n; i++) p[i, h - 1] = b[i];
                    p[n, h - 1] = vr;
                }

                for (int i = 0; i < n; i++) b[i] = (1 - Beta) * p[i, h - 1] + Beta * p[i, c - 1];
                f = Evaluate(b);

                if (f < p[n, h - 1])
                {
                    for (int i = 0; i < n; i++) p[i, h - 1] = b[i];
                    p[n, h - 1] = f;
                }
                else if (vr >= vh)
                {
                    // Shrink towards the best vertex.
                    calculateVertices = true;
                    size = 0.0;
                    for (int j = 0; j < n1; j++)
                    {
                        if (j + 1 == l) continue;
                        for (int i = 0; i < n; i++)
                        {
                            p[i, j] = Beta * (p[i, j] - p[i, l - 1]) + p[i, l - 1];
                            size += Math.Abs(p[i, j] - p[i, l - 1]);
                        }
                    }

                    if (size < oldSize) oldSize = size;
                    else break;
                }
            }
        }
        while (funcount <= maxEvaluations);

        var best = new double[n];
        for (int i = 0; i < n; i++) best[i] = p[i, l - 1];
        return new OptimResult(best, p[n, l - 1], funcount);

        double Evaluate(double[] point)
        {
            double value = objective((double[])point.Clone());
            funcount++;
            return double.IsFinite(value) ? value : Big;
        }
    }

    /// <summary>
    /// R <c>optim(par, fn, method = "BFGS")</c> without a gradient function: the variable-metric routine <c>vmmin</c>
    /// (R src/appl/optim.c; Nash 1990, Algorithm 21) with the central-difference gradient of <c>optim</c>
    /// (<c>ndeps = 1e−3</c>), at most <paramref name="maxIterations"/> gradient steps.
    /// </summary>
    /// <param name="objective">Function to minimise.</param>
    /// <param name="start">Initial parameters (not modified).</param>
    /// <param name="maxIterations">R <c>maxit</c> (default 100).</param>
    /// <param name="relativeTolerance">R <c>reltol</c> (default √ε ≈ 1.49e−8).</param>
    /// <param name="gradientStep">R <c>ndeps</c> (default 1e−3).</param>
    /// <exception cref="ArgumentException">A start value, the objective at the start, or a finite difference is not finite.</exception>
    public static OptimResult MinimizeBfgsR(
        Func<double[], double> objective,
        IReadOnlyList<double> start,
        int maxIterations = 100,
        double relativeTolerance = 1.4901161193847656e-8,
        double gradientStep = 1e-3)
    {
        const double StepReduction = 0.2, AcceptTolerance = 0.0001, RelativeTest = 10.0;
        ArgumentNullException.ThrowIfNull(objective);
        var b = CopyFiniteStart(start);
        int n = b.Length;

        double f = objective((double[])b.Clone());
        if (!double.IsFinite(f))
            throw new ArgumentException("The initial value in BFGS is not finite.", nameof(start));
        if (maxIterations <= 0) return new OptimResult(b, f, 1);

        double fmin = f;
        int funcount = 1, gradcount = 1, iteration = 1;
        var g = Gradient(b);
        int lastReset = gradcount, count;
        var t = new double[n];
        var x = new double[n];
        var c = new double[n];
        var h = new double[n, n]; // lower triangle of the inverse-Hessian approximation

        do
        {
            if (lastReset == gradcount)
            {
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < i; j++) h[i, j] = 0.0;
                    h[i, i] = 1.0;
                }
            }

            for (int i = 0; i < n; i++)
            {
                x[i] = b[i];
                c[i] = g[i];
            }

            double gradProjection = 0.0;
            for (int i = 0; i < n; i++)
            {
                double s = 0.0;
                for (int j = 0; j <= i; j++) s -= h[i, j] * g[j];
                for (int j = i + 1; j < n; j++) s -= h[j, i] * g[j];
                t[i] = s;
                gradProjection += s * g[i];
            }

            if (gradProjection < 0.0)
            {
                // Backtracking line search along the downhill direction.
                double stepLength = 1.0;
                bool accepted = false;
                do
                {
                    count = 0;
                    for (int i = 0; i < n; i++)
                    {
                        b[i] = x[i] + stepLength * t[i];
                        if (RelativeTest + x[i] == RelativeTest + b[i]) count++;
                    }

                    if (count < n)
                    {
                        f = objective((double[])b.Clone());
                        funcount++;
                        accepted = double.IsFinite(f) && f <= fmin + gradProjection * stepLength * AcceptTolerance;
                        if (!accepted) stepLength *= StepReduction;
                    }
                }
                while (!(count == n || accepted));

                bool enough = Math.Abs(f - fmin) > relativeTolerance * (Math.Abs(fmin) + relativeTolerance);
                if (!enough)
                {
                    count = n;
                    fmin = f;
                }

                if (count < n)
                {
                    fmin = f;
                    g = Gradient(b);
                    gradcount++;
                    iteration++;
                    double d1 = 0.0;
                    for (int i = 0; i < n; i++)
                    {
                        t[i] = stepLength * t[i];
                        c[i] = g[i] - c[i];
                        d1 += t[i] * c[i];
                    }

                    if (d1 > 0)
                    {
                        double d2 = 0.0;
                        for (int i = 0; i < n; i++)
                        {
                            double s = 0.0;
                            for (int j = 0; j <= i; j++) s += h[i, j] * c[j];
                            for (int j = i + 1; j < n; j++) s += h[j, i] * c[j];
                            x[i] = s;
                            d2 += s * c[i];
                        }

                        d2 = 1.0 + d2 / d1;
                        for (int i = 0; i < n; i++)
                        {
                            for (int j = 0; j <= i; j++)
                                h[i, j] += (d2 * t[i] * t[j] - x[i] * t[j] - t[i] * x[j]) / d1;
                        }
                    }
                    else
                    {
                        lastReset = gradcount;
                    }
                }
                else if (lastReset < gradcount)
                {
                    count = 0;
                    lastReset = gradcount;
                }
            }
            else
            {
                // Uphill search direction: reset, unless just reset.
                count = 0;
                if (lastReset == gradcount) count = n;
                else lastReset = gradcount;
            }

            if (iteration >= maxIterations) break;
            if (gradcount - lastReset > 2 * n) lastReset = gradcount;
        }
        while (count != n || lastReset != gradcount);

        // vmmin leaves the last trial point in b; optim reports it with the best value.
        return new OptimResult(b, fmin, funcount);

        double[] Gradient(double[] point)
        {
            var gradient = new double[n];
            for (int i = 0; i < n; i++)
            {
                gradient[i] = (Shifted(objective, point, i, gradientStep) - Shifted(objective, point, i, -gradientStep)) / (2 * gradientStep);
                if (!double.IsFinite(gradient[i]))
                    throw new ArgumentException("Non-finite finite-difference value.");
            }

            return gradient;
        }
    }

    private static double Shifted(Func<double[], double> objective, double[] point, int index, double shift)
    {
        var probe = (double[])point.Clone();
        probe[index] += shift;
        return objective(probe);
    }

    private static double[] CopyFiniteStart(IReadOnlyList<double> start)
    {
        ArgumentNullException.ThrowIfNull(start);
        if (start.Count == 0 || !start.All(double.IsFinite))
            throw new ArgumentException("The start must hold at least one finite value.", nameof(start));
        return start.ToArray();
    }

    /// <summary>
    /// R <c>optimize(f, c(lower, upper), tol = tolerance)$minimum</c> (Brent 1973, <c>fmin</c>): golden-section search with
    /// parabolic interpolation for the minimum of a function of one variable; a local minimum if there are several.
    /// </summary>
    /// <param name="function">The function; finite on the interval.</param>
    /// <param name="lower">Lower end of the interval.</param>
    /// <param name="upper">Upper end of the interval.</param>
    /// <param name="tolerance">Absolute accuracy; the default of R is <c>.Machine$double.eps^0.25</c> ≈ 1.22e−4.</param>
    /// <exception cref="ArgumentNullException"><paramref name="function"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The interval is empty or not finite, or the tolerance is not positive.</exception>
    public static double MinimizeBrentR(
        Func<double, double> function, double lower, double upper, double tolerance = 0.0001220703125)
    {
        ArgumentNullException.ThrowIfNull(function);
        if (!(double.IsFinite(lower) && double.IsFinite(upper) && lower < upper))
            throw new ArgumentOutOfRangeException(nameof(upper), upper, "The interval must be finite and not empty.");
        if (!(tolerance > 0.0))
            throw new ArgumentOutOfRangeException(nameof(tolerance), tolerance, "The tolerance must be positive.");
        return ROptimize(function, lower, upper, tolerance);
    }
}
