namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    private const int TuningValueCount = 19;          // λ = 0.05, 0.10, …, 0.95
    private const double SmootherDegreesOfFreedom = 3.0;

    /// <summary>
    /// π₀, the proportion of true null hypotheses, by the smoother method of Storey &amp; Tibshirani (2003, PNAS 100:9440)
    /// with the defaults of Bioconductor <c>qvalue::pi0est</c>: π̂₀(λ) = #{p ≥ λ}/(m(1 − λ)) for λ = 0.05, …, 0.95 is
    /// smoothed by a cubic smoothing spline with 3 degrees of freedom; the estimate is the fitted value at λ = 0.95, at most 1.
    /// </summary>
    /// <param name="pValues">p-values in [0, 1].</param>
    /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
    /// <exception cref="InvalidOperationException">Every p-value is below 0.95, or the estimate is not positive (qvalue stops
    /// in both cases).</exception>
    public static double StoreyPi0(IReadOnlyList<double> pValues)
    {
        var lambda = new double[TuningValueCount];
        var pi0 = new double[TuningValueCount];
        int atLeast = 0;
        for (int k = 0; k < TuningValueCount; k++)
        {
            lambda[k] = Math.Min(0.05 + k * 0.05, 0.95); // R seq(0.05, 0.95, 0.05): the last value is 0.95 itself
            atLeast = CountAtLeast(pValues, lambda[k]);
            pi0[k] = atLeast / (pValues.Count * (1 - lambda[k]));
        }
        if (atLeast == 0)
            throw new InvalidOperationException("The maximum p-value is smaller than the lambda range.");

        double estimate = Math.Min(1.0, SmoothingSplineFit(lambda, pi0, SmootherDegreesOfFreedom)[^1]);
        if (!(estimate > 0.0))
            throw new InvalidOperationException("The estimated pi0 is not positive.");
        return estimate;
    }

    /// <summary>
    /// q-values (Storey &amp; Tibshirani 2003) with π₀ from <see cref="StoreyPi0"/>:
    /// q₍ᵢ₎ = min over j ≥ i of π₀·m·p₍ⱼ₎/j, as Bioconductor <c>qvalue::qvalue(p)$qvalues</c>.
    /// </summary>
    /// <param name="pValues">p-values in [0, 1].</param>
    /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
    /// <exception cref="InvalidOperationException">π₀ cannot be estimated, see <see cref="StoreyPi0"/>.</exception>
    public static double[] StoreyQValues(IReadOnlyList<double> pValues)
        => StoreyQValues(pValues, StoreyPi0(pValues));

    // Fitted values at x (strictly increasing, fewer than 50 points, unit weights, a knot at every point) of the cubic
    // smoothing spline that R smooth.spline(x, y, df = df) documents: minimise ‖y − Xc‖² + λ c'Σc over B-spline coefficients c,
    // Σᵢⱼ = ∫Bᵢ″Bⱼ″, with x scaled to [0, 1], λ = r·256^(3·spar − 1), r = tr(X'X)/tr(Σ), and spar found by Brent's method on
    // [−1.5, 1.5] minimising 3 + (tr S(λ) − df)² (control.spar: tol = 1e−4, eps = 2e−8).
    //
    // Two points are not in the help page and were measured on the output of R 4.3.3:
    //  * the reported ratio r takes both traces over coefficients 3 … n_k − 3 (1-based), and Σ is reproduced only when the
    //    term of the piecewise-linear product in the two increments is weighted 0.333 instead of 1/3;
    //  * the returned fit is the one of the last spar evaluated, which need not be the reported minimiser.
    private static double[] SmoothingSplineFit(double[] x, double[] y, double df)
    {
        const double LowestSpar = -1.5, HighestSpar = 1.5, SparTolerance = 1e-4, SparRelativeTolerance = 2e-8;
        const double IncrementProductWeight = 0.333;

        int n = x.Length, size = n + 2;
        double range = x[n - 1] - x[0];
        double[] sites = Array.ConvertAll(x, v => (v - x[0]) / range);
        var knots = new double[n + 6];
        for (int i = 0; i < knots.Length; i++)
            knots[i] = sites[Math.Clamp(i - 3, 0, n - 1)];

        // Design matrix: basis values at the knot sites (the last site is reached from the left).
        var design = new double[n][];
        for (int row = 0; row < n; row++)
        {
            int span = Math.Min(row, n - 2) + 3;
            design[row] = new double[size];
            for (int j = span - 3; j <= span; j++)
                design[row][j] = BSplineValue(knots, j, 3, sites[row], span);
        }

        // Penalty: B″ is linear on each knot interval, from `start` to `start + increment`.
        var penalty = new double[size, size];
        var start = new double[4];
        var increment = new double[4];
        for (int span = 3; span < n + 2; span++)
        {
            double left = knots[span], width = knots[span + 1] - left;
            for (int k = 0; k < 4; k++)
            {
                start[k] = BSplineSecondDerivative(knots, span - 3 + k, left, span);
                increment[k] = BSplineSecondDerivative(knots, span - 3 + k, knots[span + 1], span) - start[k];
            }
            for (int a = 0; a < 4; a++)
                for (int b = 0; b < 4; b++)
                    penalty[span - 3 + a, span - 3 + b] += width * (start[a] * start[b]
                        + 0.5 * (start[a] * increment[b] + increment[a] * start[b])
                        + IncrementProductWeight * increment[a] * increment[b]);
        }

        var gram = new double[size, size];
        var moment = new double[size];
        for (int row = 0; row < n; row++)
            for (int i = 0; i < size; i++)
            {
                moment[i] += design[row][i] * y[row];
                for (int j = 0; j < size; j++)
                    gram[i, j] += design[row][i] * design[row][j];
            }

        double gramTrace = 0, penaltyTrace = 0;
        for (int i = 2; i < size - 3; i++)
        {
            gramTrace += gram[i, i];
            penaltyTrace += penalty[i, i];
        }
        double ratio = gramTrace / penaltyTrace;

        var system = new double[size, size];
        var fitted = new double[n];
        double Criterion(double spar)
        {
            double lambda = ratio * Math.Pow(256.0, 3.0 * spar - 1.0);
            for (int i = 0; i < size; i++)
                for (int j = 0; j < size; j++)
                    system[i, j] = gram[i, j] + lambda * penalty[i, j];

            double[] coefficients = SolveSymmetricPositiveDefinite(system, moment);
            double trace = 0;
            for (int row = 0; row < n; row++)
            {
                double[] influence = SolveSymmetricPositiveDefinite(system, design[row]);
                double value = 0;
                for (int i = 0; i < size; i++)
                {
                    trace += design[row][i] * influence[i];
                    value += design[row][i] * coefficients[i];
                }
                fitted[row] = value;
            }
            return 3.0 + (df - trace) * (df - trace);
        }

        BrentMinimum(Criterion, LowestSpar, HighestSpar, SparTolerance, SparRelativeTolerance);
        return fitted;
    }

    // Cox–de Boor recursion; `span` is the knot interval [t_span, t_span+1] in which the polynomial piece is taken.
    private static double BSplineValue(double[] t, int i, int degree, double x, int span)
    {
        if (degree == 0)
            return i == span ? 1.0 : 0.0;
        double value = 0.0;
        if (t[i + degree] > t[i])
            value += (x - t[i]) / (t[i + degree] - t[i]) * BSplineValue(t, i, degree - 1, x, span);
        if (t[i + degree + 1] > t[i + 1])
            value += (t[i + degree + 1] - x) / (t[i + degree + 1] - t[i + 1]) * BSplineValue(t, i + 1, degree - 1, x, span);
        return value;
    }

    // Derivative formula of de Boor, applied twice to a cubic B-spline.
    private static double BSplineSecondDerivative(double[] t, int i, double x, int span)
    {
        double Slope(int j) // B′ of degree 2, divided by 2
        {
            double value = 0.0;
            if (t[j + 2] > t[j])
                value += BSplineValue(t, j, 1, x, span) / (t[j + 2] - t[j]);
            if (t[j + 3] > t[j + 1])
                value -= BSplineValue(t, j + 1, 1, x, span) / (t[j + 3] - t[j + 1]);
            return value;
        }

        double second = 0.0;
        if (t[i + 3] > t[i])
            second += Slope(i) / (t[i + 3] - t[i]);
        if (t[i + 4] > t[i + 1])
            second -= Slope(i + 1) / (t[i + 4] - t[i + 1]);
        return 6.0 * second;
    }
}
