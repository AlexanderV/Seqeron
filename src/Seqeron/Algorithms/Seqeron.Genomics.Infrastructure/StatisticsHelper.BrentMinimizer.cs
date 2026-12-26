namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Minimiser of <paramref name="f"/> on [<paramref name="a"/>, <paramref name="b"/>] by Brent's derivative-free method,
    /// reproducing R <c>optimize(f, c(a, b), tol = tol)$minimum</c>.
    /// </summary>
    /// <remarks>
    /// R. P. Brent, <i>Algorithms for Minimization without Derivatives</i> (1973), chapter 5, procedure <c>localmin</c>, in the
    /// arrangement of the public-domain Netlib routine <c>fmin.f</c>. The relative precision is the square root of the double
    /// spacing at 1 (2⁻²⁶), which gives the evaluation points observed when tracing R's <c>optimize</c>. As in R, a value that
    /// is not finite is replaced by the largest double. The direction of a zero step was also taken from R's trace.
    /// </remarks>
    private static double ROptimize(Func<double, double> f, double a, double b, double tol)
        => BrentMinimum(f, a, b, tol, SqrtDoubleSpacing);

    private const double SqrtDoubleSpacing = 1.4901161193847656e-8; // 2⁻²⁶

    // Brent's localmin: two points closer than relativeTolerance·|x| + tolerance/3 are never evaluated.
    private static double BrentMinimum(
        Func<double, double> function, double left, double right, double tolerance, double relativeTolerance)
    {
        double goldenFraction = 0.5 * (3.0 - Math.Sqrt(5.0));

        double Evaluate(double at)
        {
            double value = function(at);
            return double.IsFinite(value) ? value : double.MaxValue;
        }

        // best: lowest value so far; second: next lowest; third: the previous "second".
        double best = left + goldenFraction * (right - left), second = best, third = best;
        double bestValue = Evaluate(best), secondValue = bestValue, thirdValue = bestValue;
        double step = 0.0, stepBeforeLast = 0.0;

        while (true)
        {
            double middle = 0.5 * (left + right);
            double minimumStep = relativeTolerance * Math.Abs(best) + tolerance / 3.0;
            double twiceMinimumStep = 2.0 * minimumStep;
            if (Math.Abs(best - middle) <= twiceMinimumStep - 0.5 * (right - left))
                return best;

            bool golden = true;
            if (Math.Abs(stepBeforeLast) > minimumStep)
            {
                // Vertex of the parabola through the three points, as best + numerator/denominator.
                double s = (best - second) * (bestValue - thirdValue);
                double t = (best - third) * (bestValue - secondValue);
                double numerator = (best - third) * t - (best - second) * s;
                double denominator = 2.0 * (t - s);
                if (denominator > 0.0)
                    numerator = -numerator;
                denominator = Math.Abs(denominator);
                double limit = stepBeforeLast;
                stepBeforeLast = step;

                // Rejections as in fmin.f: a parabola made NaN by huge function values is not rejected.
                bool rejected = Math.Abs(numerator) >= Math.Abs(0.5 * denominator * limit)
                    || numerator <= denominator * (left - best)
                    || numerator >= denominator * (right - best);
                if (!rejected)
                {
                    golden = false;
                    step = numerator / denominator;
                    double candidate = best + step;
                    if (candidate - left < twiceMinimumStep || right - candidate < twiceMinimumStep)
                        step = middle >= best ? minimumStep : -minimumStep;
                }
            }

            if (golden)
            {
                stepBeforeLast = (best >= middle ? left : right) - best;
                step = goldenFraction * stepBeforeLast;
            }

            // A step shorter than the minimum is lengthened; R goes downwards when the step is zero (or NaN).
            double taken = step;
            if (!(Math.Abs(taken) >= minimumStep))
                taken = step > 0.0 ? minimumStep : -minimumStep;
            double next = best + taken;
            double nextValue = Evaluate(next);

            if (nextValue <= bestValue)
            {
                if (next >= best) left = best;
                else right = best;
                (third, thirdValue) = (second, secondValue);
                (second, secondValue) = (best, bestValue);
                (best, bestValue) = (next, nextValue);
                continue;
            }

            if (next < best) left = next;
            else right = next;
            if (nextValue <= secondValue || second == best)
            {
                (third, thirdValue) = (second, secondValue);
                (second, secondValue) = (next, nextValue);
            }
            else if (nextValue <= thirdValue || third == best || third == second)
            {
                (third, thirdValue) = (next, nextValue);
            }
        }
    }
}
