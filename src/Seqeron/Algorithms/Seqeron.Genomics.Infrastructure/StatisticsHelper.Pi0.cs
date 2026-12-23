namespace Seqeron.Genomics.Infrastructure;

// Further pi0 estimators of Bioconductor/StoreyLab qvalue 2.15.0 R/pi0est.R (the smoother is StoreyPi0).
public static partial class StatisticsHelper
{
    /// <summary>
    /// π0 at one tuning value λ, as <c>qvalue::pi0est(p, lambda = λ)</c> (Storey 2002):
    /// min(1, #{p ≥ λ} / (m(1 − λ))).
    /// </summary>
    /// <param name="pValues">p-values in [0, 1].</param>
    /// <param name="lambda">λ in [0, 1).</param>
    /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value or λ is out of range.</exception>
    /// <exception cref="InvalidOperationException">Every p-value is below λ (qvalue: "maximum p-value is smaller than
    /// lambda range").</exception>
    public static double StoreyPi0AtLambda(IReadOnlyList<double> pValues, double lambda)
    {
        if (!(lambda >= 0.0 && lambda < 1.0))
            throw new ArgumentOutOfRangeException(nameof(lambda), lambda, "lambda must be in [0, 1).");
        int atLeast = CountAtLeast(pValues, lambda);
        if (atLeast == 0)
            throw new InvalidOperationException("The maximum p-value is smaller than lambda.");
        return Math.Min(1.0, atLeast / (pValues.Count * (1 - lambda)));
    }

    /// <summary>
    /// π0 by the bootstrap method (Storey, Taylor &amp; Siegmund 2004) in the closed form of
    /// <c>qvalue::pi0est(p, pi0.method = "bootstrap")</c>: π0(λ), λ = 0.05, …, 0.95; minpi0 = its 0.1 quantile
    /// (R type 7); MSE(λ) = W/(m²(1 − λ)²)·(1 − W/m) + (π0(λ) − minpi0)² with W = #{p ≥ λ};
    /// π0 = min(π0(λ) of minimal MSE, 1), and 1 when that is not positive (qvalue warns).
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="pValues"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A p-value is NaN or outside [0, 1].</exception>
    /// <exception cref="InvalidOperationException">Every p-value is below 0.95 (qvalue stops).</exception>
    public static double StoreyPi0Bootstrap(IReadOnlyList<double> pValues)
    {
        const int count = 19;
        var lambda = new double[count];
        var above = new int[count];
        var pi0 = new double[count];
        for (int k = 0; k < count; k++)
        {
            lambda[k] = 0.05 + k * 0.05; // R seq(0.05, 0.95, 0.05)
            above[k] = CountAtLeast(pValues, lambda[k]);
            pi0[k] = above[k] / (pValues.Count * (1 - lambda[k]));
        }
        if (above[count - 1] == 0)
            throw new InvalidOperationException("The maximum p-value is smaller than the lambda range.");

        var sorted = (double[])pi0.Clone();
        Array.Sort(sorted);
        double h = (count - 1) * 0.1;
        int lower = (int)Math.Floor(h);
        double minPi0 = sorted[lower] + (h - lower) * (sorted[lower + 1] - sorted[lower]);

        double m = pValues.Count;
        var mse = new double[count];
        for (int k = 0; k < count; k++)
        {
            double w = above[k];
            mse[k] = w / (m * m * ((1 - lambda[k]) * (1 - lambda[k]))) * (1 - w / m)
                + (pi0[k] - minPi0) * (pi0[k] - minPi0);
        }
        double best = mse.Min();
        double estimate = Math.Min(1.0, pi0.Where((_, k) => mse[k] == best).Min());
        return estimate > 0 ? estimate : 1.0;
    }

    /// <summary>
    /// q-values for a given π0 (<c>qvalue::qvalue(p, pi0 = π0)$qvalues</c>): π0 times the Benjamini–Hochberg adjustment.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">π0 is not in (0, 1], or a p-value is out of range.</exception>
    public static double[] StoreyQValues(IReadOnlyList<double> pValues, double pi0)
    {
        if (!(pi0 > 0.0 && pi0 <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(pi0), pi0, "pi0 must be in (0, 1].");
        double[] q = BenjaminiHochbergAdjust(pValues);
        for (int i = 0; i < q.Length; i++)
            q[i] *= pi0;
        return q;
    }

    private static int CountAtLeast(IReadOnlyList<double> pValues, double lambda)
    {
        ArgumentNullException.ThrowIfNull(pValues);
        if (pValues.Count == 0)
            throw new ArgumentException("At least one p-value is required.", nameof(pValues));
        int atLeast = 0;
        for (int i = 0; i < pValues.Count; i++)
        {
            double p = pValues[i];
            if (!(p >= 0.0 && p <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(pValues), p, "p-values must be in [0, 1].");
            if (p >= lambda) atLeast++;
        }
        return atLeast;
    }
}
