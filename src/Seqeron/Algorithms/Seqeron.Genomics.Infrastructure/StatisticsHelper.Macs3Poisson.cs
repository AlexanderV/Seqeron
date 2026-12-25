namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// MACS3 <c>log10_poisson_cdf_Q_large_lambda(k, lam)</c> (<c>MACS3/Signal/Prob.pyx</c>): log10 P(X &gt; <paramref name="k"/>) for
    /// X ~ Poisson(<paramref name="lambda"/>), i.e. log10 of the upper tail starting at <c>k + 1</c>. The terms
    /// <c>ln P(x) = −λ + x·ln λ − ln x!</c> are added in log space (<c>log_add</c> by <c>log1p(exp(−|Δ|))</c>) from <c>x = k + 1</c>
    /// upwards until a term changes the running sum by less than 1e-5, then the sum is converted to log10 and rounded to 5 decimals
    /// like Python <c>round(·, 5)</c>. This is deliberately the truncated series of MACS3, not the exact tail (that is
    /// <c>RegularizedGammaP(k + 1, λ)</c>): the stop rule and the rounding decide the p-score values bdgpeakcall / callpeak compare,
    /// so it cannot be replaced by <see cref="RegularizedGammaP"/> without losing parity (differences up to ~1e-5 in log10).
    /// </summary>
    /// <param name="k">Observed count (≥ 0).</param>
    /// <param name="lambda">Mean, &gt; 0.</param>
    /// <returns>log10 P(X &gt; k) rounded to 5 decimals (≤ 0).</returns>
    public static double Log10PoissonUpperTailMacs3(int k, double lambda)
    {
        double logLambda = Math.Log(lambda);
        long m = (long)k + 1;
        double sumLog = 0;
        for (long i = 1; i <= m; i++)
            sumLog += Math.Log(i);
        double term = m * logLambda - sumLog;
        double sum = term;
        while (true)
        {
            m++;
            double next = term + logLambda - Math.Log(m);
            double previous = sum;
            sum = previous > next
                ? previous + double.LogP1(Math.Exp(next - previous))
                : next + double.LogP1(Math.Exp(previous - next));
            if (Math.Abs(previous - sum) < 1e-5)
                break;
            term = next;
        }

        return PythonRoundFiveDecimals((sum - lambda) / Math.Log(10));
    }

    /// <summary>
    /// Python 3 <c>round(x, 5)</c>: the double nearest to the decimal that is closest to <paramref name="x"/> (its exact binary value),
    /// ties to even. <c>Math.Round(x * 1e5)</c> alone differs when <c>x * 1e5</c> rounds onto a half-way point; the exact side of the
    /// half-way points is decided with a fused multiply-add (one rounding).
    /// </summary>
    public static double PythonRoundFiveDecimals(double x)
    {
        double n = Math.Round(x * 1e5, MidpointRounding.ToEven);
        double above = Math.FusedMultiplyAdd(x, 1e5, -(n + 0.5));
        if (above > 0 || above == 0 && n % 2 != 0)
            n += 1;
        else
        {
            double below = Math.FusedMultiplyAdd(x, 1e5, -(n - 0.5));
            if (below < 0 || below == 0 && n % 2 != 0)
                n -= 1;
        }

        return n / 1e5;
    }
}
