namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>
    /// Result of <see cref="FitBinomialLogitIrls"/>.
    /// </summary>
    /// <param name="Coefficients">Fitted coefficients, one per design column; <see cref="double.NaN"/> for an aliased column (R <c>NA</c>).</param>
    /// <param name="FittedValues">Fitted probabilities (R <c>fitted(glm)</c>).</param>
    /// <param name="Deviance">Residual deviance (R <c>deviance</c>).</param>
    /// <param name="NullDeviance">Deviance of the intercept-only model (R <c>null.deviance</c>; the design is assumed to contain an intercept).</param>
    /// <param name="Rank">Numerical rank of the weighted design in the last iteration (R <c>rank</c>).</param>
    /// <param name="ResidualDegreesOfFreedom">n − <paramref name="Rank"/> (R <c>df.residual</c>).</param>
    /// <param name="Iterations">IRLS iterations.</param>
    /// <param name="Converged">Whether the deviance criterion was met within the iteration limit.</param>
    public sealed record BinomialGlmFit(
        double[] Coefficients,
        double[] FittedValues,
        double Deviance,
        double NullDeviance,
        int Rank,
        int ResidualDegreesOfFreedom,
        int Iterations,
        bool Converged);

    /// <summary>
    /// Binomial GLM with logit link for grouped data: R <c>glm.fit(x, proportions, weights = trials, family = binomial())</c>
    /// — start <c>mustart = (w·y + 0.5)/(w + 1)</c>, the IRLS iteration of <see cref="FitLogisticRegressionIrls(double[,], double[], int, double)"/>
    /// with prior weights w, deviance <c>Σ 2·w·[y·ln(y/μ) + (1 − y)·ln((1 − y)/(1 − μ))]</c>, stop at
    /// <c>|Δdev|/(|dev| + 0.1) &lt; 1e−8</c> or 25 iterations. The weighted least squares is solved by Householder QR with
    /// R's rank tolerance (1e−11 on the column norm); as in R an aliased column is left out (coefficient <c>NA</c>). The design matrix must contain an intercept column (the null deviance
    /// is that of the weighted mean).
    /// </summary>
    /// <param name="x">Design matrix (n × p), intercept column included.</param>
    /// <param name="proportions">Observed success fractions in [0, 1].</param>
    /// <param name="trials">Positive binomial denominators (prior weights).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The lengths disagree or there are no rows.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A proportion is outside [0, 1] or a trial count is not positive.</exception>
    public static BinomialGlmFit FitBinomialLogitIrls(double[,] x, double[] proportions, double[] trials)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(proportions);
        ArgumentNullException.ThrowIfNull(trials);
        int n = proportions.Length, p = x.GetLength(1);
        if (n == 0 || x.GetLength(0) != n || trials.Length != n)
            throw new ArgumentException("The design matrix, proportions and trials must have the same (non-zero) number of rows.", nameof(x));

        double sumTrials = 0, sumSuccesses = 0;
        var mustart = new double[n];
        for (int i = 0; i < n; i++)
        {
            if (!(proportions[i] >= 0.0 && proportions[i] <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(proportions), proportions[i], "Proportions must be in [0, 1].");
            if (!(trials[i] > 0.0) || double.IsPositiveInfinity(trials[i]))
                throw new ArgumentOutOfRangeException(nameof(trials), trials[i], "Trial counts must be positive.");
            mustart[i] = (trials[i] * proportions[i] + 0.5) / (trials[i] + 1.0);
            sumTrials += trials[i];
            sumSuccesses += trials[i] * proportions[i];
        }

        double Deviance(double[] mu)
        {
            static double YLogY(double y, double m) => y != 0.0 ? y * Math.Log(y / m) : 0.0;
            double dev = 0;
            for (int i = 0; i < n; i++)
                dev += 2.0 * trials[i] * (YLogY(proportions[i], mu[i]) + YLogY(1 - proportions[i], 1 - mu[i]));
            return dev;
        }

        var mean = new double[n];
        Array.Fill(mean, sumSuccesses / sumTrials);
        double nullDeviance = Deviance(mean);

        var aliased = new bool[p];
        var fit = IrlsCore(x, proportions, trials, mustart, Deviance,
            (design, z, w) => SolveWeightedLeastSquaresQr(design, z, w, aliased), 25, 1e-8);

        var fitted = new double[n];
        for (int i = 0; i < n; i++)
        {
            double eta = 0;
            for (int j = 0; j < p; j++) eta += x[i, j] * fit.Coefficients[j];
            fitted[i] = LogitInverse(eta);
        }

        int rank = aliased.Count(isAliased => !isAliased);
        var coefficients = fit.Coefficients.Select((value, j) => aliased[j] ? double.NaN : value).ToArray();
        return new BinomialGlmFit(coefficients, fitted, fit.Deviance, nullDeviance, rank, n - rank, fit.Iterations, fit.Converged);
    }

    // min ‖√W (Xβ − z)‖ by Householder QR as R dqrdc2: a column whose remaining norm falls below 1e-11 of its original
    // norm (the tolerance glm.fit passes to C_Cdqrls) is left out (flagged in aliased, coefficient 0 here).
    private static double[] SolveWeightedLeastSquaresQr(double[,] x, double[] z, double[] w, bool[] aliased)
    {
        int n = z.Length, p = x.GetLength(1);
        var a = new double[n, p];
        var b = new double[n];
        var norms = new double[p];
        for (int i = 0; i < n; i++)
        {
            double s = Math.Sqrt(w[i]);
            for (int j = 0; j < p; j++)
            {
                a[i, j] = s * x[i, j];
                norms[j] += a[i, j] * a[i, j];
            }
            b[i] = s * z[i];
        }

        var diagonal = new double[p];
        var pivotRow = new int[p];
        int row = 0;
        for (int k = 0; k < p; k++)
        {
            double norm = 0;
            for (int i = row; i < n; i++) norm += a[i, k] * a[i, k];
            norm = Math.Sqrt(norm);
            aliased[k] = row >= n || !(norm > 1e-11 * Math.Sqrt(norms[k]));
            if (aliased[k])
                continue;

            double alpha = a[row, k] > 0 ? -norm : norm;
            diagonal[k] = alpha;
            pivotRow[k] = row;
            a[row, k] -= alpha; // Householder vector v = column − alpha·e_row
            double vv = 0;
            for (int i = row; i < n; i++) vv += a[i, k] * a[i, k];
            for (int j = k + 1; j < p; j++)
            {
                double dot = 0;
                for (int i = row; i < n; i++) dot += a[i, k] * a[i, j];
                double f = 2 * dot / vv;
                for (int i = row; i < n; i++) a[i, j] -= f * a[i, k];
            }
            double dotB = 0;
            for (int i = row; i < n; i++) dotB += a[i, k] * b[i];
            double fb = 2 * dotB / vv;
            for (int i = row; i < n; i++) b[i] -= fb * a[i, k];
            row++;
        }

        var beta = new double[p];
        for (int k = p - 1; k >= 0; k--)
        {
            if (aliased[k])
                continue;
            int r = pivotRow[k];
            double s = b[r];
            for (int j = k + 1; j < p; j++) s -= a[r, j] * beta[j];
            beta[k] = s / diagonal[k];
        }
        return beta;
    }
}
