namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// <b>mclust</b> (Scrucca, Fop, Murphy, Raftery 2016, R J 8:289; CRAN <c>mclust</c> 6.1.4, GPL (&gt;= 2)) restricted to what methylKit
/// <c>methSeg</c> uses: <c>Mclust(x, G = 1:9)</c> / <c>densityMclust</c> of a numeric vector with the univariate models <c>E</c> (equal
/// variance) and <c>V</c> (unequal variance), BIC model choice and the maximum a posteriori classification.
/// </summary>
/// <remarks>
/// Written anew in C# from the R source (<c>R/mclust.R</c> <c>mclustBIC</c>, <c>summaryMclustBIC</c>, <c>meE</c>, <c>meV</c>, <c>mstepE</c>,
/// <c>mstepV</c>, <c>estepE</c>, <c>estepV</c>, <c>qclass</c>, <c>unmap</c>, <c>pickBIC</c>) and the Fortran routines <c>me1e</c>, <c>me1v</c>,
/// <c>ms1e</c>, <c>ms1v</c>, <c>es1e</c>, <c>es1v</c>, <c>mvn1d</c> (<c>src/mclust.f</c>), read not copied. Univariate data start from
/// the quantile classes of <c>qclass</c>. For more than 2000 observations R draws a random subset of 2000 to initialise
/// (<c>mclust.options("subset")</c>); here the caller passes the 1-based <c>subset</c> (the draw is R's random number generator).
/// No prior, no noise component, <c>equalPro = FALSE</c>, the default <c>emControl()</c> (tol 1e-5, eps 2.2e-16, itmax unlimited).
/// </remarks>
public static class UnivariateMclust
{
    /// <summary>A fitted mixture.</summary>
    /// <param name="ModelName">"E" or "V".</param>
    /// <param name="G">Number of components.</param>
    /// <param name="Bic">BIC (larger is better, 2·loglik − nparams·log n).</param>
    /// <param name="LogLikelihood">Log-likelihood.</param>
    /// <param name="Classification">Component (1-based) of every observation: first maximum of the posterior.</param>
    /// <param name="Z">Posterior probabilities [observation][component].</param>
    /// <param name="Means">Component means.</param>
    /// <param name="Variances">Component variances (all equal for E).</param>
    /// <param name="Proportions">Mixing proportions.</param>
    public sealed record Fit(string ModelName, int G, double Bic, double LogLikelihood, IReadOnlyList<int> Classification, IReadOnlyList<double[]> Z,
        IReadOnlyList<double> Means, IReadOnlyList<double> Variances, IReadOnlyList<double> Proportions);

    private const double FlMax = double.MaxValue;
    private const double Pi2Log = 1.837877066409345;
    private const double SmaLog = -708.0;
    private const double Eps = 2.220446049250313e-16;
    private const double Tol = 1e-5;
    private const int MaxSubset = 2000;

    /// <summary>
    /// <c>Mclust(data, G, modelNames, initialization = list(subset = subset))</c> restricted to <c>E</c> / <c>V</c>; null when no model
    /// can be fitted (R returns NULL with a warning).
    /// </summary>
    /// <param name="data">The values (finite).</param>
    /// <param name="groups">Numbers of components to try (default 1..9, those above n dropped).</param>
    /// <param name="modelNames">"E" and / or "V" (default both).</param>
    /// <param name="subset">1-based observations that start the fit; required when there are more than 2000 observations.</param>
    /// <exception cref="ArgumentException">Fewer than two or a non-finite value, an unknown model, more than 2000 observations without a subset, or an invalid subset.</exception>
    public static Fit? Mclust(IReadOnlyList<double> data, IReadOnlyList<int>? groups = null, IReadOnlyList<string>? modelNames = null, IReadOnlyList<int>? subset = null)
    {
        ArgumentNullException.ThrowIfNull(data);
        int n = data.Count;
        if (n < 2 || data.Any(d => !double.IsFinite(d)))
            throw new ArgumentException("At least two finite values are needed.", nameof(data));
        var models = (modelNames ?? ["E", "V"]).Distinct().ToList();
        if (models.Count == 0 || models.Any(m => m != "E" && m != "V"))
            throw new ArgumentException("modelNames must be 'E' and / or 'V'.", nameof(modelNames));
        var gs = (groups ?? Enumerable.Range(1, 9).ToList()).Distinct().Where(g => g <= n).OrderBy(g => g).ToList();
        if (gs.Count == 0 || gs.Any(g => g < 1)) throw new ArgumentException("G must be positive and not above the number of observations.", nameof(groups));
        if (subset is null && n > MaxSubset)
            throw new ArgumentException("More than 2000 observations: R draws a random subset of 2000 to initialise; pass subset.", nameof(subset));
        if (subset is not null && (subset.Count < 2 || subset.Any(i => i < 1 || i > n) || subset.Distinct().Count() != subset.Count))
            throw new ArgumentException("subset must be distinct 1-based observation numbers (at least two).", nameof(subset));

        var x = data.ToArray();
        var table = new Dictionary<(int G, string Model), double>();   // NaN = NA
        foreach (int g in gs)
        {
            foreach (string model in models)
            {
                if (g == 1)
                {
                    table[(1, model)] = Bic(model, SingleLoglik(x), n, 1);
                    continue;
                }

                var me = ModelEstimation(model, x, g, subset);
                table[(g, model)] = me is null ? double.NaN : Bic(model, me.LogLikelihood, n, g);
            }
        }

        // pickBIC: order(-BIC, character G label, model name); NA last
        var best = table.Where(kv => !double.IsNaN(kv.Value))
            .OrderByDescending(kv => kv.Value).ThenBy(kv => kv.Key.G.ToString(System.Globalization.CultureInfo.InvariantCulture), StringComparer.Ordinal)
            .ThenBy(kv => kv.Key.Model, StringComparer.Ordinal).Cast<KeyValuePair<(int G, string Model), double>?>().FirstOrDefault();
        if (best is null) return null;
        var (bestG, bestModel) = best.Value.Key;

        if (bestG == 1)
        {
            double mean = SingleMean(x), variance = SingleVariance(x, mean);
            var one = Enumerable.Range(0, n).Select(_ => new[] { 1.0 }).ToList();
            return new Fit(bestModel, 1, best.Value.Value, SingleLoglik(x), Enumerable.Repeat(1, n).ToList(), one, [mean], [variance], [1.0]);
        }

        // summaryMclustBIC: refit the best model
        Estimation? fit;
        if (subset is null)
        {
            fit = ModelEstimation(bestModel, x, bestG, null);
            if (fit is not null)
            {
                double deviation = 0;
                for (int k = 0; k < bestG; k++)
                {
                    double mean = fit.Z.Sum(r => r[k]) / n;
                    deviation += (fit.Proportions[k] - mean) * (fit.Proportions[k] - mean);
                }

                if (deviation > Math.Sqrt(Eps))
                {
                    var step = MStep(bestModel, x, fit.Z);
                    if (step is not null) fit = fit with { Means = step.Means, Variances = step.Variances, Proportions = step.Proportions };
                }
            }
        }
        else
        {
            fit = ModelEstimation(bestModel, x, bestG, subset);
            if (fit is not null)
            {
                var step = MStep(bestModel, x, fit.Z);
                if (step is not null) fit = fit with { Means = step.Means, Variances = step.Variances, Proportions = step.Proportions };
            }
        }

        if (fit is null) return null;
        var classification = fit.Z.Select(r => Array.IndexOf(r, r.Max()) + 1).ToList();
        return new Fit(bestModel, bestG, Bic(bestModel, fit.LogLikelihood, n, bestG), fit.LogLikelihood, classification, fit.Z, fit.Means, fit.Variances, fit.Proportions);
    }

    private static double Bic(string model, double loglik, int n, int g)
    {
        int parameters = (model == "E" ? 1 : g) + g + (g - 1);
        return 2 * loglik - parameters * Math.Log(n);
    }

    private static double SingleMean(double[] x) => x.Sum(v => v / x.Length);

    private static double SingleVariance(double[] x, double mean) => x.Sum(v => (v - mean) * (v - mean)) / x.Length;

    // mvn1d: hood = -n (log 2π + 1 + log σ²) / 2; FLMAX when σ² = 0 (BIC NA).
    private static double SingleLoglik(double[] x)
    {
        double sigsq = SingleVariance(x, SingleMean(x));
        return sigsq == 0 ? double.NaN : -x.Length * (Pi2Log + (1.0 + Math.Log(sigsq))) / 2.0;
    }

    // qclass(x, k): classes by quantile breaks.
    private static int[] QClass(double[] x, int k)
    {
        double sd = Math.Sqrt(StatisticsHelper.RSampleVariance(x));
        double eps = sd * Math.Sqrt(Eps);
        double[] q = [];
        int count = k;
        while (q.Length < k + 1)
        {
            count++;
            var probabilities = Enumerable.Range(0, count).Select(i => count == 1 ? 0.0 : (double)i / (count - 1)).ToArray();
            var raw = probabilities.Select(p => StatisticsHelper.SampleQuantileType7(x, p)).ToArray();
            var unique = new List<double>();
            foreach (double v in raw)
                if (!unique.Contains(v)) unique.Add(v);
            q = unique.ToArray();
        }

        if (q.Length > k + 1)
        {
            int remove = q.Length - k - 1;
            var differences = new double[q.Length - 1];
            for (int i = 0; i < differences.Length; i++) differences[i] = q[i + 1] - q[i];
            var drop = Enumerable.Range(0, differences.Length).OrderBy(i => differences[i]).ThenBy(i => i).Take(remove).ToHashSet();
            q = q.Where((_, i) => !drop.Contains(i)).ToArray();
        }

        q[0] = x.Min() - eps;
        q[^1] = x.Max() + eps;
        var cl = new int[x.Length];
        for (int i = 1; i <= k; i++)
        {
            for (int j = 0; j < x.Length; j++)
            {
                if (x[j] >= q[i - 1] && x[j] < q[i]) cl[j] = i;
            }
        }

        return cl;
    }

    // z = unmap(qclass(...), groups = 1:max(cl)) with the missing-group repair of mclustBIC.
    private static double[][] Unmap(int[] cl, int groups)
    {
        var z = cl.Select(c =>
        {
            var row = new double[groups];
            if (c >= 1)
            {
                row[c - 1] = 1.0;
            }

            return row;
        }).ToArray();
        bool missing = Enumerable.Range(0, groups).Any(k => z.All(r => r[k] == 0));
        if (missing)
        {
            double small = Math.Sqrt(1.1102230246251565e-16);   // sqrt(.Machine$double.neg.eps)
            foreach (var r in z)
            {
                for (int k = 0; k < groups; k++)
                    if (r[k] < small) r[k] = small;
                double sum = r.Sum();
                for (int k = 0; k < groups; k++) r[k] /= sum;
            }
        }

        return z;
    }

    private sealed record Estimation(double[][] Z, double LogLikelihood, double[] Means, double[] Variances, double[] Proportions);

    private sealed record Step(double[] Means, double[] Variances, double[] Proportions);

    // Starting z of all observations: the quantile classes, or (subset) mstep on the subset's classes followed by estep on all data.
    private static double[][]? StartingZ(string model, double[] x, int g, IReadOnlyList<int>? subset)
    {
        if (subset is null)
        {
            var cl = QClass(x, g);
            return Unmap(cl, cl.Max());
        }

        var sub = subset.Select(i => x[i - 1]).ToArray();
        var subClasses = QClass(sub, g);
        var step = MStep(model, sub, Unmap(subClasses, subClasses.Max()));
        return step is null ? null : EStep(x, step);
    }

    private static Estimation? ModelEstimation(string model, double[] x, int g, IReadOnlyList<int>? subset)
    {
        var start = StartingZ(model, x, g, subset);
        return start is null ? null : Me(model, x, start);
    }

    /// <summary>meE / meV (Fortran <c>me1e</c>, <c>me1v</c>) with the return-code handling of the R wrappers; null = the fit failed (BIC NA).</summary>
    private static Estimation? Me(string model, double[] x, double[][] zIn)
    {
        int n = x.Length, g = zIn[0].Length;
        var z = zIn.Select(r => (double[])r.Clone()).ToArray();
        var mu = new double[g];
        var sigsq = new double[g];
        var pro = new double[g];
        double rteps = Math.Sqrt(Eps);
        double hold = FlMax / 2;
        int iter = 0;
        double loglik;
        while (true)
        {
            iter++;
            double zsum = 1.0, sumz = 0, sigsqShared = 0;
            for (int k = 0; k < g; k++)
            {
                double sum = 0, smu = 0;
                for (int i = 0; i < n; i++) { sum += z[i][k]; smu += z[i][k] * x[i]; }
                sumz += sum;
                pro[k] = sum / n;
                zsum = Math.Min(sum, zsum);
                if (sum > rteps)
                {
                    smu /= sum;
                    mu[k] = smu;
                    double sigsqK = 0;
                    for (int i = 0; i < n; i++)
                    {
                        double t = x[i] - smu;
                        t *= t;
                        sigsqK += z[i][k] * t;
                        z[i][k] = t;
                    }

                    if (model == "E") sigsqShared += sigsqK; else sigsq[k] = sigsqK / sum;
                }
            }

            if (zsum <= rteps) { loglik = -FlMax; break; }
            if (model == "E")
            {
                double shared = sigsqShared / n;
                for (int k = 0; k < g; k++) sigsq[k] = shared;
                if (shared <= Eps) { loglik = FlMax; break; }
            }
            else if (sigsq.Min() <= Eps)
            {
                loglik = FlMax;
                break;
            }

            for (int k = 0; k < g; k++)
            {
                double constant = Pi2Log + Math.Log(sigsq[k]);
                for (int i = 0; i < n; i++) z[i][k] = -(constant + z[i][k] / sigsq[k]) / 2.0;
            }

            double hood = Normalise(z, pro, g);
            double err = Math.Abs(hold - hood) / (1.0 + Math.Abs(hood));
            hold = hood;
            if (!(err > Tol && iter < int.MaxValue)) { loglik = hood; break; }
        }

        if (loglik > 1.79769e308 || loglik < -1.79769e308 || (model == "E" && sigsq[0] <= Eps)) return null;
        return new Estimation(z, loglik, mu, sigsq, pro);
    }

    // Weighted log-sum-exp normalisation of z (log densities in place); returns the log-likelihood.
    private static double Normalise(double[][] z, double[] pro, int g)
    {
        double hood = 0;
        foreach (var row in z)
        {
            double tmax = -FlMax;
            for (int k = 0; k < g; k++)
            {
                if (pro[k] == 0) { row[k] = 0; continue; }
                double temp = Math.Log(pro[k]) + row[k];
                tmax = Math.Max(tmax, temp);
                row[k] = temp;
            }

            double sum = 0;
            for (int k = 0; k < g; k++)
            {
                if (pro[k] == 0) continue;
                double temp = row[k] - tmax;
                if (temp >= SmaLog) { row[k] = Math.Exp(temp); sum += row[k]; }
                else row[k] = 0;
            }

            hood += Math.Log(sum) + tmax;
            double scale = 1.0 / sum;
            for (int k = 0; k < g; k++) row[k] *= scale;
        }

        return hood;
    }

    /// <summary>mstepE / mstepV (<c>ms1e</c>, <c>ms1v</c>).</summary>
    private static Step? MStep(string model, double[] x, double[][] z)
    {
        int n = x.Length, g = z[0].Length;
        var mu = new double[g];
        var sigsq = new double[g];
        var pro = new double[g];
        double shared = 0, sumz = 0;
        for (int k = 0; k < g; k++)
        {
            double sum = 0, smu = 0;
            for (int i = 0; i < n; i++) { sum += z[i][k]; smu += z[i][k] * x[i]; }
            sumz += sum;
            pro[k] = sum / n;
            smu /= sum;
            mu[k] = smu;
            double s = 0;
            for (int i = 0; i < n; i++)
            {
                double t = Math.Abs(x[i] - smu);
                s += z[i][k] * (t * t);
            }

            if (model == "E") shared += s; else sigsq[k] = s / sum;
        }

        if (model == "E")
        {
            shared /= sumz;
            for (int k = 0; k < g; k++) sigsq[k] = shared;
        }

        return sigsq.Any(v => !(v > Eps)) || mu.Any(double.IsNaN) ? null : new Step(mu, sigsq, pro);
    }

    /// <summary>estepE / estepV (<c>es1e</c>, <c>es1v</c>) at the parameters of <paramref name="step"/>.</summary>
    private static double[][] EStep(double[] x, Step step)
    {
        int g = step.Means.Length;
        var z = x.Select(_ => new double[g]).ToArray();
        for (int k = 0; k < g; k++)
        {
            double constant = Pi2Log + Math.Log(step.Variances[k]);
            for (int i = 0; i < x.Length; i++)
            {
                double t = x[i] - step.Means[k];
                z[i][k] = -(constant + t * t / step.Variances[k]) / 2.0;
            }
        }

        Normalise(z, step.Proportions.ToArray(), g);
        return z;
    }
}
