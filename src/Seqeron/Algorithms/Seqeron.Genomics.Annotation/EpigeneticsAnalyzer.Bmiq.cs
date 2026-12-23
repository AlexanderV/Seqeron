// BMIQ calibration of a methylation profile to a gold standard, the normalisation step of Horvath's DNAm-age pipeline.
// Reference implementation ported here: Steve Horvath's BMIQcalibration (NORMALIZATION.R, with blc2 / betaEst2) and the
// data steps of StepwiseAnalysis.R (aldringsvitenskap/epigeneticclock), which are based on BMIQ 1.2 of
// Teschendorff AE et al. (2013) Bioinformatics 29:189-196; the gold-standard fit uses blc / betaEst of the CRAN package
// RPMM 1.25 (Houseman et al. 2008, BMC Bioinformatics 9:365).

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    private const int BmiqStates = 3;              // nL: unmethylated, hemi-methylated, methylated
    private const int BmiqMaxFitProbes = 20000;    // nfit
    private const int BmiqEmIterations = 5;        // niter
    private const double BmiqEmTolerance = 0.001;  // tol
    private const double BmiqThresholdLow = 0.2;   // th1.v
    private const double BmiqThresholdHigh = 0.75;
    private const int HorvathBmiqMissingLimit = 3000; // StepwiseAnalysis.R: no normalisation from 3000 missing probes on

    private static readonly Lazy<(string[] Probes, double[] Beta, IReadOnlyDictionary<string, double> Map)> HorvathBmiqGold =
        new(LoadHorvathBmiqGoldStandard);

    private static readonly Lazy<BmiqGoldFit> HorvathBmiqGoldFit = new(() => FitBmiqGoldStandard(HorvathBmiqGold.Value.Beta));

    /// <summary>
    /// The 21,368-probe gold standard of Horvath's calculator (<c>goldstandard2</c> of
    /// <c>probeAnnotation21kdatMethUsed.csv</c>), the target of <see cref="NormalizeBmiq"/>. Embedded as
    /// <c>Data/horvath_bmiq_goldstandard.csv.gz</c> (see the adjacent licence note).
    /// </summary>
    public static IReadOnlyDictionary<string, double> HorvathBmiqGoldStandard => HorvathBmiqGold.Value.Map;

    /// <summary>The probe identifiers of <see cref="HorvathBmiqGoldStandard"/> in the order of the reference file.</summary>
    public static IReadOnlyList<string> HorvathBmiqProbes => HorvathBmiqGold.Value.Probes;

    /// <summary>A three-state beta mixture (unmethylated, hemi-methylated, methylated) fitted by EM.</summary>
    /// <param name="A">First shape per state.</param>
    /// <param name="B">Second shape per state.</param>
    /// <param name="Weights">Mixing proportion per state (<c>eta</c>).</param>
    public sealed record BetaMixtureFit(IReadOnlyList<double> A, IReadOnlyList<double> B, IReadOnlyList<double> Weights);

    /// <summary>Result of <see cref="BmiqCalibrate"/>.</summary>
    /// <param name="Beta">Calibrated β-values, in the order of the input.</param>
    /// <param name="GoldStandardFit">Mixture fitted to the gold standard (<c>em1.o</c>).</param>
    /// <param name="SampleFit">Mixture fitted to the sample (<c>em2.o</c>).</param>
    public sealed record BmiqCalibrationResult(
        IReadOnlyList<double> Beta, BetaMixtureFit GoldStandardFit, BetaMixtureFit SampleFit);

    /// <summary>
    /// Beta-mixture quantile calibration of one sample to a gold standard: Horvath's <c>BMIQcalibration</c>
    /// (<c>NORMALIZATION.R</c>, default arguments). A three-state beta mixture is fitted by EM to the gold standard and
    /// to the sample (on at most 20,000 probes drawn as R does after <c>set.seed(1)</c>); unmethylated and methylated
    /// probes are mapped to the gold-standard quantiles of their state, and hemi-methylated probes (with the lower
    /// methylated tail) by the shift-and-dilate transform that keeps them between the two. A sample with values outside
    /// [0, 1] is first mapped linearly onto [0.001, 0.999] (<c>CalibrateUnitInterval</c>).
    /// </summary>
    /// <remarks>
    /// The reference behaviour is reproduced, including its class thresholds (R's <c>mean(max, min)</c> returns the
    /// first argument, the maximum of the lower class). This calibrates whole profiles to a gold standard; it does not
    /// use Infinium I / II probe design types (the two-design BMIQ of Teschendorff 2013 is a different use of the model).
    /// </remarks>
    /// <param name="sampleBeta">β-values of the sample, one per probe, finite.</param>
    /// <param name="goldStandardBeta">Gold-standard β-values of the same probes in the same order, in [0, 1].</param>
    /// <returns>The calibrated profile and the two fitted mixtures.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Unequal or empty inputs, a non-finite sample value, or an invalid gold standard.</exception>
    /// <exception cref="InvalidOperationException">
    /// The data do not support the model (a state is empty, or fewer than two probes lie below 0.4 or above 0.6), where
    /// the reference script stops or produces non-finite values.
    /// </exception>
    public static BmiqCalibrationResult BmiqCalibrate(
        IReadOnlyList<double> sampleBeta, IReadOnlyList<double> goldStandardBeta)
    {
        ArgumentNullException.ThrowIfNull(sampleBeta);
        ArgumentNullException.ThrowIfNull(goldStandardBeta);
        if (sampleBeta.Count == 0 || sampleBeta.Count != goldStandardBeta.Count)
            throw new ArgumentException("The sample and the gold standard must be non-empty and of equal length.", nameof(sampleBeta));
        var sample = sampleBeta.ToArray();
        var gold = goldStandardBeta.ToArray();
        if (!sample.All(double.IsFinite))
            throw new ArgumentException("Every sample β-value must be finite (impute missing values first).", nameof(sampleBeta));
        if (!gold.All(v => v >= 0.0 && v <= 1.0))
            throw new ArgumentException("Every gold-standard β-value must lie in [0, 1].", nameof(goldStandardBeta));

        return CalibrateToGoldStandard(sample, FitBmiqGoldStandard(gold));
    }

    /// <summary>
    /// The "normalise data" step of Horvath's calculator for one sample (<c>StepwiseAnalysis.R</c>): the profile is taken
    /// on the 21,368 probes of <see cref="HorvathBmiqGoldStandard"/>, a missing probe (absent or NaN) takes its
    /// gold-standard value, and the profile is calibrated to the gold standard with <see cref="BmiqCalibrate"/>.
    /// Probes that are not in the gold standard are ignored.
    /// </summary>
    /// <param name="betaByProbe">β-values keyed by Illumina CpG identifier (27K / 450K / EPIC).</param>
    /// <returns>The calibrated β-value of each of the 21,368 gold-standard probes.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="betaByProbe"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// 3000 or more gold-standard probes are missing (the reference script then does not normalise), or a value is infinite.
    /// </exception>
    public static IReadOnlyDictionary<string, double> NormalizeBmiq(IReadOnlyDictionary<string, double> betaByProbe)
    {
        ArgumentNullException.ThrowIfNull(betaByProbe);
        var (probes, gold, _) = HorvathBmiqGold.Value;

        var sample = new double[probes.Length];
        int missing = 0;
        for (int i = 0; i < probes.Length; i++)
        {
            if (betaByProbe.TryGetValue(probes[i], out double beta) && !double.IsNaN(beta))
            {
                if (double.IsInfinity(beta))
                    throw new ArgumentException($"β of {probes[i]} is infinite.", nameof(betaByProbe));
                sample[i] = beta;
            }
            else
            {
                sample[i] = gold[i];
                missing++;
            }
        }

        if (missing >= HorvathBmiqMissingLimit)
        {
            throw new ArgumentException(
                $"{missing} of the {probes.Length} gold-standard probes are missing; BMIQ calibration needs fewer than " +
                $"{HorvathBmiqMissingLimit} missing (the reference script switches normalisation off).",
                nameof(betaByProbe));
        }

        var calibrated = CalibrateToGoldStandard(sample, HorvathBmiqGoldFit.Value).Beta;
        var result = new Dictionary<string, double>(probes.Length, StringComparer.Ordinal);
        for (int i = 0; i < probes.Length; i++) result[probes[i]] = calibrated[i];
        return result;
    }

    /// <summary>
    /// Horvath (2013) multi-tissue DNAm age with the calculator's optional normalisation: with
    /// <paramref name="normalizeBmiq"/> the whole profile is BMIQ-calibrated (<see cref="NormalizeBmiq"/>) before the
    /// 353-CpG clock is applied, the full <c>StepwiseAnalysis.R</c> path for one sample; without it, this is
    /// <see cref="CalculateEpigeneticAge(IReadOnlyDictionary{string,double},ClockMissingCpGHandling,IReadOnlyDictionary{string,double})"/>
    /// with its defaults (gold-standard imputation of missing clock CpGs).
    /// </summary>
    /// <param name="betaByProbe">β-values keyed by Illumina CpG identifier; for normalisation the whole array.</param>
    /// <param name="normalizeBmiq">Apply the BMIQ calibration first.</param>
    /// <returns>DNAm age in years.</returns>
    public static double CalculateEpigeneticAge(IReadOnlyDictionary<string, double> betaByProbe, bool normalizeBmiq) =>
        CalculateEpigeneticAge(normalizeBmiq ? NormalizeBmiq(betaByProbe) : betaByProbe);

    private sealed record BmiqGoldFit(
        double[] Beta, double[] Fit1A, double[] Fit1B, double[] Fit1Weights, double[] Fit1Mean,
        double ThresholdLow, double ThresholdHigh, double ModeU, double ModeM, int[] FitProbes);

    private sealed record BetaMixtureState(double[] A, double[] B, double[] Weights, double[] Mean, double[,] Posterior);

    // Type-I ("gold standard") part of BMIQcalibration: EM fit, class thresholds and the two modes.
    private static BmiqGoldFit FitBmiqGoldStandard(double[] gold)
    {
        var initial = InitialWeights(gold, BmiqThresholdLow, BmiqThresholdHigh);
        var fitProbes = BmiqFitProbes(gold.Length);
        var fit = FitBetaMixture(Pick(gold, fitProbes), Pick(initial, fitProbes), BmiqEstimateBfgs);
        var classes = MostProbableState(fit.Posterior);

        double low = MaxWhere(gold, fitProbes, classes, 0);
        double high = MaxWhere(gold, fitProbes, classes, 1);
        double modeU = BmiqMode(gold.Where(v => v < low).ToArray());
        double modeM = BmiqMode(gold.Where(v => v > high).ToArray());

        return new BmiqGoldFit(gold, fit.A, fit.B, fit.Weights, fit.Mean, low, high, modeU, modeM, fitProbes);
    }

    // Per-sample part of BMIQcalibration.
    private static BmiqCalibrationResult CalibrateToGoldStandard(double[] sample, BmiqGoldFit gold)
    {
        CalibrateUnitInterval(sample);

        double sampleModeU = BmiqMode(sample.Where(v => v < 0.4).ToArray());
        double sampleModeM = BmiqMode(sample.Where(v => v > 0.6).ToArray());
        var initial = InitialWeights(
            sample,
            gold.ThresholdLow + (sampleModeU - gold.ModeU),
            gold.ThresholdHigh + (sampleModeM - gold.ModeM));

        // Same length as the gold standard and same seed, hence the same probes as in the gold-standard fit.
        var fitProbes = gold.FitProbes;
        var fit = FitBetaMixture(Pick(sample, fitProbes), Pick(initial, fitProbes), BmiqEstimateNelderMead);
        var classes = MostProbableState(fit.Posterior);

        double low, high;
        if (classes.Contains(1))
        {
            low = MaxWhere(sample, fitProbes, classes, 0);
            high = MaxWhere(sample, fitProbes, classes, 1);
        }
        else
        {
            double maxU = MaxWhere(sample, fitProbes, classes, 0);
            var methylated = fitProbes.Where((_, k) => classes[k] == 2).Select(i => sample[i]).ToArray();
            double meanM = methylated.Length > 0 ? StatisticsHelper.ExtendedPrecisionMean(methylated) : double.NaN;
            low = 0.5 * maxU + 0.5 * meanM;
            high = 1.0 / 3 * maxU + 2.0 / 3 * meanM;
        }

        var state = new int[sample.Length];
        for (int i = 0; i < sample.Length; i++)
        {
            state[i] = 1;
            if (sample[i] <= low) state[i] = 0;
            if (sample[i] >= high) state[i] = 2;
        }

        var result = (double[])sample.Clone();
        double meanU2 = fit.Mean[0], meanM2 = fit.Mean[2];

        // Unmethylated and methylated probes: quantile of the gold-standard component at the sample tail probability.
        double Map(double x, int k, bool lowerTail) => StatisticsHelper.BetaQuantile(
            StatisticsHelper.BetaCdf(x, fit.A[k], fit.B[k], lowerTail), gold.Fit1A[k], gold.Fit1B[k], lowerTail);

        var hemi = new List<int>();
        var lowerMethylatedTail = new List<int>();
        double maxU2 = double.NegativeInfinity, maxU2New = double.NegativeInfinity;
        double minM2Right = double.PositiveInfinity, minM2RightNew = double.PositiveInfinity;
        for (int i = 0; i < sample.Length; i++)
        {
            double x = sample[i];
            switch (state[i])
            {
                case 0:
                    if (x > meanU2) result[i] = Map(x, 0, lowerTail: false);
                    else if (x < meanU2) result[i] = Map(x, 0, lowerTail: true);
                    maxU2 = Math.Max(maxU2, x);
                    maxU2New = Math.Max(maxU2New, result[i]);
                    break;
                case 1:
                    hemi.Add(i);
                    break;
                default:
                    if (x > meanM2)
                    {
                        result[i] = Map(x, 2, lowerTail: false);
                        minM2Right = Math.Min(minM2Right, x);
                        minM2RightNew = Math.Min(minM2RightNew, result[i]);
                    }
                    else if (x < meanM2)
                    {
                        // The left tail of the methylated state is not well described by a beta distribution.
                        lowerMethylatedTail.Add(i);
                    }

                    break;
            }
        }

        // Hemi-methylated probes and the lower methylated tail: conformal (shift + dilation) transform.
        hemi.AddRange(lowerMethylatedTail);
        if (hemi.Count > 0)
        {
            double minH = hemi.Min(i => sample[i]);
            double maxH = hemi.Max(i => sample[i]);
            double gapUH = minH - maxU2;
            double gapHM = minM2Right - maxH;
            double newMaxH = minM2RightNew - gapHM;
            double newMinH = maxU2New + gapUH;
            double dilation = (newMaxH - newMinH) / (maxH - minH);
            if (!double.IsFinite(dilation))
            {
                throw new InvalidOperationException(
                    "BMIQ: the hemi-methylated probes cannot be placed (no unmethylated or upper methylated probes, or a single value).");
            }

            foreach (int i in hemi) result[i] = newMinH + dilation * (sample[i] - minH);
        }

        return new BmiqCalibrationResult(
            result,
            new BetaMixtureFit(gold.Fit1A, gold.Fit1B, gold.Fit1Weights),
            new BetaMixtureFit(fit.A, fit.B, fit.Weights));
    }

    // CalibrateUnitInterval(onlyIfOutside = TRUE): the line through (min, 0.001) and (max, 0.999).
    private static void CalibrateUnitInterval(double[] sample)
    {
        double min = sample.Min(), max = sample.Max();
        if (min >= 0.0 && max <= 1.0) return;
        if (max == min)
            throw new InvalidOperationException("BMIQ: a constant profile outside [0, 1] cannot be rescaled.");
        double slope = (0.999 - 0.001) / (max - min);
        double intercept = 0.001 - slope * min;
        for (int i = 0; i < sample.Length; i++) sample[i] = intercept + slope * sample[i];
    }

    // set.seed(1); sample(1:n, min(nfit, n), replace = FALSE)
    private static int[] BmiqFitProbes(int n) =>
        new RDefaultRandom(1).SampleWithoutReplacement(n, Math.Min(BmiqMaxFitProbes, n));

    private static double[] Pick(double[] values, int[] indices)
    {
        var picked = new double[indices.Length];
        for (int k = 0; k < indices.Length; k++) picked[k] = values[indices[k]];
        return picked;
    }

    private static double[][] Pick(double[][] columns, int[] indices) =>
        columns.Select(column => Pick(column, indices)).ToArray();

    // w0.m, one column per state.
    private static double[][] InitialWeights(double[] beta, double low, double high)
    {
        var w = new double[BmiqStates][];
        for (int k = 0; k < BmiqStates; k++) w[k] = new double[beta.Length];
        for (int i = 0; i < beta.Length; i++)
        {
            if (beta[i] <= low) w[0][i] = 1;
            if (beta[i] > low && beta[i] <= high) w[1][i] = 1;
            if (beta[i] > high) w[2][i] = 1;
        }

        return w;
    }

    // RPMM blc / Horvath blc2 for one column: EM with M-step estimator betaEst / betaEst2.
    private static BetaMixtureState FitBetaMixture(
        double[] data, double[][] initialWeights, Func<double[], double[], (double A, double B)> estimate)
    {
        int n = data.Length;
        double smallestPositive = data.Where(v => v > 0).DefaultIfEmpty(double.NaN).Min();
        double largestBelowOne = data.Where(v => v < 1).DefaultIfEmpty(double.NaN).Max();
        double floor = smallestPositive / 2, ceiling = 1 - (1 - largestBelowOne) / 2;
        var y = data.Select(v => Math.Min(Math.Max(v, floor), ceiling)).ToArray();

        var w = initialWeights;
        var a = new double[BmiqStates];
        var b = new double[BmiqStates];
        var mean = Enumerable.Repeat(double.PositiveInfinity, BmiqStates).ToArray();
        var eta = new double[BmiqStates];
        var posterior = new double[n, BmiqStates];
        var logDensity = new double[BmiqStates][];
        for (int k = 0; k < BmiqStates; k++) logDensity[k] = new double[n];
        var row = new double[BmiqStates];

        for (int iteration = 0; iteration < BmiqEmIterations; iteration++)
        {
            for (int k = 0; k < BmiqStates; k++) eta[k] = StatisticsHelper.ExtendedPrecisionSum(w[k]) / n;

            double change = 0.0;
            for (int k = 0; k < BmiqStates; k++)
            {
                (a[k], b[k]) = estimate(y, w[k]);
                double updated = a[k] / (a[k] + b[k]);
                change = Math.Max(change, Math.Abs(updated - mean[k]));
                mean[k] = updated;
                StatisticsHelper.BetaLogDensities(y, a[k], b[k], logDensity[k]);
            }

            // E step on the log scale.
            var next = new double[BmiqStates][];
            for (int k = 0; k < BmiqStates; k++) next[k] = new double[n];
            for (int i = 0; i < n; i++)
            {
                double max = double.NegativeInfinity;
                for (int k = 0; k < BmiqStates; k++)
                {
                    row[k] = double.IsNaN(logDensity[k][i]) ? 0.0 : logDensity[k][i];
                    max = Math.Max(max, row[k]);
                }

                for (int k = 0; k < BmiqStates; k++) row[k] = eta[k] * Math.Exp(row[k] - max);
                double scale = 1.0 / StatisticsHelper.ExtendedPrecisionSum(row);
                for (int k = 0; k < BmiqStates; k++) posterior[i, k] = next[k][i] = scale * row[k];
            }

            w = next;
            if (change < BmiqEmTolerance) break;
        }

        return new BetaMixtureState(a, b, eta, mean, posterior);
    }

    // betaEst (RPMM): weighted maximum likelihood by optim(method = "BFGS").
    private static (double A, double B) BmiqEstimateBfgs(double[] y, double[] w) =>
        BmiqEstimate(y, w, (objective, start) => StatisticsHelper.MinimizeBfgsR(objective, start));

    // betaEst2 (Horvath): the same likelihood by optim(method = "Nelder-Mead", control = list(maxit = 50)).
    private static (double A, double B) BmiqEstimateNelderMead(double[] y, double[] w) =>
        BmiqEstimate(y, w, (objective, start) => StatisticsHelper.MinimizeNelderMeadR(objective, start, maxEvaluations: 50));

    private static (double A, double B) BmiqEstimate(
        double[] y, double[] w, Func<Func<double[], double>, double[], OptimResult> optimise)
    {
        int count = y.Length;
        if (count <= 1) return (1, 1);

        var terms = new double[count];
        double total = StatisticsHelper.ExtendedPrecisionSum(w);
        for (int i = 0; i < count; i++) terms[i] = w[i] * y[i];
        double mean = StatisticsHelper.ExtendedPrecisionSum(terms) / total;
        for (int i = 0; i < count; i++) terms[i] = w[i] * y[i] * y[i];
        double variance = StatisticsHelper.ExtendedPrecisionSum(terms) / total - mean * mean;

        // Method-of-moments start on the log scale.
        double concentration = Math.Log(Math.Max(1e-6, mean * (1 - mean) / variance - 1));
        double[] start = [Math.Log(mean) + concentration, Math.Log(1 - mean) + concentration];
        if (count == 2) return (Math.Exp(start[0]), Math.Exp(start[1]));

        double NegativeLogLikelihood(double[] logShapes)
        {
            StatisticsHelper.BetaLogDensities(y, Math.Exp(logShapes[0]), Math.Exp(logShapes[1]), terms);
            for (int i = 0; i < count; i++) terms[i] *= w[i];
            return -StatisticsHelper.ExtendedPrecisionSum(terms, skipNaN: true);
        }

        try
        {
            var optimum = optimise(NegativeLogLikelihood, start).Parameters;
            return (Math.Exp(optimum[0]), Math.Exp(optimum[1]));
        }
        catch (ArgumentException)
        {
            return (1, 1); // try(optim(...)) failed: the reference falls back to the uniform distribution.
        }
    }

    private static int[] MostProbableState(double[,] posterior)
    {
        var state = new int[posterior.GetLength(0)];
        for (int i = 0; i < state.Length; i++)
        {
            for (int k = 1; k < BmiqStates; k++)
            {
                if (posterior[i, k] > posterior[i, state[i]]) state[i] = k;
            }
        }

        return state;
    }

    private static double MaxWhere(double[] values, int[] probes, int[] state, int wanted)
    {
        double max = double.NegativeInfinity;
        for (int k = 0; k < probes.Length; k++)
        {
            if (state[k] == wanted) max = Math.Max(max, values[probes[k]]);
        }

        return max;
    }

    // Mode as the argmax of R density(x) (R <= 4.3 grid, as in the R 4.3.3 oracle); a single value is its own mode.
    private static double BmiqMode(double[] values)
    {
        if (values.Length == 0)
            throw new InvalidOperationException("BMIQ: no probe in the range needed to locate a mode.");
        if (values.Length == 1) return values[0];
        var density = StatisticsHelper.GaussianKernelDensity(values, legacyCoordinates: true);
        int best = 0;
        for (int i = 1; i < density.Y.Count; i++)
        {
            if (density.Y[i] > density.Y[best]) best = i;
        }

        return density.X[best];
    }

    private static (string[] Probes, double[] Beta, IReadOnlyDictionary<string, double> Map) LoadHorvathBmiqGoldStandard()
    {
        const string resource = "Seqeron.Genomics.Annotation.Data.horvath_bmiq_goldstandard.csv.gz";
        using var stream = typeof(EpigeneticsAnalyzer).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource {resource} is missing.");
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));

        var probes = new List<string>(21368);
        var beta = new List<double>(21368);
        reader.ReadLine(); // header
        while (reader.ReadLine() is { } line)
        {
            if (line.Length == 0) continue;
            int comma = line.IndexOf(',');
            probes.Add(line[..comma]);
            beta.Add(double.Parse(line.AsSpan(comma + 1), NumberStyles.Float, CultureInfo.InvariantCulture));
        }

        var map = new Dictionary<string, double>(probes.Count, StringComparer.Ordinal);
        for (int i = 0; i < probes.Count; i++) map.Add(probes[i], beta[i]);
        return (probes.ToArray(), beta.ToArray(), map.AsReadOnly());
    }
}
