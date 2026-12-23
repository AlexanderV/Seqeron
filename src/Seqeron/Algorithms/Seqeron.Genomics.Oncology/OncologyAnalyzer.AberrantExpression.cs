using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

// OUTRIDER (Brechtmann et al. 2018, Am J Hum Genet 103:907): expression outliers of single samples from RNA-seq read counts.
// Written from the equations of the paper (PMC6288422). The Bioconductor package OUTRIDER is licensed CC BY-NC 4.0: it was read
// and run for comparison only; none of its code is included.
public static partial class OncologyAnalyzer
{
    #region Aberrant expression from read counts (ONCO-EXPR-001, OUTRIDER)

    /// <summary>Settings of <see cref="DetectAberrantExpression"/>.</summary>
    public sealed record AberrantExpressionOptions
    {
        /// <summary>Smallest θ (inverse dispersion) of a gene; 0.01 in the paper.</summary>
        public double MinimumTheta { get; init; } = 0.01;

        /// <summary>Largest θ of a gene, "used to avoid overfitting"; 1000 in the paper.</summary>
        public double MaximumTheta { get; init; } = 1000.0;

        /// <summary>
        /// Samples (indices) that are left out when the parameters are fitted, e.g. all but one replicate of a person. They are
        /// still tested. Null = none.
        /// </summary>
        public IReadOnlyCollection<int>? ExcludedSamples { get; init; }

        /// <summary>How the expected counts are obtained.</summary>
        public ConfounderControl Control { get; init; }

        /// <summary>
        /// Encoding dimension q of the control for confounders: 2 ≤ q ≤ number of samples and of genes.
        /// </summary>
        public int? EncodingDimension { get; init; }

        /// <summary>The autoencoder has converged when no step of an iteration changes the average loss by this much.</summary>
        public double ConvergenceThreshold { get; init; } = 1e-5;

        /// <summary>Largest number of iterations of the autoencoder.</summary>
        public int MaximumIterations { get; init; } = 15;
    }

    /// <summary>
    /// Expression of every gene in every sample compared with its expectation; matrices are indexed [gene][sample].
    /// </summary>
    /// <param name="Genes">The genes, in input order.</param>
    /// <param name="Counts">The read counts.</param>
    /// <param name="SizeFactors">Median-of-ratios size factor of each sample.</param>
    /// <param name="ControlledCounts">Expected count c before the gene-specific adjustment <paramref name="MeanAdjustments"/>.</param>
    /// <param name="MeanAdjustments">Factor a of each gene: the negative binomial mean is a·c.</param>
    /// <param name="Thetas">Inverse dispersion θ of each gene: the variance is μ + μ²/θ.</param>
    /// <param name="PValues">Two-sided p-values.</param>
    /// <param name="AdjustedPValues">Benjamini–Yekutieli FDR over the genes of a sample.</param>
    /// <param name="ZScores">Z-scores of <paramref name="Log2FoldChanges"/> over the samples of a gene.</param>
    /// <param name="Log2FoldChanges">log2((k + 1)/(c + 1)).</param>
    /// <param name="Model">The control for confounders; null without control.</param>
    public sealed record AberrantExpressionResult(
        IReadOnlyList<string> Genes,
        IReadOnlyList<double[]> Counts,
        IReadOnlyList<double> SizeFactors,
        IReadOnlyList<double[]> ControlledCounts,
        IReadOnlyList<double> MeanAdjustments,
        IReadOnlyList<double> Thetas,
        IReadOnlyList<double[]> PValues,
        IReadOnlyList<double[]> AdjustedPValues,
        IReadOnlyList<double[]> ZScores,
        IReadOnlyList<double[]> Log2FoldChanges,
        ConfounderModel? Model);

    /// <summary>
    /// Finds genes whose read count in a sample is too high or too low for the cohort (OUTRIDER; Brechtmann et al. 2018). A
    /// count k of gene j in sample i follows a negative binomial distribution with mean μ and variance μ + μ²/θ.
    /// </summary>
    /// <remarks>
    /// <para>Without control for confounders μ is the size factor of the sample times a gene-specific mean, which is fitted
    /// together with θ by maximum likelihood (Eq. 12 with c = size factor). The autoencoder models the covariation of the genes
    /// by a hidden space of q dimensions: c = s·exp(x̃·We·Wd + b), x̃ the gene-centred ln((k + 1)/s) (Eq. 2–6); μ = c. With
    /// principal components, μ = a·c with a and θ fitted per gene (Eq. 12).</para>
    /// <para>p = 2·min(½, P(K ≤ k), P(K ≥ k)) (Eq. 9), corrected over the genes of each sample by Benjamini–Yekutieli.
    /// Z-scores standardise log2((k + 1)/(c + 1)) over the samples (Eq. 10).</para>
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="counts">Raw read counts, one row per gene and one column per sample (at least two): non-negative integers.</param>
    /// <param name="options">Settings; null = defaults.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// Malformed matrix; a count that is not a non-negative integer; no gene with reads in every sample (no size factors); a gene
    /// with fewer than one read per 100 samples; or fewer than two samples left to fit.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static AberrantExpressionResult DetectAberrantExpression(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> counts,
        AberrantExpressionOptions? options = null)
    {
        options ??= new AberrantExpressionOptions();
        double[][] k = ValidateReadCountMatrix(genes, counts);
        int samples = k[0].Length;
        bool[] fitted = SamplesToFit(samples, options);
        ValidateFittedCounts(genes, k, fitted);

        double[] sizeFactors = [.. TranscriptomeAnalyzer.CalculateSizeFactors(
            [.. Enumerable.Range(0, samples).Select(i => Array.ConvertAll(k, row => row[i]))])];
        double[] unadjusted = [.. k.Select(static _ => 1.0)];
        double[] adjustments, thetas;
        if (options.Control == ConfounderControl.None)
        {
            (adjustments, thetas) = FitNegativeBinomial(k, [.. k.Select(_ => sizeFactors)], fitted, options);
            double[][] means = [.. adjustments.Select(a => Array.ConvertAll(sizeFactors, s => a * s))];
            return TestAberrantExpression(genes, k, sizeFactors, means, unadjusted, thetas, null);
        }

        int dimension = options.EncodingDimension
            ?? throw new ArgumentException("An encoding dimension is needed to control for confounders.", nameof(options));
        if (dimension < 2 || dimension > Math.Min(k.Length, samples))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), dimension, "The encoding dimension must be at least 2 and not exceed the number of samples or genes.");
        }

        if (options.Control == ConfounderControl.PrincipalComponents)
        {
            (double[][] reconstructed, ConfounderModel pca) = ControlByPrincipalComponents(k, sizeFactors, dimension);
            (adjustments, thetas) = FitNegativeBinomial(k, reconstructed, fitted, options);
            return TestAberrantExpression(genes, k, sizeFactors, reconstructed, adjustments, thetas, pca);
        }

        (double[][] expected, thetas, ConfounderModel autoencoder) = FitAutoencoder(k, sizeFactors, fitted, dimension, options);
        return TestAberrantExpression(genes, k, sizeFactors, expected, unadjusted, thetas, autoencoder);
    }

    private static (double[] Means, double[] Thetas) FitNegativeBinomial(
        double[][] k, double[][] factors, bool[] fitted, AberrantExpressionOptions options)
    {
        var means = new double[k.Length];
        var thetas = new double[k.Length];
        Parallel.For(0, k.Length, j => (means[j], thetas[j]) = FitNegativeBinomial(k[j], factors[j], fitted, options));
        return (means, thetas);
    }

    private static AberrantExpressionResult TestAberrantExpression(
        IReadOnlyList<string> genes, double[][] k, double[] sizeFactors, double[][] controlled, double[] adjustments,
        double[] thetas, ConfounderModel? model)
    {
        int samples = sizeFactors.Length;
        var pValues = new double[k.Length][];
        var foldChanges = new double[k.Length][];
        var zScores = new double[k.Length][];
        Parallel.For(0, k.Length, j =>
        {
            pValues[j] = [.. k[j].Select((v, i) => NegativeBinomialTwoSidedPValue(v, adjustments[j] * controlled[j][i], thetas[j]))];
            foldChanges[j] = [.. k[j].Select((v, i) => Math.Log2((v + 1.0) / (controlled[j][i] + 1.0)))];
            zScores[j] = StandardizeExpression(foldChanges[j], foldChanges[j], populationDeviation: false);
        });

        double[][] adjusted = Array.ConvertAll(k, _ => new double[samples]);
        for (int i = 0; i < samples; i++)
        {
            double[] ofSample = StatisticsHelper.AdjustPValues(
                Array.ConvertAll(pValues, row => row[i]), PAdjustMethod.BenjaminiYekutieli);
            for (int j = 0; j < k.Length; j++)
            {
                adjusted[j][i] = ofSample[j];
            }
        }

        return new AberrantExpressionResult(
            [.. genes], k, sizeFactors, controlled, adjustments, thetas, pValues, adjusted, zScores, foldChanges, model);
    }

    /// <summary>2·min(½, P(K ≤ k), P(K ≥ k)) of a negative binomial count with mean μ and size θ (Brechtmann et al. 2018, Eq. 9).</summary>
    /// <remarks>
    /// Both tails are incomplete beta functions: P(K ≤ k) = I_{θ/(θ+μ)}(θ, k + 1) and P(K ≥ k) = I_{μ/(θ+μ)}(k, θ). The upper
    /// tail is not formed as 1 − P(K &lt; k), so very small p-values keep their digits.
    /// </remarks>
    internal static double NegativeBinomialTwoSidedPValue(double k, double mean, double theta)
    {
        double lower = StatisticsHelper.RegularizedIncompleteBeta(theta / (theta + mean), theta, k + 1.0);
        double upper = k == 0.0 ? 1.0 : StatisticsHelper.RegularizedIncompleteBeta(mean / (theta + mean), k, theta);
        return 2.0 * Math.Min(0.5, Math.Min(lower, upper));
    }

    /// <summary>
    /// Maximum likelihood fit of k ~ NB(a·c, θ) for one gene: the factor a is solved for each θ, and θ maximises the profile
    /// likelihood on a logarithmic grid refined by Brent's method.
    /// </summary>
    private static (double Mean, double Theta) FitNegativeBinomial(
        double[] counts, double[] factors, bool[] fitted, AberrantExpressionOptions options)
    {
        const double GridStep = 0.25;
        const double Tolerance = 1e-9;
        double[] k = [.. counts.Where((_, i) => fitted[i])];
        double[] c = [.. factors.Where((_, i) => fitted[i])];
        double NegativeProfile(double logTheta)
        {
            double theta = Math.Exp(logTheta);
            double a = SolveNegativeBinomialMean(k, c, theta);
            return NegativeBinomialLoss(k, i => a * c[i], theta);
        }

        double low = Math.Log(options.MinimumTheta), high = Math.Log(options.MaximumTheta);
        int steps = Math.Max(2, (int)Math.Ceiling((high - low) / GridStep));
        double Grid(int i) => low + ((high - low) * i / steps);
        int best = Enumerable.Range(0, steps + 1).MinBy(i => NegativeProfile(Grid(i)));
        double logBest = StatisticsHelper.MinimizeBrentR(
            NegativeProfile, Grid(Math.Max(0, best - 1)), Grid(Math.Min(steps, best + 1)), Tolerance);
        // Brent's method does not evaluate the ends of the interval.
        if ((best == 0 || best == steps) && NegativeProfile(Grid(best)) <= NegativeProfile(logBest))
        {
            logBest = Grid(best);
        }

        double thetaBest = Math.Clamp(Math.Exp(logBest), options.MinimumTheta, options.MaximumTheta);
        return (SolveNegativeBinomialMean(k, c, thetaBest), thetaBest);
    }

    // Root a of the score Σ θ(k − ac)/(θ + ac), which falls with a; Newton's method in ln a inside a shrinking bracket.
    private static double SolveNegativeBinomialMean(double[] k, double[] c, double theta)
    {
        const int MaximumIterations = 200;
        const double Tolerance = 1e-14;
        double low = double.PositiveInfinity, high = 0.0;
        for (int i = 0; i < k.Length; i++)
        {
            low = Math.Min(low, k[i] / c[i]);
            high = Math.Max(high, k[i] / c[i]);
        }

        double a = k.Sum() / c.Sum();
        for (int iteration = 0; iteration < MaximumIterations && high - low > Tolerance * high; iteration++)
        {
            double score = 0.0, information = 0.0;
            for (int i = 0; i < k.Length; i++)
            {
                double mean = a * c[i];
                double weight = theta / (theta + mean);
                score += weight * (k[i] - mean);
                information += weight * mean * (k[i] + theta) / (theta + mean);
            }

            if (score >= 0.0)
            {
                low = a;
            }

            if (score <= 0.0)
            {
                high = a;
            }

            double next = a * Math.Exp(score / information);
            next = next > low && next < high ? next : 0.5 * (low + high);
            if (Math.Abs(next - a) <= Tolerance * a)
            {
                return next;
            }

            a = next;
        }

        return a;
    }

    /// <summary>Mean of −ln NB(k; μ, θ) without the term ln k!, which does not depend on the parameters.</summary>
    private static double NegativeBinomialLoss(double[] k, Func<int, double> meanOf, double theta)
    {
        double sum = 0.0;
        for (int i = 0; i < k.Length; i++)
        {
            double mean = meanOf(i);
            sum += ((k[i] + theta) * StatisticsHelper.Log1P(mean / theta)) - StatisticsHelper.LogRisingFactorialRatio(k[i], theta);
            if (k[i] > 0.0)
            {
                sum -= k[i] * Math.Log(mean);
            }
        }

        return sum / k.Length;
    }

    private static double[][] ValidateReadCountMatrix(IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> counts)
    {
        ValidateExpressionMatrix(genes, counts, minimumSamples: 2);
        double[][] k = [.. counts.Select(static row => row.ToArray())];
        return Array.Exists(k, static row => Array.Exists(row, static v => v < 0.0 || v != Math.Floor(v)))
            ? throw new ArgumentException("Read counts must be non-negative integers.", nameof(counts))
            : k;
    }

    // The model needs at least one read of every gene in every 100 samples.
    private static void ValidateFittedCounts(IReadOnlyList<string> genes, double[][] k, bool[] fitted)
    {
        const double SamplesPerRead = 100.0;
        for (int j = 0; j < k.Length; j++)
        {
            if (k[j].Sum() < k[j].Length / SamplesPerRead || !k[j].Where((v, i) => fitted[i] && v > 0.0).Any())
            {
                throw new ArgumentException(
                    $"Gene '{genes[j]}' has too few reads: at least one per {SamplesPerRead} samples is needed. Remove it first.", nameof(genes));
            }
        }
    }

    private static bool[] SamplesToFit(int samples, AberrantExpressionOptions options)
    {
        if (!(options.MinimumTheta > 0.0 && options.MinimumTheta < options.MaximumTheta && double.IsFinite(options.MaximumTheta)))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options, "0 < MinimumTheta < MaximumTheta is required.");
        }

        if (!Enum.IsDefined(options.Control) || !(options.ConvergenceThreshold >= 0.0) || options.MaximumIterations < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options, "The control, its threshold or iterations are out of range.");
        }

        var fitted = new bool[samples];
        Array.Fill(fitted, true);
        foreach (int sample in options.ExcludedSamples ?? [])
        {
            if (sample < 0 || sample >= samples)
            {
                throw new ArgumentOutOfRangeException(nameof(options), sample, "An excluded sample does not exist.");
            }

            fitted[sample] = false;
        }

        return fitted.Count(static f => f) >= 2
            ? fitted
            : throw new ArgumentException("At least two samples must be left to fit.", nameof(options));
    }

    #endregion
}
