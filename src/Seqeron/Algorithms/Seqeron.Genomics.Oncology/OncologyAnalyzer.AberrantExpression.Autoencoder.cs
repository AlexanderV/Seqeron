namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Control for confounders: autoencoder and principal components (ONCO-EXPR-001, OUTRIDER)

    /// <summary>How <see cref="DetectAberrantExpression"/> obtains the expected counts.</summary>
    public enum ConfounderControl
    {
        /// <summary>Size factor times the mean of the gene.</summary>
        None,

        /// <summary>Reconstruction of the log counts from their first principal components.</summary>
        PrincipalComponents,

        /// <summary>Autoencoder with negative binomial loss, started from the principal components.</summary>
        Autoencoder,
    }

    /// <summary>The fitted control for confounders.</summary>
    /// <param name="EncodingDimension">Number of hidden dimensions q.</param>
    /// <param name="LatentSpace">Encoded samples h, indexed [sample][dimension]; the sign of a dimension is arbitrary.</param>
    /// <param name="LossHistory">
    /// Average negative log-likelihood of the autoencoder: at the start, after the first decoder and θ steps, and after every
    /// encoder, decoder and θ step of each iteration. Empty for principal components.
    /// </param>
    public sealed record ConfounderModel(
        int EncodingDimension, IReadOnlyList<double[]> LatentSpace, IReadOnlyList<double> LossHistory);

    private const double MaximumLogMean = 700.0; // keeps exp() finite
    private const double MaximumWeight = 100.0; // bound of every weight and bias

    // x̃ of Eq. 5-6, indexed [sample][gene], and the gene means that were subtracted.
    private static (double[][] Centred, double[] Means) CentreLogCounts(double[][] k, double[] sizeFactors)
    {
        var centred = Array.ConvertAll(sizeFactors, _ => new double[k.Length]);
        var means = new double[k.Length];
        for (int j = 0; j < k.Length; j++)
        {
            double[] x = [.. k[j].Select((v, i) => Math.Log((v + 1.0) / sizeFactors[i]))];
            means[j] = StatisticsHelper.RMean(x);
            for (int i = 0; i < x.Length; i++)
            {
                centred[i][j] = x[i] - means[j];
            }
        }

        return (centred, means);
    }

    // c = s·exp(h·Wd + b) (Eq. 2-3), indexed [gene][sample].
    private static double[][] ExpectedCounts(double[][] latent, double[][] decoder, double[] bias, double[] sizeFactors)
    {
        var expected = new double[decoder.Length][];
        Parallel.For(0, decoder.Length, j => expected[j] =
            [.. latent.Select((h, i) => sizeFactors[i] * ExpectedFactor(bias[j] + DotProduct(h, decoder[j])))]);
        return expected;
    }

    private static double ExpectedFactor(double y) => Math.Exp(Math.Clamp(y, -MaximumLogMean, MaximumLogMean));

    /// <summary>Encoder and decoder are the first q loadings, the bias is the gene mean of the log counts.</summary>
    private static (double[][] Controlled, ConfounderModel Model) ControlByPrincipalComponents(
        double[][] k, double[] sizeFactors, int dimension)
    {
        (double[][] x, double[] bias) = CentreLogCounts(k, sizeFactors);
        PrincipalComponents.Result pca = PrincipalComponents.Compute(x, dimension);
        double[][] latent = [.. pca.Scores];
        return (ExpectedCounts(latent, LoadingsByGene(pca, k.Length), bias, sizeFactors), new ConfounderModel(dimension, latent, []));
    }

    private static double[][] LoadingsByGene(PrincipalComponents.Result pca, int genes) =>
        [.. Enumerable.Range(0, genes).Select(j => pca.Loadings.Select(l => l[j]).ToArray())];

    /// <summary>
    /// Fits the autoencoder c = s·exp(x̃·We·Wd + b) with negative binomial loss: repeated minimisation over the encoder, over
    /// decoder and bias, and over θ.
    /// </summary>
    /// <remarks>
    /// The encoder and decoder steps end where L-BFGS-B with the default settings of R <c>optim</c> ends, as in the original program.
    /// This is part of the method: the encoder step has more weights than data, and a minimum found to full accuracy follows the
    /// noise and gives other outliers.
    /// </remarks>
    private static (double[][] Controlled, double[] Thetas, ConfounderModel Model) FitAutoencoder(
        double[][] k, double[] sizeFactors, bool[] fitted, int dimension, AberrantExpressionOptions options)
    {
        (double[][] x, double[] bias) = CentreLogCounts(k, sizeFactors);
        PrincipalComponents.Result pca = PrincipalComponents.Compute(x, dimension);
        double[][] latent = [.. pca.Scores];
        double[][] decoder = LoadingsByGene(pca, k.Length);
        double[] encoder = [.. decoder.SelectMany(static w => w)];

        // As in the original program the first bias is the mean of ln(k + 1); the paper divides by the size factors. The decoder step
        // follows at once and fits the bias.
        bias = Array.ConvertAll(k, static row => StatisticsHelper.RMean([.. row.Select(static v => Math.Log(v + 1.0))]));
        double[] thetas = Array.ConvertAll(k, row => MomentTheta(row, options));
        double[] logSizeFactors = Array.ConvertAll(sizeFactors, Math.Log);

        var losses = new List<double>();
        void Record() => losses.Add(AutoencoderLoss(k, ExpectedCounts(latent, decoder, bias, sizeFactors), thetas));
        void UpdateDecoder()
        {
            Parallel.For(0, k.Length, j => UpdateDecoderOfGene(k[j], thetas[j], latent, logSizeFactors, fitted, decoder[j], ref bias[j]));
            Record();
        }

        void UpdateThetas()
        {
            double[][] c = ExpectedCounts(latent, decoder, bias, sizeFactors);
            Parallel.For(0, k.Length, j =>
            {
                double[] counts = [.. k[j].Where((_, i) => fitted[i])];
                double[] means = [.. c[j].Where((_, i) => fitted[i])];
                thetas[j] = StatisticsHelper.MinimizeBrentR(
                    theta => NegativeBinomialLoss(counts, i => means[i], theta), options.MinimumTheta, options.MaximumTheta);
            });
            Record();
        }

        Record();
        UpdateDecoder();
        UpdateThetas();
        for (int iteration = 0; iteration < options.MaximumIterations; iteration++)
        {
            double previous = losses[^1];
            encoder = UpdateEncoder(k, thetas, x, encoder, decoder, bias, logSizeFactors, fitted);
            latent = Array.ConvertAll(x, row => Encode(row, encoder, dimension));
            Record();
            UpdateDecoder();
            UpdateThetas();
            if (losses.TakeLast(3).All(l => Math.Abs(l - previous) < options.ConvergenceThreshold))
            {
                break;
            }
        }

        return (ExpectedCounts(latent, decoder, bias, sizeFactors), thetas, new ConfounderModel(dimension, latent, losses));
    }

    // Average −ln NB(k; c, θ) over all genes and samples.
    private static double AutoencoderLoss(double[][] k, double[][] expected, double[] thetas)
    {
        var losses = new double[k.Length];
        Parallel.For(0, k.Length, j => losses[j] =
            NegativeBinomialLoss(k[j], i => expected[j][i], thetas[j]) + k[j].Average(static v => StatisticsHelper.LogGamma(v + 1.0)));
        return losses.Average();
    }

    /// <summary>
    /// Starting value of θ by the method of moments with a robust variance: mean m and squared deviations are averaged without
    /// the lowest and highest eighth, the variance v is 1.51 times the latter (the factor of DESeq2 for this trimming), and
    /// θ = m²/(v − m), the largest value if v &lt; m.
    /// </summary>
    private static double MomentTheta(double[] counts, AberrantExpressionOptions options)
    {
        const double Trim = 1.0 / 8.0;
        const double VarianceScale = 1.51;
        const double SmallestMean = 0.01;
        static double TrimmedMean(IEnumerable<double> values)
        {
            double[] sorted = [.. values.Order()];
            int cut = (int)Math.Floor(sorted.Length * Trim);
            return StatisticsHelper.RMean(sorted[cut..^cut]);
        }

        double mean = Math.Max(TrimmedMean(counts), SmallestMean);
        double excess = (VarianceScale * TrimmedMean(counts.Select(v => (v - mean) * (v - mean)))) - mean;
        return excess < 0.0 ? options.MaximumTheta : Math.Clamp(mean * mean / excess, options.MinimumTheta, options.MaximumTheta);
    }

    /// <summary>Decoder step of one gene: bias and decoder weights with fixed θ and encoded samples.</summary>
    private static void UpdateDecoderOfGene(
        double[] k, double theta, double[][] latent, double[] logSizeFactors, bool[] fitted, double[] weights, ref double bias)
    {
        int[] samples = [.. Enumerable.Range(0, k.Length).Where(i => fitted[i])];
        double[][] design = Array.ConvertAll(samples, i => (double[])[1.0, .. latent[i]]);
        (double, double[]) Loss(double[] parameters)
        {
            double loss = 0.0;
            var gradient = new double[parameters.Length];
            for (int row = 0; row < samples.Length; row++)
            {
                int i = samples[row];
                (double value, double slope) = CountLoss(k[i], DotProduct(design[row], parameters), logSizeFactors[i], theta);
                loss += value;
                AddScaled(gradient, design[row], slope);
            }

            return (loss / samples.Length, Array.ConvertAll(gradient, g => g / samples.Length));
        }

        double[] best = StatisticsHelper.MinimizeLbfgsb(Loss, [bias, .. weights], -MaximumWeight, MaximumWeight).Parameters;
        bias = best[0];
        best.AsSpan(1).CopyTo(weights);
    }

    /// <summary>Encoder step: all weights We with fixed decoder, bias and θ. Encoder rows are genes, stored one after another.</summary>
    private static double[] UpdateEncoder(
        double[][] k, double[] thetas, double[][] x, double[] encoder, double[][] decoder, double[] bias, double[] logSizeFactors,
        bool[] fitted)
    {
        int q = decoder[0].Length;
        int[] samples = [.. Enumerable.Range(0, x.Length).Where(i => fitted[i])];
        double scale = 1.0 / ((double)samples.Length * k.Length);
        (double, double[]) Loss(double[] weights)
        {
            var losses = new double[samples.Length];
            var slopes = new double[samples.Length][];
            Parallel.For(0, samples.Length, row =>
            {
                int i = samples[row];
                double[] h = Encode(x[i], weights, q);
                var slope = new double[q];
                double loss = 0.0;
                for (int j = 0; j < k.Length; j++)
                {
                    (double value, double derivative) =
                        CountLoss(k[j][i], bias[j] + DotProduct(h, decoder[j]), logSizeFactors[i], thetas[j]);
                    loss += value;
                    AddScaled(slope, decoder[j], derivative);
                }

                (losses[row], slopes[row]) = (loss, slope);
            });
            var gradient = new double[weights.Length];
            Parallel.For(0, k.Length, j =>
            {
                Span<double> ofGene = gradient.AsSpan(j * q, q);
                for (int row = 0; row < samples.Length; row++)
                {
                    AddScaled(ofGene, slopes[row], x[samples[row]][j] * scale);
                }
            });
            return (losses.Sum() * scale, gradient);
        }

        return StatisticsHelper.MinimizeLbfgsb(Loss, encoder, -MaximumWeight, MaximumWeight).Parameters;
    }

    // h = x̃·We
    private static double[] Encode(double[] x, double[] encoder, int q)
    {
        var h = new double[q];
        for (int j = 0; j < x.Length; j++)
        {
            AddScaled(h, encoder.AsSpan(j * q, q), x[j]);
        }

        return h;
    }

    // −ln NB without the terms that depend on neither y nor the weights, (k + θ)·ln(c + θ) − k·ln c with ln c = ln s + y, and its
    // derivative with respect to y.
    private static (double Loss, double Slope) CountLoss(double k, double y, double logSizeFactor, double theta)
    {
        double logMean = logSizeFactor + Math.Clamp(y, -MaximumLogMean, MaximumLogMean);
        double ratio = theta * Math.Exp(-logMean);
        return (((k + theta) * (logMean + Math.Log(1.0 + ratio))) - (k * logMean), ((k + theta) / (1.0 + ratio)) - k);
    }

    private static void AddScaled(Span<double> target, ReadOnlySpan<double> v, double factor)
    {
        for (int i = 0; i < target.Length; i++)
        {
            target[i] += factor * v[i];
        }
    }

    private static double DotProduct(double[] a, double[] b)
    {
        double sum = 0.0;
        for (int i = 0; i < a.Length; i++)
        {
            sum += a[i] * b[i];
        }

        return sum;
    }

    #endregion
}
