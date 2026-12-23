using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Encoding dimension (ONCO-EXPR-001, OUTRIDER)

    /// <summary>Encoding dimension found by the optimal hard threshold for singular values.</summary>
    /// <param name="Dimension">
    /// Number of singular values above the threshold; 2, the smallest dimension the autoencoder accepts, if there are fewer.
    /// </param>
    /// <param name="Threshold">The threshold ω(β)·median.</param>
    /// <param name="SingularValues">Singular values of the matrix of z-scores, in descending order.</param>
    public sealed record EncodingDimensionEstimate(int Dimension, double Threshold, IReadOnlyList<double> SingularValues);

    /// <summary>
    /// Encoding dimension for <see cref="DetectAberrantExpression"/>: the number of singular values of the gene-wise z-scores of
    /// log2(k/s + 1) that exceed what noise alone gives (Gavish, Donoho 2014, optimal hard threshold for an unknown noise level).
    /// Fast; the default of the original program since version 1.26.2.
    /// </summary>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="counts">Raw read counts, one row per gene and one column per sample (at least two).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// Malformed counts, no gene with reads in every sample, or a gene with the same normalised count in every sample.
    /// </exception>
    public static EncodingDimensionEstimate EstimateEncodingDimension(
        IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> counts)
    {
        const int SmallestDimension = 2;
        double[][] k = ValidateReadCountMatrix(genes, counts);
        int samples = k[0].Length;
        double[] sizeFactors = MedianOfRatiosSizeFactors(k);
        var z = new double[k.Length][];
        for (int j = 0; j < k.Length; j++)
        {
            double[] logs = [.. k[j].Select((v, i) => Math.Log2((v / sizeFactors[i]) + 1.0))];
            z[j] = StandardizeExpression(logs, logs, populationDeviation: false);
            if (double.IsNaN(z[j][0]))
            {
                throw new ArgumentException($"Gene '{genes[j]}' does not vary. Remove it first.", nameof(genes));
            }
        }

        // The genes have mean 0, so the singular values are those of the principal components with the samples as observations.
        int smaller = Math.Min(k.Length, samples);
        PrincipalComponents.Result pca = PrincipalComponents.Compute(
            [.. Enumerable.Range(0, samples).Select(i => Array.ConvertAll(z, row => row[i]))], smaller);
        double[] singular = [.. pca.ExplainedVariance.Select(v => Math.Sqrt(v * (samples - 1)))];
        double threshold = OptimalHardThresholdCoefficient((double)smaller / Math.Max(k.Length, samples)) * StatisticsHelper.Median(singular);
        int above = singular.Count(s => s > threshold);
        return new EncodingDimensionEstimate(above > 0 ? Math.Max(above, SmallestDimension) : SmallestDimension, threshold, singular);
    }

    private static double[] MedianOfRatiosSizeFactors(double[][] k) =>
        [.. TranscriptomeAnalyzer.CalculateSizeFactors(
            [.. Enumerable.Range(0, k[0].Length).Select(i => Array.ConvertAll(k, row => row[i]))])];

    /// <summary>
    /// ω(β) = λ*(β)/√μ(β) of Gavish and Donoho (2014, Eq. 3 and section III-E) for a matrix with aspect ratio β ≤ 1;
    /// μ(β) is the median of the Marchenko–Pastur distribution.
    /// </summary>
    internal static double OptimalHardThresholdCoefficient(double beta)
    {
        double root = Math.Sqrt((beta * beta) + (14.0 * beta) + 1.0);
        double lambda = Math.Sqrt((2.0 * (beta + 1.0)) + (8.0 * beta / (beta + 1.0 + root)));
        return lambda / Math.Sqrt(MarchenkoPasturMedian(beta));
    }

    // Median of the density √((β₊ − t)(t − β₋))/(2πβt) on [β₋, β₊], β± = (1 ± √β)². With t = 1 + β − 2√β·cos φ the density becomes
    // 2·sin²φ/(π·t) on [0, π], which has no singularity.
    private static double MarchenkoPasturMedian(double beta)
    {
        const int Intervals = 2000; // Simpson's rule
        const int Bisections = 60;
        double root = Math.Sqrt(beta);
        double Position(double phi) => ((1.0 - root) * (1.0 - root)) + (4.0 * root * Math.Pow(Math.Sin(phi / 2.0), 2));
        double Density(double phi)
        {
            double sine = Math.Sin(phi), t = Position(phi);
            return t > 0.0 ? 2.0 * sine * sine / (Math.PI * t) : 2.0 / Math.PI; // limit for β = 1, φ → 0
        }

        double Probability(double end)
        {
            double step = end / Intervals, sum = Density(0.0) + Density(end);
            for (int i = 1; i < Intervals; i++)
            {
                sum += (i % 2 == 1 ? 4.0 : 2.0) * Density(i * step);
            }

            return sum * step / 3.0;
        }

        double low = 0.0, high = Math.PI;
        for (int i = 0; i < Bisections; i++)
        {
            double middle = 0.5 * (low + high);
            (low, high) = Probability(middle) < 0.5 ? (middle, high) : (low, middle);
        }

        return Position(0.5 * (low + high));
    }

    /// <summary>Which artificial outliers <see cref="SearchEncodingDimension"/> adds.</summary>
    public enum InjectedOutlierDirection
    {
        /// <summary>Counts that are too high and counts that are too low, equally often.</summary>
        Both,

        /// <summary>Only counts that are too high.</summary>
        Overexpression,

        /// <summary>Only counts that are too low.</summary>
        Underexpression,
    }

    /// <summary>Settings of <see cref="SearchEncodingDimension"/>; the defaults are those of the paper.</summary>
    public sealed record EncodingDimensionSearchOptions
    {
        /// <summary>Dimensions to try; null = 2, 4, ... up to 100 and below the number of samples and of genes.</summary>
        public IReadOnlyList<int>? Dimensions { get; init; }

        /// <summary>Share of the counts that are replaced by outliers.</summary>
        public double Frequency { get; init; } = 0.01;

        /// <summary>Median of the log-normal distribution of the outlier z-scores.</summary>
        public double MedianZScore { get; init; } = 3.0;

        /// <summary>Geometric standard deviation of the outlier z-scores; 1 = all outliers have the same z-score.</summary>
        public double ZScoreSpread { get; init; } = 1.6;

        /// <summary>Which outliers are added.</summary>
        public InjectedOutlierDirection Direction { get; init; }

        /// <summary>Seed of the random numbers; the outliers are those of R after <c>set.seed(Seed)</c>.</summary>
        public int Seed { get; init; } = 1;
    }

    /// <summary>An artificial outlier.</summary>
    /// <param name="Gene">Index of the gene.</param>
    /// <param name="Sample">Index of the sample.</param>
    /// <param name="ZScore">Its z-score; negative if the count was lowered.</param>
    /// <param name="Count">The count that replaced the original one.</param>
    public readonly record struct InjectedOutlier(int Gene, int Sample, double ZScore, double Count);

    /// <summary>Result of <see cref="SearchEncodingDimension"/>.</summary>
    /// <param name="Dimension">The dimension with the largest area; the first one of equal areas.</param>
    /// <param name="PrecisionRecallAreas">Area under the precision-recall curve for every dimension tried.</param>
    /// <param name="Outliers">The artificial outliers.</param>
    public sealed record EncodingDimensionSearch(
        int Dimension, IReadOnlyList<(int Dimension, double Area)> PrecisionRecallAreas, IReadOnlyList<InjectedOutlier> Outliers);

    /// <summary>
    /// Encoding dimension by the method of the paper (Brechtmann et al. 2018): some counts are replaced by outliers, the model is
    /// fitted for each dimension, and the dimension whose p-values find the outliers best (area under the precision-recall
    /// curve) is taken. One complete fit per dimension; <see cref="EstimateEncodingDimension"/> is much faster.
    /// </summary>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="counts">Raw read counts, one row per gene and one column per sample.</param>
    /// <param name="search">Settings of the search; null = defaults.</param>
    /// <param name="model">
    /// Settings of the fit. The encoding dimension is ignored; <see cref="ConfounderControl.None"/> stands for the autoencoder.
    /// Null = defaults.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="genes"/> or <paramref name="counts"/> is null.</exception>
    /// <exception cref="ArgumentException">Malformed counts, no dimension to try, or no outlier could be added.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static EncodingDimensionSearch SearchEncodingDimension(
        IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> counts, EncodingDimensionSearchOptions? search = null,
        AberrantExpressionOptions? model = null)
    {
        search ??= new EncodingDimensionSearchOptions();
        model ??= new AberrantExpressionOptions();
        double[][] k = ValidateReadCountMatrix(genes, counts);
        IReadOnlyList<int> dimensions = DimensionsToTry(k, search);
        (double[][] corrupted, List<InjectedOutlier> outliers) = InjectOutliers(k, search);
        if (outliers.Count == 0)
        {
            throw new ArgumentException("No outlier was added: too few counts for this frequency.", nameof(search));
        }

        var isOutlier = Array.ConvertAll(k, static row => new bool[row.Length]);
        outliers.ForEach(o => isOutlier[o.Gene][o.Sample] = true);
        bool[] labels = [.. isOutlier.SelectMany(static row => row)];
        ConfounderControl control = model.Control == ConfounderControl.None ? ConfounderControl.Autoencoder : model.Control;
        var areas = dimensions.Select(q =>
        {
            AberrantExpressionResult result = DetectAberrantExpression(genes, corrupted, model with { Control = control, EncodingDimension = q });
            return (Dimension: q, Area: PrecisionRecallArea([.. result.PValues.SelectMany(static row => row)], labels));
        }).ToArray();
        return new EncodingDimensionSearch(areas.MaxBy(static a => Math.Round(a.Area, 10)).Dimension, areas, outliers);
    }

    private static IReadOnlyList<int> DimensionsToTry(double[][] k, EncodingDimensionSearchOptions search)
    {
        const int Smallest = 2, Largest = 100, Step = 2;
        if (!(search.Frequency > 0.0 && search.Frequency < 1.0) || !(search.MedianZScore > 0.0) || !(search.ZScoreSpread >= 1.0)
            || !double.IsFinite(search.MedianZScore) || !double.IsFinite(search.ZScoreSpread) || !Enum.IsDefined(search.Direction))
        {
            throw new ArgumentOutOfRangeException(nameof(search), search, "A setting of the outliers is out of range.");
        }

        int limit = Math.Min(Largest, Math.Min(k.Length, k[0].Length) - 1);
        IReadOnlyList<int> dimensions = search.Dimensions
            ?? [.. Enumerable.Range(0, Largest).Select(i => Smallest + (i * Step)).TakeWhile(q => q <= limit)];
        return dimensions.Count > 0 ? dimensions : throw new ArgumentException("There is no dimension to try.", nameof(search));
    }

    /// <summary>
    /// Replaces counts by outliers with z-score z: k = round(s·2^(u ± z·σ)), u = log2(k/s + 1), σ = standard deviation of u over
    /// the samples of the gene. Counts above ten times the largest count, unchanged counts, and a count of 0 in a gene that
    /// has no reads in the other samples are not used.
    /// </summary>
    private static (double[][] Counts, List<InjectedOutlier> Outliers) InjectOutliers(double[][] k, EncodingDimensionSearchOptions search)
    {
        const double LargestFactor = 10.0;
        int samples = k[0].Length;
        var random = new RDefaultRandom(search.Seed);
        var directions = new int[k.Length * samples]; // sample by sample
        for (int cell = 0; cell < directions.Length; cell++)
        {
            double u = random.NextUniform();
            int drawn = u <= 1.0 - (search.Frequency / 2.0) ? -1 : 1;
            directions[cell] = u <= 1.0 - search.Frequency ? 0 : drawn;
        }

        double[] sizeFactors = MedianOfRatiosSizeFactors(k);
        double[][] logs = Array.ConvertAll(k, row => row.Select((v, i) => Math.Log2(1.0 + (v / sizeFactors[i]))).ToArray());
        double limit = Math.Min(LargestFactor * k.Max(static row => row.Max()), int.MaxValue);
        double[][] corrupted = Array.ConvertAll(k, static row => (double[])row.Clone());
        var outliers = new List<InjectedOutlier>();
        for (int cell = 0; cell < directions.Length; cell++)
        {
            if (directions[cell] == 0)
            {
                continue;
            }

            (int i, int j) = Math.DivRem(cell, k.Length);
            int direction = search.Direction switch
            {
                InjectedOutlierDirection.Overexpression => 1,
                InjectedOutlierDirection.Underexpression => -1,
                _ => directions[cell],
            };
            double z = direction * Math.Exp(Math.Log(search.MedianZScore) + (Math.Log(search.ZScoreSpread) * random.NextNormal()));
            double deviation = Math.Sqrt(StatisticsHelper.RSampleVariance(logs[j]));
            double count = Math.Round(sizeFactors[i] * Math.Pow(2.0, logs[j][i] + (z * deviation)));
            bool leavesNoReads = count == 0.0 && !corrupted[j].Where((v, other) => other != i && v != 0.0).Any();
            if (count < limit && count != corrupted[j][i] && !leavesNoReads)
            {
                corrupted[j][i] = count;
                outliers.Add(new InjectedOutlier(j, i, z, count));
            }
        }

        return (corrupted, outliers);
    }

    /// <summary>
    /// Area under the precision-recall curve with the interpolation of Davis and Goadrich in its continuous form (Keilwagen,
    /// Grosse, Grau 2014): between two thresholds the false positives grow linearly with the true positives.
    /// </summary>
    internal static double PrecisionRecallArea(double[] pValues, bool[] labels)
    {
        double positives = labels.Count(static l => l), area = 0.0, truePositives = 0.0, falsePositives = 0.0;
        foreach (var group in Enumerable.Range(0, labels.Length).GroupBy(i => pValues[i]).OrderBy(static g => g.Key))
        {
            double found = group.Count(i => labels[i]), wrong = group.Count() - found;
            if (found > 0.0)
            {
                double ratio = wrong / found, slope = 1.0 + ratio;
                double offset = (falsePositives - (ratio * truePositives)) / positives;
                double before = truePositives / positives, after = (truePositives + found) / positives;
                double curved = offset == 0.0
                    ? 0.0
                    : offset / slope * (Math.Log((slope * after) + offset) - Math.Log((slope * before) + offset));
                area += (after - before - curved) / slope;
            }

            truePositives += found;
            falsePositives += wrong;
        }

        return area;
    }

    #endregion
}
