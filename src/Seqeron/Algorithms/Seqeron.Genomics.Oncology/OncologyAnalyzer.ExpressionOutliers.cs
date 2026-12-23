namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Expression z-scores against a cohort (ONCO-EXPR-001, cBioPortal)

    /// <summary>
    /// Default minimum number of diploid samples with an expression value below which cBioPortal reports the whole gene as
    /// NA (<c>DEFAULT_MIN_NUM_DIPLOIDS</c> of <c>NormalizeExpressionLevels.java</c>).
    /// </summary>
    public const int DefaultMinimumDiploidSamples = 10;

    // MIN_NUM_ALLOWED_DIPLOIDS of NormalizeExpressionLevels.java: a smaller min_number_of_diploids is a fatal error.
    private const int SmallestAllowedMinimumDiploidSamples = 3;

    /// <summary>
    /// cBioPortal z-scores of one gene over a cohort, relative to the samples in which the gene is <b>diploid</b>
    /// (discrete copy number 0): z = (r − μ)/σ, with σ the sample standard deviation (divisor n − 1).
    /// </summary>
    /// <remarks>
    /// <c>NormalizeExpressionLevels.java</c> (cBioPortal/cbioportal-core, run by <c>convertExpressionZscores.pl</c>). The
    /// whole gene is NA when fewer than <paramref name="minimumDiploidSamples"/> diploid samples have a value or when
    /// σ = 0. Remove normal samples first, as the program does.
    /// </remarks>
    /// <param name="expression">Expression of the gene per sample; NaN = missing (NA).</param>
    /// <param name="copyNumbers">Discrete copy number of the gene per sample (0 = diploid); null = missing.</param>
    /// <param name="minimumDiploidSamples">Minimum number of diploid samples with a value (≥ 3, default 10).</param>
    /// <returns>One z-score per sample; NaN = NA.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">The lists differ in length.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minimumDiploidSamples"/> is below 3.</exception>
    public static double[] CalculateDiploidExpressionZScores(
        IReadOnlyList<double> expression,
        IReadOnlyList<int?> copyNumbers,
        int minimumDiploidSamples = DefaultMinimumDiploidSamples)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(copyNumbers);
        ArgumentOutOfRangeException.ThrowIfLessThan(minimumDiploidSamples, SmallestAllowedMinimumDiploidSamples);
        if (expression.Count != copyNumbers.Count)
        {
            throw new ArgumentException("One copy number per expression value is required.", nameof(copyNumbers));
        }

        double[] diploid = expression.Where((r, i) => copyNumbers[i] == 0 && !double.IsNaN(r)).ToArray();
        return diploid.Length < minimumDiploidSamples
            ? UndefinedZScores(expression.Count)
            : StandardizeExpression(expression, diploid, populationDeviation: false);
    }

    /// <summary>
    /// cBioPortal z-scores of one gene over a cohort, relative to <b>all</b> samples (the portal's default mRNA profile):
    /// z = (r − μ)/σ, with σ the <b>population</b> standard deviation (divisor n).
    /// </summary>
    /// <remarks>
    /// <c>NormalizeExpressionLevels_allsampleref.py</c> (cBioPortal/datahub-study-curation-tools), which divides by n where
    /// the diploid program divides by n − 1. All z-scores are NA when fewer than two reference values remain or σ = 0. The
    /// program rounds its output to 4 decimals; here the full value is returned.
    /// </remarks>
    /// <param name="expression">Expression of the gene per sample; NaN = missing (NA).</param>
    /// <param name="log2Transform">Option <c>-l</c>: replace r by log2(max(r, 0) + 1) first.</param>
    /// <param name="excludeNonPositiveFromReference">Option <c>-e</c>: values ≤ 0 (after the transform) are left out of μ and
    /// σ, but still receive a z-score.</param>
    /// <returns>One z-score per sample; NaN = NA.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="expression"/> is null.</exception>
    public static double[] CalculateAllSampleExpressionZScores(
        IReadOnlyList<double> expression,
        bool log2Transform = false,
        bool excludeNonPositiveFromReference = false)
    {
        ArgumentNullException.ThrowIfNull(expression);

        double[] values = expression
            .Select(r => log2Transform && !double.IsNaN(r) ? Math.Log2(Math.Max(r, 0.0) + 1.0) : r)
            .ToArray();
        double[] reference = excludeNonPositiveFromReference ? values.Where(static r => r > 0.0).ToArray() : values;
        return StandardizeExpression(values, reference, populationDeviation: true);
    }

    private static double[] StandardizeExpression(
        IReadOnlyList<double> values, IReadOnlyList<double> reference, bool populationDeviation) =>
        TryGetExpressionReference(reference, populationDeviation, out double mean, out double deviation)
            ? values.Select(r => (r - mean) / deviation).ToArray()
            : UndefinedZScores(values.Count);

    private static double[] UndefinedZScores(int count) => Enumerable.Repeat(double.NaN, count).ToArray();

    /// <summary>
    /// Mean and standard deviation of a reference population after removing missing (NaN) values. False where the z-score is
    /// NA: fewer than two values, no spread, or a deviation that is not finite.
    /// </summary>
    private static bool TryGetExpressionReference(
        IReadOnlyList<double> reference, bool populationDeviation, out double mean, out double deviation)
    {
        mean = deviation = double.NaN;
        double[] present = reference.Where(static r => !double.IsNaN(r)).ToArray();

        // A constant population is recognised by its values: the rounding error of the mean can leave a deviation of ~1e-17
        // instead of 0, which would give z-scores of ~1e20.
        if (present.Length < 2 || Array.TrueForAll(present, r => r == present[0]))
        {
            return false;
        }

        mean = StatisticsHelper.RMean(present);
        deviation = Math.Sqrt(populationDeviation
            ? StatisticsHelper.PopulationVariance(present)
            : StatisticsHelper.RSampleVariance(present));
        return deviation > 0.0 && double.IsFinite(deviation);
    }

    #endregion

    #region Cancer outlier statistics over a cohort: COPA, OS, ORT, MOST (ONCO-EXPR-001)

    /// <summary>Default COPA percentile, the intermediate of the three used by Tomlins et al. (0.75, 0.90, 0.95).</summary>
    public const double DefaultCopaPercentile = 0.90;

    /// <summary>
    /// COPA (cancer outlier profile analysis) statistic of one gene: the r-th quantile of the cancer samples after centring all
    /// samples on their median and scaling by their MAD (1.4826 · median|x − median|).
    /// </summary>
    /// <remarks>
    /// Tomlins et al. 2005, Science 310:644, as stated by Tibshirani &amp; Hastie 2007 (section 3) and Wu 2007 (Eq. 2.3–2.4).
    /// Tomlins et al. used cancer samples only: pass an empty <paramref name="normal"/> for that form. Quantiles are R type 7.
    /// </remarks>
    /// <param name="normal">Expression in the normal (reference) samples; may be empty. NaN = missing.</param>
    /// <param name="cancer">Expression in the cancer samples. NaN = missing.</param>
    /// <param name="percentile">r in [0, 1]; a low value (e.g. 0.05) looks for under-expression.</param>
    /// <param name="zeroMadReplacement">
    /// Value used in place of a MAD of 0; the default 0 makes such a gene NaN. The Bioconductor <c>copa</c> package uses
    /// <see cref="CopaZeroMadReplacement"/>.
    /// </param>
    /// <returns>The statistic, or NaN when the MAD is 0 and not replaced.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">No cancer value, or an infinite value.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="percentile"/> is outside [0, 1], or <paramref name="zeroMadReplacement"/> is negative or not finite.
    /// </exception>
    public static double CalculateCopaScore(
        IReadOnlyList<double> normal,
        IReadOnlyList<double> cancer,
        double percentile = DefaultCopaPercentile,
        double zeroMadReplacement = 0.0)
    {
        ValidatePercentile(percentile, nameof(percentile));

        double[] y = PresentExpression(cancer, nameof(cancer), minimum: 1);
        return TryStandardizeByMedian(PresentExpression(normal, nameof(normal), minimum: 0), y, zeroMadReplacement, out _, out double[] cancerScores)
            ? StatisticsHelper.SampleQuantileType7(cancerScores, percentile)
            : double.NaN;
    }

    /// <summary>
    /// Outlier-sum statistic of one gene (Tibshirani &amp; Hastie 2007, Biostatistics 8:2, Eq. 2.2–2.4): all samples are
    /// standardised by their median and MAD, and the cancer values beyond q75 + IQR (over) or q25 − IQR (under) of all samples
    /// are summed.
    /// </summary>
    /// <param name="normal">Expression in the normal samples; may be empty. NaN = missing.</param>
    /// <param name="cancer">Expression in the cancer samples. NaN = missing.</param>
    /// <param name="direction">Over (W, ≥ 0) or Under (W′, ≤ 0).</param>
    /// <param name="zeroMadReplacement">
    /// Value used in place of a MAD of 0; the default 0 makes such a gene NaN. The Bioconductor <c>copa</c> package uses
    /// <see cref="CopaZeroMadReplacement"/>.
    /// </param>
    /// <returns>The sum, 0 without outliers, or NaN when the MAD is 0 and not replaced.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">No cancer value, or an infinite value.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="zeroMadReplacement"/> is negative or not finite.</exception>
    public static double CalculateOutlierSum(
        IReadOnlyList<double> normal,
        IReadOnlyList<double> cancer,
        ExpressionDirection direction = ExpressionDirection.Over,
        double zeroMadReplacement = 0.0)
    {
        double[] y = PresentExpression(cancer, nameof(cancer), minimum: 1);
        double[] x = PresentExpression(normal, nameof(normal), minimum: 0);
        return TryStandardizeByMedian(x, y, zeroMadReplacement, out double[] all, out double[] cancerScores)
            ? SelectOutliers(cancerScores, all, direction).Sum()
            : double.NaN;
    }

    /// <summary>
    /// Two-sided outlier sum (Tibshirani &amp; Hastie 2007, section 2): the one of the over and under
    /// <see cref="CalculateOutlierSum"/> values with the larger magnitude, with its sign.
    /// </summary>
    /// <param name="normal">Expression in the normal samples; may be empty. NaN = missing.</param>
    /// <param name="cancer">Expression in the cancer samples. NaN = missing.</param>
    /// <returns>The signed sum, or NaN when the MAD is 0.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">No cancer value, or an infinite value.</exception>
    public static double CalculateTwoSidedOutlierSum(IReadOnlyList<double> normal, IReadOnlyList<double> cancer) =>
        CalculateTwoSidedOutlierSum(normal, cancer, zeroMadReplacement: 0.0);

    /// <inheritdoc cref="CalculateTwoSidedOutlierSum(IReadOnlyList{double}, IReadOnlyList{double})"/>
    /// <param name="zeroMadReplacement">
    /// Value used in place of a MAD of 0; the default 0 makes such a gene NaN. The Bioconductor <c>copa</c> package uses
    /// <see cref="CopaZeroMadReplacement"/>.
    /// </param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="zeroMadReplacement"/> is negative or not finite.</exception>
    public static double CalculateTwoSidedOutlierSum(
        IReadOnlyList<double> normal, IReadOnlyList<double> cancer, double zeroMadReplacement)
    {
        double over = CalculateOutlierSum(normal, cancer, ExpressionDirection.Over, zeroMadReplacement);
        double under = CalculateOutlierSum(normal, cancer, ExpressionDirection.Under, zeroMadReplacement);
        return -under > over ? under : over;
    }

    /// <summary>
    /// Outlier robust t-statistic (ORT) of one gene (Wu 2007, Biostatistics 8:566, Eq. 2.8–2.9 and section 5): the summed
    /// deviations, from the normal median, of the cancer values beyond q75 + IQR (over) or q25 − IQR (under) of the
    /// <b>normal</b> samples, divided by median{|xᵢ − med(normal)|, |yᵢ − med(cancer)|}. As in the paper no constant is applied.
    /// </summary>
    /// <param name="normal">Expression in the normal samples. NaN = missing.</param>
    /// <param name="cancer">Expression in the cancer samples. NaN = missing.</param>
    /// <param name="direction">Over (≥ 0) or Under (≤ 0).</param>
    /// <returns>The statistic, 0 without outliers, or NaN when the pooled median deviation is 0.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A group has no value, or a value is infinite.</exception>
    public static double CalculateOutlierRobustT(
        IReadOnlyList<double> normal,
        IReadOnlyList<double> cancer,
        ExpressionDirection direction = ExpressionDirection.Over)
    {
        double[] x = PresentExpression(normal, nameof(normal), minimum: 1);
        double[] y = PresentExpression(cancer, nameof(cancer), minimum: 1);
        double scale = PooledMedianDeviation(x, y, out double normalMedian);
        return scale > 0.0
            ? SelectOutliers(y, x, direction).Sum(v => v - normalMedian) / scale
            : double.NaN;
    }

    /// <summary>
    /// Maximum ordered subset t-statistic (MOST) of one gene (Lian 2008, Biostatistics 9:411, Eq. 6–8): over every k, the k most
    /// extreme cancer values are summed as deviations from the normal median, scaled by 1.4826 · the pooled median deviation,
    /// and standardised by the mean μ_k and deviation σ_k of the sum of the k largest of m standard normal values; the
    /// statistic is the maximum over k.
    /// </summary>
    /// <remarks>
    /// μ_k and σ_k are computed by numerical integration. The paper gives the over-expression form; Under applies it to the
    /// negated data, so a large positive value means outliers in either direction.
    /// </remarks>
    /// <param name="normal">Expression in the normal samples. NaN = missing.</param>
    /// <param name="cancer">Expression in the cancer samples. NaN = missing.</param>
    /// <param name="direction">Direction of the outliers looked for.</param>
    /// <returns>The statistic, or NaN when the pooled median deviation is 0.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A group has no value, or a value is infinite.</exception>
    public static double CalculateMaximumOrderedSubsetT(
        IReadOnlyList<double> normal,
        IReadOnlyList<double> cancer,
        ExpressionDirection direction = ExpressionDirection.Over)
    {
        double[] x = PresentExpression(normal, nameof(normal), minimum: 1);
        double[] y = PresentExpression(cancer, nameof(cancer), minimum: 1);
        return MaximumOrderedSubsetT(x, y, direction, TopNormalSumMoments(y.Length));
    }

    /// <summary>Moments of the sum of the k largest of m standard normal values for k = 1..m (index k − 1).</summary>
    private static (double Mean, double Deviation)[] TopNormalSumMoments(int m) =>
        [.. Enumerable.Range(1, m).Select(k => TopNormalSumMoments(k, m))];

    private static double MaximumOrderedSubsetT(
        double[] x, double[] y, ExpressionDirection direction, (double Mean, double Deviation)[] moments)
    {
        double scale = MadConsistencyConstant * PooledMedianDeviation(x, y, out double normalMedian);
        if (!(scale > 0.0))
        {
            return double.NaN;
        }

        double sign = direction == ExpressionDirection.Over ? 1.0 : -1.0;
        double[] deviations = y.Select(v => sign * (v - normalMedian)).OrderDescending().ToArray();
        double sum = 0.0;
        double best = double.NegativeInfinity;
        for (int k = 1; k <= deviations.Length; k++)
        {
            sum += deviations[k - 1];
            (double mean, double deviation) = moments[k - 1];
            best = Math.Max(best, ((sum / scale) - mean) / deviation);
        }

        return best;
    }

    /// <summary>
    /// Mean and standard deviation of the sum of the k largest of m independent standard normal values. Given the (k+1)-th
    /// largest value t, the k largest are independent normal values truncated to (t, ∞), with mean h = φ(t)/Q(t) and variance
    /// 1 + t·h − h²; the moments are integrated over the density of t (trapezoidal rule, which converges geometrically here).
    /// </summary>
    internal static (double Mean, double Deviation) TopNormalSumMoments(int k, int m)
    {
        if (k == m)
        {
            return (0.0, Math.Sqrt(m));
        }

        const double Limit = 12.0;
        const int StepsPerUnit = 32;
        double logCoefficient = StatisticsHelper.LogGamma(m + 1.0)
            - StatisticsHelper.LogGamma(m - k) - StatisticsHelper.LogGamma(k + 1.0);
        double weight = 0.0, first = 0.0, second = 0.0;
        for (int i = (int)(-Limit * StepsPerUnit); i <= Limit * StepsPerUnit; i++)
        {
            double t = (double)i / StepsPerUnit;
            double lower = 0.5 * StatisticsHelper.Erfc(-t / Math.Sqrt(2.0));
            double upper = 0.5 * StatisticsHelper.Erfc(t / Math.Sqrt(2.0));
            double phi = StatisticsHelper.NormalPDF(t, 0.0, 1.0);
            double density = Math.Exp(logCoefficient + ((m - k - 1) * Math.Log(lower)) + (k * Math.Log(upper))) * phi;
            double hazard = phi / upper;
            double conditionalMean = k * hazard;
            weight += density;
            first += density * conditionalMean;
            second += density * ((k * (1.0 + (t * hazard) - (hazard * hazard))) + (conditionalMean * conditionalMean));
        }

        double mean = first / weight;
        return (mean, Math.Sqrt((second / weight) - (mean * mean)));
    }

    private static double[] PresentExpression(IReadOnlyList<double> values, string name, int minimum)
    {
        if (values is null)
        {
            throw new ArgumentNullException(name);
        }

        double[] present = values.Where(static v => !double.IsNaN(v)).ToArray();
        if (present.Length < minimum)
        {
            throw new ArgumentException("The group has no expression value.", name);
        }

        return Array.Exists(present, double.IsInfinity)
            ? throw new ArgumentException("Expression values must be finite.", name)
            : present;
    }

    // x̃ = (x − median)/MAD over both groups; false when the MAD is 0 and not replaced.
    private static bool TryStandardizeByMedian(
        double[] normal, double[] cancer, double zeroMadReplacement, out double[] all, out double[] cancerScores)
    {
        bool defined = TryStandardizeByMedian([.. normal, .. cancer], zeroMadReplacement, out all);
        cancerScores = all[normal.Length..];
        return defined;
    }

    private static bool TryStandardizeByMedian(double[] pooled, double zeroMadReplacement, out double[] all)
    {
        if (!(zeroMadReplacement >= 0.0 && double.IsFinite(zeroMadReplacement)))
        {
            throw new ArgumentOutOfRangeException(
                nameof(zeroMadReplacement), zeroMadReplacement, "The replacement of a zero MAD must be finite and not negative.");
        }

        double median = StatisticsHelper.Median(pooled);
        double mad = RMad(pooled);
        double scale = mad > 0.0 ? mad : zeroMadReplacement;
        all = Array.ConvertAll(pooled, v => (v - median) / scale);
        return scale > 0.0;
    }

    private static void ValidatePercentile(double percentile, string name)
    {
        if (!(percentile >= 0.0 && percentile <= 1.0))
        {
            throw new ArgumentOutOfRangeException(name, percentile, "The percentile must lie in [0, 1].");
        }
    }

    private static double PooledMedianDeviation(double[] normal, double[] cancer, out double normalMedian)
    {
        double median1 = StatisticsHelper.Median(normal);
        double median2 = StatisticsHelper.Median(cancer);
        normalMedian = median1;
        return StatisticsHelper.Median(
            [.. normal.Select(v => Math.Abs(v - median1)), .. cancer.Select(v => Math.Abs(v - median2))]);
    }

    // Values beyond q75 + IQR (over) or q25 − IQR (under) of the reference values; strict.
    private static IEnumerable<double> SelectOutliers(double[] values, double[] reference, ExpressionDirection direction)
    {
        double q25 = StatisticsHelper.SampleQuantileType7(reference, 0.25);
        double q75 = StatisticsHelper.SampleQuantileType7(reference, 0.75);
        double range = q75 - q25;
        return direction == ExpressionDirection.Over
            ? values.Where(v => v > q75 + range)
            : values.Where(v => v < q25 - range);
    }

    #endregion

    #region Gene-signature scores: combined z-score, CORG, ssGSEA, singscore (ONCO-EXPR-001)

    /// <summary>Default ssGSEA rank exponent (Barbie et al. 2009; GSVA <c>ssgseaParam(alpha = 0.25)</c>).</summary>
    public const double DefaultSsGseaAlpha = 0.25;

    /// <summary>
    /// Condition-responsive genes of a pathway (Lee et al. 2008).
    /// </summary>
    /// <param name="Genes">The selected genes, in the order in which the search added them.</param>
    /// <param name="DiscriminativeScore">S(G): two-sample t of the activity, case minus control.</param>
    /// <param name="Activity">Combined z-score of the selected genes per sample.</param>
    public sealed record ConditionResponsiveGenes(
        IReadOnlyList<string> Genes, double DiscriminativeScore, IReadOnlyList<double> Activity);

    /// <summary>
    /// singscore of one sample. Up and Down are null for a single gene set.
    /// </summary>
    /// <param name="TotalScore">Total score.</param>
    /// <param name="TotalDispersion">MAD of the ranks (mean of the two sets' values when both are given).</param>
    /// <param name="UpScore">Score of the up-regulated set.</param>
    /// <param name="UpDispersion">MAD of the ranks of the up-regulated set.</param>
    /// <param name="DownScore">Score of the down-regulated set (high when its genes are low).</param>
    /// <param name="DownDispersion">MAD of the ranks of the down-regulated set.</param>
    public readonly record struct SingscoreResult(
        double TotalScore,
        double TotalDispersion,
        double? UpScore = null,
        double? UpDispersion = null,
        double? DownScore = null,
        double? DownDispersion = null);

    /// <summary>
    /// Combined z-score of each gene set in each sample: every gene is standardised over the samples (divisor n − 1), and the
    /// z-scores of the set's genes are combined with <see cref="CalculateSignatureScore"/>.
    /// </summary>
    /// <remarks>
    /// Lee et al. 2008 (PLoS Comput Biol 4:e1000217); GSVA <c>zscoreParam</c>, which removes constant genes first, ignores
    /// duplicate and unknown genes, and drops gene sets with no gene left.
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample (at least two); finite.</param>
    /// <param name="geneSets">Gene sets by name.</param>
    /// <returns>Per gene set, one score per sample.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Malformed matrix, duplicate gene, fewer than two samples or a non-finite value.</exception>
    public static IReadOnlyDictionary<string, double[]> CalculateCombinedZScores(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>> geneSets)
    {
        ArgumentNullException.ThrowIfNull(geneSets);
        int samples = ValidateExpressionMatrix(genes, expression, minimumSamples: 2);
        Dictionary<string, double[]> zScores = StandardizeGenes(genes, expression);

        var scores = new Dictionary<string, double[]>();
        foreach ((string name, IReadOnlyCollection<string> set) in geneSets)
        {
            double[][] members = set.Distinct().Where(zScores.ContainsKey).Select(g => zScores[g]).ToArray();
            if (members.Length > 0)
            {
                scores[name] = CombineZScores(members, samples);
            }
        }

        return scores;
    }

    /// <summary>
    /// Finds the condition-responsive genes (CORGs) of a pathway and its activity (Lee et al. 2008, "Pathway activity
    /// inference"): member genes are ranked by their two-sample t between the classes, ascending if the mean t is negative and
    /// descending otherwise; starting from the first, the next gene is added as long as it increases the t of the combined
    /// z-score (its negative in the ascending case).
    /// </summary>
    /// <remarks>
    /// The paper cites Fisher 1925 for t, i.e. Student's t with a pooled variance. Constant and unknown genes are left out.
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample; finite.</param>
    /// <param name="isCase">Class of each sample; each class needs at least one sample and both together three.</param>
    /// <param name="pathway">Member genes of the pathway.</param>
    /// <returns>The selected genes, their score and the activity per sample.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Malformed matrix or classes, or no usable pathway gene.</exception>
    public static ConditionResponsiveGenes IdentifyConditionResponsiveGenes(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> isCase,
        IReadOnlyCollection<string> pathway)
    {
        ArgumentNullException.ThrowIfNull(isCase);
        ArgumentNullException.ThrowIfNull(pathway);
        int samples = ValidateClasses(genes, expression, isCase, nameof(isCase), minimumSamples: 3);

        Dictionary<string, double[]> zScores = StandardizeGenes(genes, expression);
        var members = pathway.Distinct().Where(zScores.ContainsKey)
            .Select(g => (Gene: g, Z: zScores[g], T: PooledTStatistic(zScores[g], isCase)))
            .ToList();
        if (members.Count == 0)
        {
            throw new ArgumentException("No pathway gene has a varying expression row.", nameof(pathway));
        }

        double sign = members.Average(static g => g.T) < 0.0 ? -1.0 : 1.0;
        var ranked = members.OrderByDescending(g => sign * g.T).ToList();

        int selected = 1;
        double[] activity = CombineZScores([ranked[0].Z], samples);
        double score = PooledTStatistic(activity, isCase);
        while (selected < ranked.Count)
        {
            double[] candidate = CombineZScores(ranked.Take(selected + 1).Select(static g => g.Z).ToArray(), samples);
            double candidateScore = PooledTStatistic(candidate, isCase);
            if (!(sign * candidateScore > sign * score))
            {
                break;
            }

            (activity, score) = (candidate, candidateScore);
            selected++;
        }

        return new ConditionResponsiveGenes(ranked.Take(selected).Select(static g => g.Gene).ToArray(), score, activity);
    }

    /// <summary>
    /// ssGSEA score of each gene set in each sample (Barbie et al. 2009, Nature 462:108): the sum over the ranked gene list of
    /// the difference between the rank-weighted distribution of the set's genes and the distribution of the other genes.
    /// </summary>
    /// <remarks>
    /// GSVA <c>ssgseaParam</c>: average ranks truncated to integers, genes with equal ranks in input order, and, with
    /// <paramref name="normalize"/>, division by the range of all scores (all sets and samples), which needs a non-zero
    /// range. A set that covers every gene has no score (NaN), and then normalisation is refused as in GSVA. The paper
    /// normalises over all samples without giving a formula.
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample; finite.</param>
    /// <param name="geneSets">Gene sets by name; duplicate and unknown genes are ignored, sets left empty are dropped.</param>
    /// <param name="alpha">Exponent of the rank weight (≥ 0).</param>
    /// <param name="normalize">Divide by the range of the scores.</param>
    /// <returns>Per gene set, one score per sample.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Malformed matrix, duplicate gene or a non-finite value.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="alpha"/> is negative or not finite.</exception>
    /// <exception cref="InvalidOperationException">The scores have no finite, non-zero range to normalise by.</exception>
    public static IReadOnlyDictionary<string, double[]> CalculateSsGseaScores(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>> geneSets,
        double alpha = DefaultSsGseaAlpha,
        bool normalize = true)
    {
        ArgumentNullException.ThrowIfNull(geneSets);
        if (!(alpha >= 0.0 && double.IsFinite(alpha)))
        {
            throw new ArgumentOutOfRangeException(nameof(alpha), alpha, "The exponent must be finite and not negative.");
        }

        int samples = ValidateExpressionMatrix(genes, expression, minimumSamples: 1);
        var rows = new Dictionary<string, int>();
        for (int i = 0; i < genes.Count; i++)
        {
            rows[genes[i]] = i;
        }

        var sets = geneSets
            .Select(s => (s.Key, Rows: s.Value.Distinct().Where(rows.ContainsKey).Select(g => rows[g]).ToArray()))
            .Where(static s => s.Rows.Length > 0)
            .ToList();
        var scores = sets.ToDictionary(static s => s.Key, _ => new double[samples]);

        int n = genes.Count;
        for (int sample = 0; sample < samples; sample++)
        {
            int[] ranks = Array.ConvertAll(
                StatisticsHelper.AverageRanks(expression.Select(row => row[sample]).ToArray()), static r => (int)r);
            // Number of list positions from the gene to the end: n for the first gene of the descending order.
            var remaining = new int[n];
            int position = 0;
            foreach (int row in Enumerable.Range(0, n).OrderByDescending(i => ranks[i]))
            {
                remaining[row] = n - position++;
            }

            foreach ((string name, int[] members) in sets)
            {
                double weightedSum = 0.0, weightSum = 0.0, remainingSum = 0.0;
                foreach (int row in members)
                {
                    double weight = Math.Pow(ranks[row], alpha);
                    weightedSum += weight * remaining[row];
                    weightSum += weight;
                    remainingSum += remaining[row];
                }

                double outside = ((n * (n + 1.0) / 2.0) - remainingSum) / (n - members.Length);
                scores[name][sample] = (weightedSum / weightSum) - outside;
            }
        }

        if (normalize && scores.Count > 0)
        {
            double range = scores.Values.Max(static s => s.Max()) - scores.Values.Min(static s => s.Min());
            if (!(range > 0.0) || scores.Values.Any(static s => s.Any(double.IsNaN)))
            {
                throw new InvalidOperationException("The ssGSEA scores have no finite, non-zero range to normalise by.");
            }

            foreach (double[] row in scores.Values)
            {
                for (int i = 0; i < row.Length; i++)
                {
                    row[i] /= range;
                }
            }
        }

        return scores;
    }

    /// <summary>
    /// singscore of one sample (Foroutan et al. 2018, BMC Bioinformatics 19:404): the mean rank of the signature genes, scaled
    /// between its smallest and largest possible value; for an up and a down set the two scores are added.
    /// </summary>
    /// <remarks>
    /// Bioconductor <c>singscore</c>: <c>simpleScore(rankGenes(x))</c> with ties given the smallest rank and the MAD as
    /// dispersion. With <paramref name="stableGenes"/> (Bhuva et al. 2020) the rank is (1 + number of stable genes below the
    /// gene)/(1 + number of stable genes). Unknown and duplicate signature genes are ignored. For an undirected set of k
    /// among N genes the package is followed: distance from the rounded-up median rank, bounds (⌊k/2⌋ + 1)/2 and
    /// (2⌈N/2⌉ − ⌊k/2⌋ + 1)/2. The paper prints the centre ⌈N/2⌉ (one rank lower for even N) and bounds with ⌈k/2⌉ and N.
    /// With either form extreme sets can score slightly below 0, and the maximum stays below 1.
    /// </remarks>
    /// <param name="sample">Expression per gene; finite.</param>
    /// <param name="upSet">Up-regulated genes, or the whole signature.</param>
    /// <param name="downSet">Down-regulated genes, if known.</param>
    /// <param name="stableGenes">Stably expressed genes to rank against; null ranks against all genes.</param>
    /// <param name="centerScore">Subtract 0.5 from each score, so that 0 is neutral. Not applied to an undirected set.</param>
    /// <param name="knownDirection">False when the signature mixes up- and down-regulated genes of unknown direction: genes at
    /// either end of the ranking then score high.</param>
    /// <returns>The score and dispersion, or null when no gene of a given set is in the sample.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sample"/> or <paramref name="upSet"/> is null.</exception>
    /// <exception cref="ArgumentException">A value is not finite, no stable gene is in the sample, or a down set is given for an
    /// undirected signature.</exception>
    public static SingscoreResult? CalculateSingscore(
        IReadOnlyDictionary<string, double> sample,
        IReadOnlyCollection<string> upSet,
        IReadOnlyCollection<string>? downSet = null,
        IReadOnlyCollection<string>? stableGenes = null,
        bool centerScore = true,
        bool knownDirection = true)
    {
        ValidateSingscoreInput(sample, upSet, downSet, knownDirection);
        string[] up = SignatureGenesIn(sample, upSet);
        string[]? down = downSet is null ? null : SignatureGenesIn(sample, downSet);
        return up.Length == 0 || down is { Length: 0 }
            ? null
            : ScoreRankedSample(RankForSingscore(sample, stableGenes, knownDirection), up, down, stableGenes is not null, centerScore, knownDirection);
    }

    private static void ValidateSingscoreInput(
        IReadOnlyDictionary<string, double> sample, IReadOnlyCollection<string> upSet, IReadOnlyCollection<string>? downSet, bool knownDirection)
    {
        ArgumentNullException.ThrowIfNull(sample);
        ArgumentNullException.ThrowIfNull(upSet);
        if (sample.Values.Any(static v => !double.IsFinite(v)))
        {
            throw new ArgumentException("Expression values must be finite.", nameof(sample));
        }

        if (!knownDirection && downSet is not null)
        {
            throw new ArgumentException("A down-regulated set has a known direction.", nameof(downSet));
        }
    }

    private static string[] SignatureGenesIn(IReadOnlyDictionary<string, double> sample, IReadOnlyCollection<string> set)
        => set.Distinct().Where(sample.ContainsKey).ToArray();

    // simpleScore for one column of rankGenes; both sets hold only genes of the sample.
    private static SingscoreResult ScoreRankedSample(
        Dictionary<string, double> ranks, string[] up, string[]? down, bool stable, bool centerScore, bool knownDirection)
    {
        double offset = centerScore && knownDirection ? -0.5 : 0.0;
        (double upScore, double upDispersion) = ScoreSingscoreSet(up);
        if (down is null)
        {
            return new SingscoreResult(upScore + offset, upDispersion);
        }

        (double downScore, double downDispersion) = ScoreSingscoreSet(down);
        upScore += offset;
        downScore = 1.0 - downScore + offset;
        return new SingscoreResult(
            upScore + downScore, (upDispersion + downDispersion) / 2.0, upScore, upDispersion, downScore, downDispersion);

        (double Score, double Dispersion) ScoreSingscoreSet(string[] set)
        {
            double[] setRanks = Array.ConvertAll(set, g => ranks[g]);
            double low = 0.0, high = 1.0;
            if (!stable)
            {
                // An undirected set has two genes at each distance from the middle, so half as many distinct ranks.
                double size = knownDirection ? set.Length : Math.Floor(set.Length / 2.0);
                double background = knownDirection ? ranks.Count : Math.Ceiling(ranks.Count / 2.0);
                low = (size + 1.0) / 2.0;
                high = ((2.0 * background) - size + 1.0) / 2.0;
            }

            return ((setRanks.Average() - low) / (high - low), RMad(setRanks));
        }
    }

    // rankGenes: the smallest rank of the ties, or the rank among the stable genes scaled to (0, 1].
    // For an unknown direction the distance from the middle rank.
    private static Dictionary<string, double> RankForSingscore(
        IReadOnlyDictionary<string, double> sample, IReadOnlyCollection<string>? stableGenes, bool knownDirection)
    {
        double[] sorted = (stableGenes?.Distinct().Where(sample.ContainsKey).Select(g => sample[g]) ?? sample.Values)
            .Order().ToArray();
        if (sorted.Length == 0 && stableGenes is not null)
        {
            throw new ArgumentException("No stable gene is in the sample.", nameof(stableGenes));
        }

        double scale = stableGenes is null ? 1.0 : sorted.Length + 1.0;
        var ranks = sample.ToDictionary(static g => g.Key, g => (CountBelow(g.Value) + 1.0) / scale);
        if (knownDirection)
        {
            return ranks;
        }

        double middle = Math.Ceiling(StatisticsHelper.Median(ranks.Values.ToArray()));
        return ranks.ToDictionary(static r => r.Key, r => Math.Abs(r.Value - middle));

        int CountBelow(double value)
        {
            int low = 0, high = sorted.Length;
            while (low < high)
            {
                int middle = (low + high) / 2;
                if (sorted[middle] < value) low = middle + 1;
                else high = middle;
            }

            return low;
        }
    }

    private static int ValidateExpressionMatrix(
        IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> expression, int minimumSamples)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(expression);
        if (genes.Count == 0 || genes.Count != expression.Count || genes.Distinct().Count() != genes.Count)
        {
            throw new ArgumentException("One expression row per gene and unique genes are required.", nameof(genes));
        }

        int samples = expression[0].Count;
        if (samples < minimumSamples || expression.Any(row => row.Count != samples || row.Any(static v => !double.IsFinite(v))))
        {
            throw new ArgumentException(
                $"Every row must hold the same number (at least {minimumSamples}) of finite values.", nameof(expression));
        }

        return samples;
    }

    // z-scores (divisor n − 1) of the genes that vary over the samples.
    private static Dictionary<string, double[]> StandardizeGenes(
        IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> expression)
    {
        var zScores = new Dictionary<string, double[]>();
        for (int i = 0; i < genes.Count; i++)
        {
            double[] z = StandardizeExpression(expression[i], expression[i], populationDeviation: false);
            if (!double.IsNaN(z[0]))
            {
                zScores[genes[i]] = z;
            }
        }

        return zScores;
    }

    private static double[] CombineZScores(IReadOnlyList<double[]> members, int samples) =>
        Enumerable.Range(0, samples)
            .Select(sample => CalculateSignatureScore(members.Select(z => z[sample]).ToArray()))
            .ToArray();

    // Student's two-sample t with a pooled variance, case minus control.
    private static double PooledTStatistic(double[] values, IReadOnlyList<bool> isCase)
    {
        double[] cases = values.Where((_, i) => isCase[i]).ToArray();
        double[] controls = values.Where((_, i) => !isCase[i]).ToArray();
        double difference = StatisticsHelper.RMean(cases) - StatisticsHelper.RMean(controls);
        double squares = (StatisticsHelper.PopulationVariance(cases) * cases.Length)
            + (StatisticsHelper.PopulationVariance(controls) * controls.Length);
        double pooled = squares / (values.Length - 2);
        return difference / Math.Sqrt(pooled * ((1.0 / cases.Length) + (1.0 / controls.Length)));
    }

    #endregion
}
