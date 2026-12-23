namespace Seqeron.Genomics.Annotation;

// Shrinkage of log fold changes: the normal prior of Love, Huber & Anders (2014, Genome Biology 15:550, "Shrinkage estimation of
// logarithmic fold changes"; lfcShrink type "normal" of DESeq2) and the Cauchy prior of Zhu, Ibrahim & Love (2019, Bioinformatics 35:2084; apeglm).
// Written from the papers, the manual pages of DESeq2 and PyDESeq2 0.7.0 (MIT licence, see Data/TranscriptomeAnalyzer.LICENSE.md). Oracles:
// tools/review/oracles/B19/diff_design_oracle.R and diff_design_oracle.py.
public static partial class TranscriptomeAnalyzer
{
    /// <summary>Prior distribution of the log fold changes.</summary>
    public enum FoldChangePrior
    {
        /// <summary>No prior: maximum-likelihood estimates.</summary>
        None,

        /// <summary>Zero-centred normal prior on every coefficient except the intercept (Love et al. 2014). It also shrinks large,
        /// well supported fold changes.</summary>
        Normal,

        /// <summary>Zero-centred Cauchy prior on the shrunken coefficient (Zhu et al. 2019), whose heavy tails keep large fold changes.
        /// </summary>
        Cauchy,
    }

    /// <summary>Shrunken fold change of one gene.</summary>
    /// <param name="GeneId">Gene identifier.</param>
    /// <param name="Log2FoldChange">Mode of the posterior distribution; NaN without reads.</param>
    /// <param name="PosteriorDeviation">Standard deviation of the normal approximation at the mode, on the log2 scale.</param>
    /// <param name="FalseSignRate">Local false sign rate: posterior probability that the true fold change has the other sign.</param>
    /// <param name="SValue">Mean local false sign rate of all genes whose rate is not larger (Stephens 2016): the expected share of wrong
    /// signs when this gene and all better ones are selected.</param>
    public readonly record struct ShrunkenFoldChange(
        string GeneId, double Log2FoldChange, double PosteriorDeviation, double FalseSignRate, double SValue);

    /// <summary>Shrunken fold changes of all genes.</summary>
    /// <param name="PriorScale">Standard deviation of the normal prior or scale of the Cauchy prior, on the log2 scale.</param>
    /// <param name="Genes">One result per gene in the order of the input.</param>
    public sealed record FoldChangeShrinkage(double PriorScale, IReadOnlyList<ShrunkenFoldChange> Genes);

    private const double SmallestPriorScale = 1e-3; // natural log scale; keeps the precision finite without any effect
    private static readonly (double, double) NoPosterior = (double.NaN, double.NaN);

    private static double FalseSignRate((double Mode, double Deviation) posterior) => posterior.Mode == 0
        ? 0.5
        : StatisticsHelper.Erfc(Math.Abs(posterior.Mode / posterior.Deviation) / Math.Sqrt(2)) / 2;

    private static double[] SValues(double[] falseSignRates)
    {
        double[] sorted = falseSignRates.Where(rate => !double.IsNaN(rate)).Order().ToArray();
        var values = new Dictionary<double, double>();
        double sum = 0;
        for (int i = 0; i < sorted.Length; i++)
        {
            sum += sorted[i];
            values[sorted[i]] = sum / (i + 1); // the last of several equal rates counts
        }

        return falseSignRates.Select(rate => double.IsNaN(rate) ? double.NaN : values[rate]).ToArray();
    }

    private static (double Scale, List<(double Mode, double Deviation)> Posteriors) ShrinkWithNormalPrior(
        List<CountFit> fits, DispersionPrior dispersions, CountModelContrast contrast)
    {
        var (rows, comparisons, weights) = contrast.Design.ForNormalPrior(contrast);
        double[] variances = comparisons.Select(c => c.Count == 0
            ? double.PositiveInfinity
            : c.Average(comparison => NormalPriorVariance(fits, dispersions, comparison))).ToArray();
        double[] ridge = variances.Select(v => double.IsInfinity(v) ? CoefficientRidge : 1 / v).ToArray();
        double scale = Math.Sqrt(weights.Zip(variances, (w, v) => w == 0 ? 0 : w * w * v).Sum());
        var design = new CountDesign(rows, contrast.IsCoefficient ? 0 : CoefficientRidge);
        return (scale, fits.Select(fit =>
        {
            if (!fit.IsEstimable) return NoPosterior;
            if (fit.IsEmptied) return (0, 0);
            double[] coefficients = FitCoefficients(fit, fit.Dispersion, design, ridge);
            double[,] covariance = Covariance(fit, coefficients, design, ridge);
            double mode = contrast.ComparesEmptyLevels(fit.Counts) ? 0 : Dot(weights, coefficients);
            return (mode, Math.Sqrt(Dot(weights, Multiply(covariance, weights))));
        }).ToList());
    }

    // Variance of the normal distribution whose 95 % quantile of |x| is that of the estimates of a contrast (Love et al.,
    // "Empirical prior estimate"). A gene has the weight of the information in its log counts, 1/(1/mean + trend), which DESeq2 added after
    // the paper (manual page of nbinomWaldTest).
    private static double NormalPriorVariance(List<CountFit> fits, DispersionPrior dispersions, double[] contrast)
    {
        const double UpperQuantile = 0.05;
        double extreme = 10 * Math.Log(2); // larger estimates (a group without reads) are left out, as in the paper
        var genes = fits.Where(f => f.IsEstimable && !f.IsEmptied)
            .Select(f => (Size: Math.Abs(Dot(contrast, f.Coefficients)), Weight: 1 / (1 / f.BaseMean + dispersions.Trend(f.BaseMean))))
            .Where(g => g.Size < extreme).ToList();
        if (genes.Count == 0) return double.PositiveInfinity;
        double quantile = WeightedQuantile(genes, 1 - UpperQuantile);
        return Math.Pow(Math.Max(quantile, SmallestPriorScale) / StatisticsHelper.NormalQuantile(1 - UpperQuantile / 2), 2);
    }

    // Quantile of type 7 of a sample in which every value is repeated as often as its weight says; the weights are scaled to a sum
    // equal to the number of values.
    private static double WeightedQuantile(IEnumerable<(double Value, double Weight)> sample, double probability)
    {
        var sorted = sample.OrderBy(s => s.Value).ToList();
        double scale = sorted.Count / sorted.Sum(s => s.Weight);
        double ValueAt(double rank)
        {
            double cumulative = 0;
            foreach (var (value, weight) in sorted)
            {
                cumulative += scale * weight;
                if (cumulative >= rank) return value;
            }

            return sorted[^1].Value;
        }

        double position = 1 + (sorted.Count - 1) * probability, below = Math.Floor(position);
        return ValueAt(below) + (position - below) * (ValueAt(below + 1) - ValueAt(below));
    }

    private static (double Scale, List<(double Mode, double Deviation)> Posteriors) ShrinkWithCauchyPrior(
        List<CountFit> fits, CountDesign model, CountModelContrast contrast)
    {
        const double LargestScale = 1; // natural log scale
        const double OtherCoefficientsDeviation = 15;
        double scale = Math.Min(Math.Sqrt(EffectVariance(fits, contrast.WeightValues)), LargestScale);
        var (parametrization, index) = contrast.AsCoefficient();
        bool isOwn = ReferenceEquals(parametrization, contrast.Design);
        CountDesign design = isOwn ? model : new CountDesign(parametrization.Rows);
        double[] precisions = Enumerable.Repeat(1 / (OtherCoefficientsDeviation * OtherCoefficientsDeviation), design.CoefficientCount).ToArray();
        var prior = new CoefficientPrior(precisions, index, scale);
        return (scale, fits.Select(fit =>
        {
            if (!fit.IsEstimable) return NoPosterior;
            if (fit.IsEmptied) return (0, 0);

            // The posterior can have a mode near 0 and another near the likelihood's maximum: the higher one counts.
            double[] estimates = isOwn
                ? fit.Coefficients
                : design.LeastSquares(model.Rows.Select((_, j) => model.Predict(j, fit.Coefficients)).ToArray());
            double[] centred = (double[])estimates.Clone();
            centred[index] = 0;
            double[] mode = new[] { estimates, centred }
                .Select(start => MaximizePosterior(fit, fit.Dispersion, design, prior, start))
                .MinBy(b => NegativeLogPosterior(fit, fit.Dispersion, design, prior, b))!;
            double[,] information = PosteriorInformation(fit, design.Means(fit, mode), fit.Dispersion, design, prior.Curvature, mode);
            return (mode[index], Math.Sqrt(Inverse(information)[index, index]));
        }).ToList());
    }

    // Variance A of the true effects when the estimates are N(0, A + SE²): the root of the likelihood equation
    // Σ (β² − SE² − A)/(A + SE²)² = 0 (Zhu et al. 2019, "Adaptive prior scale", after Efron & Morris 1975).
    private static double EffectVariance(List<CountFit> fits, double[] contrast)
    {
        const double Smallest = SmallestPriorScale * SmallestPriorScale, Largest = 400;
        var estimates = fits.Where(f => f.IsEstimable && !f.IsEmptied)
            .Select(f => (Square: Math.Pow(Dot(contrast, f.Coefficients), 2), Variance: Dot(contrast, Multiply(f.Covariance, contrast))))
            .ToList();
        double Score(double a) => estimates.Sum(e => (e.Square - e.Variance - a) / Math.Pow(a + e.Variance, 2));

        if (Score(Smallest) <= 0) return Smallest;
        double low = Smallest, high = Largest;
        while (true)
        {
            double middle = low + (high - low) / 2;
            if (middle <= low || middle >= high) return middle;
            if (Score(middle) > 0) low = middle;
            else high = middle;
        }
    }
}
