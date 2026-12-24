namespace Seqeron.Genomics.Annotation;

// Scaling factors that make read counts of different samples comparable: median of ratios (DESeq2) and TMM (edgeR). TMM is written
// from Robinson & Oshlack (2010), Genome Biology 11:R25; the rules the paper leaves open (reference sample, ranks of ties) were
// confirmed by comparison with the output of edgeR 4.0.16. No code of the GPL-licensed R package was used.
public static partial class TranscriptomeAnalyzer
{
    private const double DefaultLogRatioTrim = 0.3;
    private const double DefaultSumTrim = 0.05;

    /// <summary>Genes and geometric means used by <see cref="CalculateSizeFactors"/>.</summary>
    public enum SizeFactorMethod
    {
        /// <summary>Median of ratios (Anders &amp; Huber 2010), over the genes counted in every sample.</summary>
        MedianOfRatios,

        /// <summary>For data in which few or no genes are counted in every sample (metagenomes, single cells); type <c>poscounts</c> of
        /// DESeq2. The mean of a gene is the n-th root of the product of its positive counts, n being the number of all samples, and
        /// the median of a sample is over the genes counted in it. The factors are scaled to the geometric mean 1.</summary>
        PositiveCounts,
    }

    /// <summary>
    /// Size factors by the median-of-ratios method (Anders &amp; Huber 2010; DESeq2): for every sample the median over genes of
    /// count / geometric mean of the gene, by default over the genes counted in every sample.
    /// </summary>
    /// <remarks>Divide the counts of a sample by its size factor. See <see cref="CalculateTmmFactors"/> for the alternative of
    /// edgeR.</remarks>
    /// <param name="samples">Raw counts, one list per sample, genes in the same order.</param>
    /// <param name="method">Treatment of the genes without reads in some samples.</param>
    /// <exception cref="ArgumentException">Samples of different lengths, a negative or non-finite count, no gene with reads in every
    /// sample, or for <see cref="SizeFactorMethod.PositiveCounts"/> a sample without reads.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Unknown method.</exception>
    public static IReadOnlyList<double> CalculateSizeFactors(
        IReadOnlyList<IReadOnlyList<double>> samples, SizeFactorMethod method = SizeFactorMethod.MedianOfRatios)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown method for size factors.");
        if (samples.Count == 0) return [];
        int geneCount = RequireCountMatrix(samples);

        bool allowZeros = method == SizeFactorMethod.PositiveCounts;
        var logRatios = samples.Select(_ => new List<double>()).ToArray();
        for (int g = 0; g < geneCount; g++)
        {
            if (!allowZeros && samples.Any(s => s[g] == 0)) continue;
            double logGeometricMean = samples.Average(s => s[g] == 0 ? 0 : Math.Log(s[g]));
            for (int j = 0; j < samples.Count; j++)
            {
                if (samples[j][g] > 0) logRatios[j].Add(Math.Log(samples[j][g]) - logGeometricMean);
            }
        }

        if (logRatios.Any(r => r.Count == 0))
        {
            throw new ArgumentException(
                allowZeros
                    ? "A sample without reads has no size factor."
                    : "Every gene has a sample without reads, so no size factor can be computed; use the method for positive counts.",
                nameof(samples));
        }

        double[] logFactors = logRatios.Select(StatisticsHelper.Median).ToArray();
        double centre = allowZeros ? logFactors.Average() : 0;
        return logFactors.Select(f => Math.Exp(f - centre)).ToList();
    }

    /// <summary>
    /// Factors <c>s</c> that make the counts of different samples comparable in a count model: the expected count of gene i in sample j
    /// is <c>s_ij·q_ij</c>, where the design describes <c>q</c>.
    /// </summary>
    public sealed class CountNormalization
    {
        private readonly Func<IReadOnlyList<IReadOnlyList<double>>, IReadOnlyList<double[]>> _factors;

        private CountNormalization(Func<IReadOnlyList<IReadOnlyList<double>>, IReadOnlyList<double[]>> factors) => _factors = factors;

        /// <summary>Size factors estimated from the genes counted in every sample.</summary>
        public static CountNormalization MedianOfRatios { get; } = Estimated(SizeFactorMethod.MedianOfRatios);

        /// <summary>Size factors for data in which few or no genes are counted in every sample, see
        /// <see cref="SizeFactorMethod.PositiveCounts"/>.</summary>
        public static CountNormalization PositiveCounts { get; } = Estimated(SizeFactorMethod.PositiveCounts);

        /// <summary>Known size factors, for example from spike-ins, or library sizes times <see cref="CalculateTmmFactors"/> divided by
        /// their geometric mean. They are used as they are; the mean of the normalised counts has the scale of the reads only when their
        /// geometric mean is near 1.</summary>
        /// <param name="sizeFactors">One positive factor per sample.</param>
        /// <exception cref="ArgumentException">A factor is not positive and finite.</exception>
        public static CountNormalization FromSizeFactors(IReadOnlyList<double> sizeFactors)
        {
            ArgumentNullException.ThrowIfNull(sizeFactors);
            double[] factors = PositiveFactors(sizeFactors, nameof(sizeFactors));
            return new CountNormalization(genes => genes.Select(_ => factors).ToList());
        }

        /// <summary>Factors for every gene and sample, for biases that differ between genes (GC content, transcript length;
        /// <c>normalizationFactors</c> of DESeq2). They replace the size factors, so they must include the sequencing depth, and the
        /// geometric mean of the factors of a gene should be near 1.</summary>
        /// <param name="factors">One list per gene in the order of the genes, with a positive factor per sample.</param>
        /// <exception cref="ArgumentException">A factor is not positive and finite.</exception>
        public static CountNormalization FromGeneFactors(IReadOnlyList<IReadOnlyList<double>> factors)
        {
            ArgumentNullException.ThrowIfNull(factors);
            var rows = factors.Select(row => PositiveFactors(row ?? [], nameof(factors))).ToList();
            return new CountNormalization(_ => rows);
        }

        /// <summary>The factors of every gene.</summary>
        internal IReadOnlyList<double[]> FactorsOf(IReadOnlyList<IReadOnlyList<double>> genes, int sampleCount)
        {
            var factors = _factors(genes);
            if (factors.Count != genes.Count || factors.Any(row => row.Length != sampleCount))
                throw new ArgumentException("The normalisation needs a factor for every sample, or for every gene and sample.");
            return factors;
        }

        private static CountNormalization Estimated(SizeFactorMethod method) => new(genes =>
        {
            if (genes.Count == 0) return [];
            var samples = Enumerable.Range(0, genes[0].Count)
                .Select(j => (IReadOnlyList<double>)genes.Select(g => g[j]).ToArray()).ToList();
            double[] factors = CalculateSizeFactors(samples, method).ToArray();
            return genes.Select(_ => factors).ToList();
        });

        private static double[] PositiveFactors(IReadOnlyList<double> factors, string parameterName)
        {
            return factors.All(f => f > 0 && double.IsFinite(f))
                ? factors.ToArray()
                : throw new ArgumentException("Normalisation factors must be positive and finite.", parameterName);
        }
    }

    /// <summary>
    /// Normalisation factors by the trimmed mean of M-values (TMM; Robinson &amp; Oshlack 2010; edgeR <c>calcNormFactors</c>). They
    /// correct the library sizes for differences in RNA composition: the effective library size of a sample is its number of
    /// reads times its factor.
    /// </summary>
    /// <param name="samples">Raw counts, one list per sample, genes in the same order.</param>
    /// <param name="referenceSample">Index of the sample the others are compared with. By default the one whose upper quartile
    /// of counts per read is closest to the mean of all samples or, when this quartile is 0 in most samples, the one with
    /// the largest sum of square roots of its counts.</param>
    /// <param name="logRatioTrim">Fraction of the genes left out at each end of the log ratios M.</param>
    /// <param name="sumTrim">Fraction of the genes left out at each end of the mean log expression A.</param>
    /// <returns>One factor per sample; their product is 1.</returns>
    /// <remarks>
    /// With counts Y and library sizes N, for the genes with reads in the sample k and the reference r:
    /// M = log2((Y_k/N_k)/(Y_r/N_r)), A = ½·log2((Y_k/N_k)·(Y_r/N_r)) and log2(factor) = Σ wM / Σ w over the genes that are
    /// trimmed by neither M nor A, with 1/w = (N_k − Y_k)/(N_k·Y_k) + (N_r − Y_r)/(N_r·Y_r). Unlike the size factors of
    /// <see cref="CalculateSizeFactors"/> the result does not contain the sequencing depth. A sample that has no such gene in
    /// common with the reference is not corrected.
    /// </remarks>
    /// <exception cref="ArgumentException">Samples of different lengths, a negative or non-finite count, or a sample without
    /// reads.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The reference is not a sample, or a trimmed fraction is outside
    /// [0, 0.5).</exception>
    public static IReadOnlyList<double> CalculateTmmFactors(
        IReadOnlyList<IReadOnlyList<double>> samples,
        int? referenceSample = null,
        double logRatioTrim = DefaultLogRatioTrim,
        double sumTrim = DefaultSumTrim)
    {
        ArgumentNullException.ThrowIfNull(samples);
        RequireTrim(logRatioTrim, nameof(logRatioTrim));
        RequireTrim(sumTrim, nameof(sumTrim));
        if (referenceSample is { } index && (index < 0 || index >= samples.Count))
            throw new ArgumentOutOfRangeException(nameof(referenceSample), index, "The reference must be the index of a sample.");
        if (samples.Count == 0) return [];
        RequireCountMatrix(samples);
        double[] librarySizes = samples.Select(s => s.Sum()).ToArray();
        if (librarySizes.Contains(0))
            throw new ArgumentException("A sample without reads cannot be normalised.", nameof(samples));

        int reference = referenceSample ?? ChooseTmmReference(samples, librarySizes);
        double[] logFactors = samples.Select((sample, k) => TrimmedMeanOfLogRatios(
            sample, librarySizes[k], samples[reference], librarySizes[reference], logRatioTrim, sumTrim)).ToArray();
        double centre = logFactors.Average();
        return logFactors.Select(f => Math.Pow(2, f - centre)).ToList();
    }

    private static int ChooseTmmReference(IReadOnlyList<IReadOnlyList<double>> samples, double[] librarySizes)
    {
        const double UpperQuartile = 0.75;
        int[] expressed = Enumerable.Range(0, samples[0].Count).Where(g => samples.Any(s => s[g] > 0)).ToArray();
        double[] quartiles = samples.Select((s, k) =>
            StatisticsHelper.SampleQuantileType7(expressed.Select(g => s[g]).ToArray(), UpperQuartile) / librarySizes[k]).ToArray();
        int[] indices = Enumerable.Range(0, samples.Count).ToArray();
        if (StatisticsHelper.Median(quartiles) == 0)
            return indices.MaxBy(k => samples[k].Sum(Math.Sqrt));

        double mean = quartiles.Average();
        return indices.MinBy(k => Math.Abs(quartiles[k] - mean));
    }

    private static double TrimmedMeanOfLogRatios(
        IReadOnlyList<double> sample, double sampleSize, IReadOnlyList<double> reference, double referenceSize,
        double logRatioTrim, double sumTrim)
    {
        int[] shared = Enumerable.Range(0, sample.Count).Where(g => sample[g] > 0 && reference[g] > 0).ToArray();
        (double Sample, double Reference)[] rates =
            Array.ConvertAll(shared, g => (sample[g] / sampleSize, reference[g] / referenceSize));
        double[] logRatios = Array.ConvertAll(rates, r => Math.Log2(r.Sample / r.Reference));
        bool[] ratioKept = WithinTrimmedRanks(logRatios, logRatioTrim);
        bool[] sumKept = WithinTrimmedRanks(
            Array.ConvertAll(rates, r => (Math.Log2(r.Sample) + Math.Log2(r.Reference)) / 2), sumTrim);

        double weighted = 0, weights = 0;
        for (int i = 0; i < shared.Length; i++)
        {
            if (!ratioKept[i] || !sumKept[i]) continue;
            double x = sample[shared[i]], y = reference[shared[i]];
            double weight = 1 / ((sampleSize - x) / sampleSize / x + (referenceSize - y) / referenceSize / y);
            weighted += weight * logRatios[i];
            weights += weight;
        }

        // Undefined without a gene in common, or when both samples consist of one gene.
        double mean = weighted / weights;
        return double.IsFinite(mean) ? mean : 0;
    }

    // As R mean(x, trim): ⌊n·trim⌋ ranks are left out at each end. Genes with the same expression ratio must be tied: when rounding
    // splits them into two groups, the average ranks of both can lie outside the limits, and no gene is left.
    private static bool[] WithinTrimmedRanks(double[] values, double trim)
    {
        const double RoundingError = 1e-12;
        double cut = Math.Floor(values.Length * trim);
        double[] tied = new double[values.Length];
        double previous = double.NaN, representative = double.NaN;
        foreach (int i in Enumerable.Range(0, values.Length).OrderBy(i => values[i]))
        {
            if (!(values[i] - previous <= RoundingError))
                representative = values[i];
            tied[i] = representative;
            previous = values[i];
        }

        return Array.ConvertAll(StatisticsHelper.AverageRanks(tied), rank => rank >= cut + 1 && rank <= values.Length - cut);
    }

    private static int RequireCountMatrix(IReadOnlyList<IReadOnlyList<double>> samples)
    {
        int geneCount = samples[0].Count;
        if (samples.Any(s => s.Count != geneCount))
            throw new ArgumentException("All samples must have the same number of genes.", nameof(samples));
        foreach (double count in samples.SelectMany(s => s))
            RequireNonNegativeFinite(count, nameof(samples));
        return geneCount;
    }

    private static void RequireTrim(double fraction, string parameterName)
    {
        if (!(fraction >= 0 && fraction < 0.5))
            throw new ArgumentOutOfRangeException(parameterName, fraction, "The trimmed fraction must be in [0, 0.5).");
    }
}
