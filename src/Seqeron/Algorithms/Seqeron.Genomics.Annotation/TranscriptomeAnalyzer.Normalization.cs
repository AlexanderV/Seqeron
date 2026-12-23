namespace Seqeron.Genomics.Annotation;

// Scaling factors that make read counts of different samples comparable: median of ratios (DESeq2) and TMM (edgeR). TMM is written
// from Robinson & Oshlack (2010), Genome Biology 11:R25; the rules the paper leaves open (reference sample, ranks of ties) were
// confirmed by comparison with the output of edgeR 4.0.16. No code of the GPL-licensed R package was used.
public static partial class TranscriptomeAnalyzer
{
    private const double DefaultLogRatioTrim = 0.3;
    private const double DefaultSumTrim = 0.05;

    /// <summary>
    /// Size factors by the median-of-ratios method (Anders &amp; Huber 2010; DESeq2): for every sample the median over genes of
    /// count / geometric mean of the gene, using the genes counted in every sample.
    /// </summary>
    /// <remarks>Divide the counts of a sample by its size factor. See <see cref="CalculateTmmFactors"/> for the alternative of
    /// edgeR.</remarks>
    /// <param name="samples">Raw counts, one list per sample, genes in the same order.</param>
    /// <exception cref="ArgumentException">Samples of different lengths, a negative or non-finite count, or no gene with
    /// reads in every sample.</exception>
    public static IReadOnlyList<double> CalculateSizeFactors(IReadOnlyList<IReadOnlyList<double>> samples)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0) return [];
        int geneCount = RequireCountMatrix(samples);

        var ratios = samples.Select(_ => new List<double>()).ToArray();
        for (int g = 0; g < geneCount; g++)
        {
            if (samples.Any(s => s[g] == 0)) continue;
            double logGeometricMean = samples.Average(s => Math.Log(s[g]));
            for (int j = 0; j < samples.Count; j++)
                ratios[j].Add(Math.Log(samples[j][g]) - logGeometricMean);
        }

        if (ratios[0].Count == 0)
            throw new ArgumentException("Every gene has a sample without reads, so no size factor can be computed.", nameof(samples));
        return ratios.Select(r => Math.Exp(StatisticsHelper.Median(r))).ToList();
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
        // The logarithm of the quotient, not the difference of logarithms: rounding would separate more tied genes.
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

    // As R mean(x, trim): ⌊n·trim⌋ ranks are left out at each end.
    private static bool[] WithinTrimmedRanks(double[] values, double trim)
    {
        double cut = Math.Floor(values.Length * trim);
        return Array.ConvertAll(StatisticsHelper.AverageRanks(values), rank => rank >= cut + 1 && rank <= values.Length - cut);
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
