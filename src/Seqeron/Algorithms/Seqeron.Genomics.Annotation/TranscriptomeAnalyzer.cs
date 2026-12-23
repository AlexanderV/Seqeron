namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Provides algorithms for transcriptome analysis including expression quantification and differential expression.
/// </summary>
public static partial class TranscriptomeAnalyzer
{
    #region Records and Types

    /// <summary>
    /// Represents gene expression data.
    /// </summary>
    public readonly record struct GeneExpression(
        string GeneId,
        double RawCount,
        double TPM,
        double FPKM,
        int Length);

    /// <summary>
    /// Represents differential expression result.
    /// </summary>
    public readonly record struct DifferentialExpression(
        string GeneId,
        double Log2FoldChange,
        double PValue,
        double AdjustedPValue,
        bool IsSignificant,
        string Regulation);

    /// <summary>
    /// Represents a gene set enrichment result.
    /// </summary>
    public readonly record struct EnrichmentResult(
        string PathwayId,
        string PathwayName,
        int GenesInPathway,
        int OverlappingGenes,
        double EnrichmentScore,
        double PValue,
        IReadOnlyList<string> Genes)
    {
        /// <summary>Benjamini-Hochberg adjusted <see cref="PValue"/> over the gene sets reported together.</summary>
        public double AdjustedPValue { get; init; } = PValue;
    }

    /// <summary>
    /// Represents alternative splicing event.
    /// </summary>
    public readonly record struct SplicingEvent(
        string GeneId,
        string EventType,
        int Start,
        int End,
        double InclusionLevel,
        double DeltaPSI);

    /// <summary>
    /// Represents transcript isoform.
    /// </summary>
    public readonly record struct TranscriptIsoform(
        string TranscriptId,
        string GeneId,
        int Length,
        int ExonCount,
        double Expression,
        bool IsProteinCoding,
        IReadOnlyList<(int Start, int End)> Exons);

    /// <summary>
    /// Represents co-expression cluster.
    /// </summary>
    public readonly record struct CoExpressionCluster(
        int ClusterId,
        IReadOnlyList<string> Genes,
        double MeanCorrelation,
        string RepresentativeGene,
        IReadOnlyList<string> EnrichedFunctions);

    /// <summary>
    /// Types of alternative splicing events.
    /// </summary>
    public enum SplicingEventType
    {
        SkippedExon,
        RetainedIntron,
        AlternativeFivePrimeSS,
        AlternativeThreePrimeSS,
        MutuallyExclusiveExons
    }

    #endregion

    #region Expression Quantification

    // TPM per-million scaling factor: TPM_i = (X_i/l_i)/Σ(X_j/l_j) * 10^6.
    // Source: Zhao, Ye & Stanton (2020) RNA 26(8); Wagner, Kin & Lynch (2012) Theory Biosci 131(4):281-285.
    private const double TpmScalingFactor = 1_000_000.0;

    // FPKM scaling: combines the per-kilobase (10^3) and per-million-reads (10^6) factors.
    // FPKM_i = X_i * 10^9 / (l_i * N). Source: Zhao, Ye & Stanton (2020); Pimentel (2014).
    private const double FpkmScalingFactor = 1_000_000_000.0;

    // An effective length below one position means that the transcript cannot produce a fragment.
    // Source: RSEM manual page (rsem-calculate-expression, 'effective_length').
    private const double MinEffectiveLength = 1.0;

    // Observed values needed before a sample with gaps defines a quantile function (limma refuses fewer).
    private const int MinObservedValuesWithGaps = 2;

    /// <summary>
    /// Value given to equal values of one sample by <see cref="QuantileNormalize"/>.
    /// The two rules differ only for three or more tied values (or two when values are missing).
    /// </summary>
    public enum QuantileTieMethod
    {
        /// <summary>
        /// Mean of the reference quantiles of the tied ranks. This is the rule stated by Wikipedia
        /// ("Quantile normalization") and used by the Python package <c>qnorm</c>.
        /// </summary>
        MeanOfQuantiles,

        /// <summary>
        /// Reference quantile at the mean of the tied ranks. This is what the R packages
        /// <c>preprocessCore</c> (Bolstad) and <c>limma</c> (<c>ties=TRUE</c>) compute.
        /// </summary>
        QuantileAtMeanRank
    }

    /// <summary>
    /// Calculates TPM (Transcripts Per Million) and FPKM from raw counts and annotated lengths.
    /// </summary>
    /// <param name="geneCounts">Gene id, read/fragment count (finite, ≥ 0) and transcript length in bases.</param>
    /// <param name="totalMappedReads">
    /// N of the FPKM formula. When omitted, the sum of all counts is used. It does not affect TPM.
    /// </param>
    /// <remarks>
    /// TPM_i = (X_i / l_i) / Σ_j(X_j / l_j) × 10^6, so TPM values within a sample sum to 10^6.
    /// A gene with a non-positive length has no defined rate: its TPM and FPKM are 0 and it does not enter
    /// the sum. When no gene has a positive rate, every TPM and FPKM is 0.
    /// The annotated length is used as is; to correct for the fragment length use the overload that takes
    /// effective lengths, together with <see cref="CalculateEffectiveLength"/>.
    /// Source: Zhao, Ye &amp; Stanton (2020) RNA; Wagner, Kin &amp; Lynch (2012) Theory in Biosciences.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">A count or the read total is negative, NaN or infinite.</exception>
    public static IEnumerable<GeneExpression> CalculateTPM(
        IEnumerable<(string GeneId, double RawCount, int Length)> geneCounts,
        double? totalMappedReads = null)
    {
        ArgumentNullException.ThrowIfNull(geneCounts);
        return CalculateTPM(
            geneCounts.Select(g => (g.GeneId, g.RawCount, g.Length, EffectiveLength: (double)g.Length)),
            totalMappedReads);
    }

    /// <summary>
    /// Calculates TPM and FPKM from raw counts and effective transcript lengths.
    /// </summary>
    /// <param name="geneCounts">
    /// Gene id, count, annotated length (reported back only) and effective length (used in both formulas),
    /// for example from <see cref="CalculateEffectiveLength"/> or from a quantification tool.
    /// </param>
    /// <param name="totalMappedReads">N of the FPKM formula; the sum of all counts when omitted.</param>
    /// <remarks>
    /// Same formulas as the annotated-length overload with l_i replaced by the effective length. A gene whose
    /// effective length is ≤ 0 gets TPM = FPKM = 0 and does not enter the sum (RSEM manual page).
    /// Source: Pachter (2011) arXiv:1104.3889 eq. 13; Pimentel (2014) "What the FPKM?".
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A count or the read total is negative, NaN or infinite, or an effective length is NaN or infinite.
    /// </exception>
    public static IEnumerable<GeneExpression> CalculateTPM(
        IEnumerable<(string GeneId, double RawCount, int Length, double EffectiveLength)> geneCounts,
        double? totalMappedReads = null)
    {
        ArgumentNullException.ThrowIfNull(geneCounts);
        if (totalMappedReads is { } total)
            RequireNonNegativeFinite(total, nameof(totalMappedReads));

        var genes = geneCounts.ToList();
        foreach (var gene in genes)
        {
            RequireNonNegativeFinite(gene.RawCount, nameof(geneCounts));
            RequireFinite(gene.EffectiveLength, nameof(geneCounts));
        }

        // Count per base (X_i / l_i); undefined, and therefore left out, without a positive length.
        var rates = genes.Select(g => g.EffectiveLength > 0 ? g.RawCount / g.EffectiveLength : 0.0).ToArray();
        double sumRates = rates.Sum();
        double n = totalMappedReads ?? genes.Sum(g => g.RawCount);

        return genes
            .Select((g, i) => new GeneExpression(
                g.GeneId,
                g.RawCount,
                // All rates zero: TPM is 0/0 (undefined); emit 0.
                TPM: sumRates > 0 ? rates[i] / sumRates * TpmScalingFactor : 0,
                FPKM: CalculateFPKM(g.RawCount, g.EffectiveLength, n),
                g.Length))
            .ToList();
    }

    /// <summary>
    /// Effective length of a transcript: the mean number of positions at which a fragment can start,
    /// l − μ + 1, or 0 when that is below 1.
    /// </summary>
    /// <param name="length">Transcript length in bases.</param>
    /// <param name="meanFragmentLength">Mean fragment length μ of the library (finite, ≥ 1).</param>
    /// <remarks>
    /// Source: RSEM manual page (definition and the "less than 1 is set to 0" rule); Pimentel (2014).
    /// Sequence and positional bias are not modelled; pass bias-corrected effective lengths of a
    /// quantification tool to <c>CalculateTPM</c> directly if they are available.
    /// </remarks>
    public static double CalculateEffectiveLength(int length, double meanFragmentLength)
    {
        if (!double.IsFinite(meanFragmentLength) || meanFragmentLength < 1)
            throw new ArgumentOutOfRangeException(nameof(meanFragmentLength), meanFragmentLength,
                "The mean fragment length must be finite and at least 1.");

        double effectiveLength = length - meanFragmentLength + 1;
        return effectiveLength < MinEffectiveLength ? 0 : effectiveLength;
    }

    /// <summary>
    /// Calculates FPKM (Fragments Per Kilobase of transcript per Million mapped reads) for a single gene.
    /// </summary>
    /// <param name="rawCount">Number of reads/fragments mapped to the transcript (X_i); finite, ≥ 0.</param>
    /// <param name="length">Transcript length in bases (l_i).</param>
    /// <param name="totalReads">Total mapped reads/fragments in the sample (N).</param>
    /// <returns>FPKM_i = X_i × 10^9 / (l_i × N); 0 when length or totalReads is non-positive.</returns>
    /// <remarks>Source: Zhao, Ye &amp; Stanton (2020) RNA; Mortazavi et al. (2008) Nat Methods; Pimentel (2014).</remarks>
    /// <exception cref="ArgumentOutOfRangeException">The count is negative, NaN or infinite, or N is NaN or infinite.</exception>
    public static double CalculateFPKM(double rawCount, int length, double totalReads) =>
        CalculateFPKM(rawCount, (double)length, totalReads);

    /// <summary>
    /// Calculates FPKM for a single gene from its effective length (see <see cref="CalculateEffectiveLength"/>).
    /// </summary>
    /// <inheritdoc cref="CalculateFPKM(double, int, double)"/>
    /// <param name="rawCount">Number of reads/fragments mapped to the transcript (X_i); finite, ≥ 0.</param>
    /// <param name="effectiveLength">Effective transcript length.</param>
    /// <param name="totalReads">Total mapped reads/fragments in the sample (N).</param>
    public static double CalculateFPKM(double rawCount, double effectiveLength, double totalReads)
    {
        RequireNonNegativeFinite(rawCount, nameof(rawCount));
        RequireFinite(effectiveLength, nameof(effectiveLength));
        RequireFinite(totalReads, nameof(totalReads));

        // Without a positive length and read total FPKM is undefined → 0.
        if (effectiveLength <= 0 || totalReads <= 0)
            return 0;

        return (rawCount * FpkmScalingFactor) / (effectiveLength * totalReads);
    }

    private static void RequireNonNegativeFinite(double value, string parameterName)
    {
        if (!double.IsFinite(value) || value < 0)
            throw new ArgumentOutOfRangeException(parameterName, value, "Counts must be finite and non-negative.");
    }

    private static void RequireFinite(double value, string parameterName)
    {
        if (!double.IsFinite(value))
            throw new ArgumentOutOfRangeException(parameterName, value, "The value must be finite.");
    }

    /// <summary>
    /// Normalizes expression values across samples using quantile normalization (Bolstad et al. 2003).
    /// </summary>
    /// <param name="samples">One value vector per sample; all must have the same length. NaN marks a missing value.</param>
    /// <param name="tieMethod">Value given to equal values of one sample.</param>
    /// <returns>One vector per sample with the original positions kept. Missing values stay NaN.</returns>
    /// <remarks>
    /// Each sample is sorted; the mean across samples at each rank gives the reference quantiles, which are
    /// placed back at the positions of the values they replace.
    /// A sample with missing values is treated as missing at random: its n observed values are spread evenly
    /// over the N ranks by linear interpolation, both when the reference is built and when it is read back.
    /// This gives the same numbers as R <c>limma::normalizeQuantiles</c> and
    /// <c>preprocessCore::normalize.quantiles</c> (with <see cref="QuantileTieMethod.QuantileAtMeanRank"/>).
    /// Sources: Bolstad, Irizarry, Åstrand &amp; Speed (2003); Wikipedia "Quantile normalization" (tie rule);
    /// limma and preprocessCore reference manuals (missing values).
    /// </remarks>
    /// <exception cref="ArgumentException">
    /// The samples differ in length, or a sample with missing values has fewer than two observed values.
    /// </exception>
    public static IEnumerable<IReadOnlyList<double>> QuantileNormalize(
        IEnumerable<IEnumerable<double>> samples,
        QuantileTieMethod tieMethod = QuantileTieMethod.MeanOfQuantiles)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (!Enum.IsDefined(tieMethod))
            throw new ArgumentOutOfRangeException(nameof(tieMethod), tieMethod, "Unknown tie method.");

        var values = samples.Select(s => s.ToArray()).ToList();
        if (values.Count == 0 || values.All(v => v.Length == 0))
            return Enumerable.Empty<IReadOnlyList<double>>();

        int geneCount = values[0].Length;
        if (values.Any(v => v.Length != geneCount))
            throw new ArgumentException("All samples must have the same length.", nameof(samples));

        // A single sample is its own reference (limma returns it unchanged as well).
        if (values.Count == 1)
            return new IReadOnlyList<double>[] { values[0] };

        // Observed positions of each sample in ascending order of their value.
        var orders = values.Select(ObservedPositionsByValue).ToList();
        if (orders.Any(o => o.Length < geneCount && o.Length < MinObservedValuesWithGaps))
            throw new ArgumentException(
                $"A sample with missing values needs at least {MinObservedValuesWithGaps} observed values.",
                nameof(samples));

        var reference = new double[geneCount];
        for (int s = 0; s < values.Count; s++)
        {
            var sorted = Array.ConvertAll(orders[s], position => values[s][position]);
            for (int rank = 0; rank < geneCount; rank++)
                reference[rank] += InterpolateAt(sorted, RescaleRank(rank, geneCount, sorted.Length));
        }
        for (int rank = 0; rank < geneCount; rank++)
            reference[rank] /= values.Count;

        return values
            .Select((v, s) => (IReadOnlyList<double>)AssignReferenceQuantiles(v, orders[s], reference, tieMethod))
            .ToList();
    }

    private static int[] ObservedPositionsByValue(double[] sample) =>
        Enumerable.Range(0, sample.Length)
            .Where(position => !double.IsNaN(sample[position]))
            .OrderBy(position => sample[position])
            .ToArray();

    private static double[] AssignReferenceQuantiles(
        double[] sample, int[] order, double[] reference, QuantileTieMethod tieMethod)
    {
        double QuantileAtRank(double rank) =>
            InterpolateAt(reference, RescaleRank(rank, order.Length, reference.Length));

        var normalized = new double[sample.Length];
        Array.Fill(normalized, double.NaN);

        int first = 0;
        while (first < order.Length)
        {
            int last = first;
            while (last + 1 < order.Length && sample[order[last + 1]] == sample[order[first]])
                last++;

            double quantile;
            if (tieMethod == QuantileTieMethod.QuantileAtMeanRank)
            {
                quantile = QuantileAtRank((first + last) / 2.0);
            }
            else
            {
                double sum = 0;
                for (int rank = first; rank <= last; rank++)
                    sum += QuantileAtRank(rank);
                quantile = sum / (last - first + 1);
            }

            for (int rank = first; rank <= last; rank++)
                normalized[order[rank]] = quantile;

            first = last + 1;
        }

        return normalized;
    }

    /// <summary>Maps a 0-based rank among <paramref name="fromCount"/> values onto the ranks of <paramref name="toCount"/> values.</summary>
    private static double RescaleRank(double rank, int fromCount, int toCount) =>
        fromCount == toCount ? rank : rank * (toCount - 1) / (fromCount - 1);

    /// <summary>Linear interpolation of <paramref name="values"/> at a fractional index.</summary>
    private static double InterpolateAt(double[] values, double index)
    {
        int lower = (int)index;
        double fraction = index - lower;
        return fraction == 0
            ? values[lower]
            : (1 - fraction) * values[lower] + fraction * values[lower + 1];
    }

    /// <summary>
    /// Returns log2(value + pseudocount) for each value.
    /// </summary>
    /// <remarks>
    /// As in IEEE arithmetic (and R/numpy), a sum of 0 gives −∞ and a negative sum gives NaN.
    /// </remarks>
    public static IEnumerable<double> Log2Transform(
        IEnumerable<double> values,
        double pseudocount = 1.0)
    {
        ArgumentNullException.ThrowIfNull(values);
        return values.Select(value => Math.Log2(value + pseudocount));
    }

    #endregion

    #region Differential Expression Analysis

    // Pseudocounts added to both group means before the log2 ratio, so that a zero mean keeps it defined.
    private const double FoldChangePseudocount = 1.0;
    private const double AnalysisPseudocount = 0.01;

    // Fewer replicates give no unbiased variance (Welch 1947).
    private const int MinReplicatesForTTest = 2;

    /// <summary>
    /// Two-group differential expression as <see cref="FindDifferentiallyExpressed"/> (Welch t-test, Benjamini-Hochberg), with
    /// the genes sorted by p-value, genes without values in one group left out, and a pseudocount of 0.01 in the fold change.
    /// </summary>
    /// <param name="expressionData">Per-gene replicate values (normalised, linear scale) of the two groups.</param>
    /// <param name="foldChangeThreshold">Minimum |log2 fold change| of a significant gene.</param>
    /// <param name="pValueThreshold">A significant gene has an adjusted p-value below this.</param>
    /// <exception cref="ArgumentException">An expression value is negative or not finite.</exception>
    public static IEnumerable<DifferentialExpression> AnalyzeDifferentialExpression(
        IEnumerable<(string GeneId, IReadOnlyList<double> Group1, IReadOnlyList<double> Group2)> expressionData,
        double foldChangeThreshold = 1.0,
        double pValueThreshold = 0.05)
    {
        ArgumentNullException.ThrowIfNull(expressionData);
        var tests = expressionData
            .Where(g => g.Group1.Count > 0 && g.Group2.Count > 0)
            .Select(g => (g.GeneId, Log2FoldChange(g.Group1, g.Group2, AnalysisPseudocount), WelchPValue(g.Group1, g.Group2)))
            .ToList();
        return SummarizeTests(tests, pValueThreshold, foldChangeThreshold).OrderBy(r => r.PValue).ToList();
    }

    /// <summary>
    /// Calculates the log2 fold change between two expression conditions as
    /// log2((mean(expression2) + c) / (mean(expression1) + c)), where c is a pseudocount of 1.
    /// </summary>
    /// <param name="expression1">Replicate expression values for condition 1 (reference / control), linear scale.</param>
    /// <param name="expression2">Replicate expression values for condition 2 (treatment); the numerator.</param>
    /// <returns>
    /// log2 fold change; positive means higher expression in condition 2 (treatment), negative means lower.
    /// Returns 0 when either condition has no replicates.
    /// </returns>
    /// <remarks>
    /// Fold change is the log2 ratio of mean expression between treatment and control.
    /// Source: Love, Huber &amp; Anders (2014) DESeq2 (log2 fold change between treatment and control);
    /// Science Park RNA-seq differential-expression lesson (log2(condition A / condition B), positive = up in numerator).
    /// For log2 data the fold change is the difference of the means: see <see cref="FindDifferentiallyExpressedModerated"/>.
    /// </remarks>
    /// <exception cref="ArgumentException">An expression value is negative or not finite.</exception>
    public static double CalculateFoldChange(
        IReadOnlyList<double> expression1,
        IReadOnlyList<double> expression2) =>
        expression1 is null || expression2 is null || expression1.Count == 0 || expression2.Count == 0
            ? 0
            : Log2FoldChange(expression1, expression2, FoldChangePseudocount);

    /// <summary>
    /// Identifies differentially expressed genes between two conditions using the log2 fold change,
    /// a Welch (unequal-variance) two-sample t-test, and Benjamini-Hochberg FDR adjustment.
    /// </summary>
    /// <param name="genes">Per-gene replicate expression values (normalised, linear scale) of condition 1 (control) and 2 (treatment).</param>
    /// <param name="alpha">Adjusted-p-value significance threshold (FDR); a gene is significant only when its adjusted p-value is strictly below this.</param>
    /// <param name="log2FoldChangeThreshold">Minimum absolute log2 fold change required for significance.</param>
    /// <returns>
    /// One <see cref="DifferentialExpression"/> per gene. A gene is flagged significant only when BOTH
    /// |log2 fold change| ≥ <paramref name="log2FoldChangeThreshold"/> AND adjusted p-value &lt; <paramref name="alpha"/>.
    /// </returns>
    /// <remarks>
    /// The p-value is that of R <c>t.test(x, y)</c> (Welch 1947; <see cref="StatisticsHelper.WelchTTestPValue"/>), adjusted as
    /// R <c>p.adjust(p, "BH")</c> (Benjamini &amp; Hochberg 1995). A gene with fewer than two replicates in a group cannot be
    /// tested and gets p = 1; without any variance p is 1 for equal and 0 for different means.
    /// With few replicates <see cref="FindDifferentiallyExpressedModerated"/> has more power; for raw read counts use
    /// <see cref="FindDifferentiallyExpressedFromCounts"/>.
    /// </remarks>
    /// <exception cref="ArgumentException">An expression value is negative or not finite.</exception>
    public static IEnumerable<DifferentialExpression> FindDifferentiallyExpressed(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0)
    {
        if (genes is null) return [];
        var tests = genes
            .Select(g => (g.GeneId, CalculateFoldChange(g.Condition1, g.Condition2), WelchPValue(g.Condition1, g.Condition2)))
            .ToList();
        return SummarizeTests(tests, alpha, log2FoldChangeThreshold);
    }

    /// <summary>
    /// Differential expression of two groups with the moderated t-test (Smyth 2004; limma <c>lmFit</c> + <c>eBayes</c>): the
    /// variance of every gene is shrunk towards a common value estimated from all genes, which adds degrees of freedom when
    /// there are few replicates.
    /// </summary>
    /// <param name="genes">Per-gene replicate values on the log2 scale (for example from <see cref="Log2Transform"/>).</param>
    /// <param name="alpha">A significant gene has a Benjamini-Hochberg adjusted p-value below this.</param>
    /// <param name="log2FoldChangeThreshold">Minimum |log2 fold change| of a significant gene.</param>
    /// <returns>One result per gene in input order; the log2 fold change is mean(condition 2) − mean(condition 1).</returns>
    /// <remarks>
    /// Smyth (2004), Stat Appl Genet Mol Biol 3:3, sections 3 and 6.2: with the pooled variance s² on d degrees of freedom,
    /// e = ln s² − ψ(d/2) + ln(d/2), ψ′(d₀/2) = var(e) − mean ψ′(d/2), s₀² = exp(ē + ψ(d₀/2) − ln(d₀/2)), posterior variance
    /// s̃² = (d₀s₀² + ds²)/(d₀ + d), t̃ on d₀ + d degrees of freedom (at most the sum of all d, as limma). No mean-variance
    /// trend is fitted. When var(e) does not exceed mean ψ′(d/2), d₀ is infinite and s̃² is the pooled variance of all genes.
    /// Variances below 10⁻⁵ of the median, among them zeros, are raised to that value when d₀ and s₀² are
    /// estimated, as limma does.
    /// </remarks>
    /// <exception cref="ArgumentException">A value is not finite, a gene lacks values in a group, or no gene has a
    /// replicate.</exception>
    public static IReadOnlyList<DifferentialExpression> FindDifferentiallyExpressedModerated(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0)
    {
        ArgumentNullException.ThrowIfNull(genes);
        var fits = genes.Select(g => FitTwoGroups(g.GeneId, g.Condition1, g.Condition2)).ToList();
        if (fits.Count == 0) return [];

        var (priorDf, priorVariance) = EstimateVariancePrior(
            fits.Where(f => f.Df > 0).Select(f => (f.Variance, f.Df)).ToList());
        double pooledDf = fits.Sum(f => (double)f.Df);

        var tests = fits.Select(f =>
        {
            double variance = double.IsPositiveInfinity(priorDf)
                ? priorVariance
                : (priorDf * priorVariance + f.Df * f.Variance) / (priorDf + f.Df);
            double t = f.Log2FoldChange / Math.Sqrt(variance * f.UnscaledVariance);
            double df = Math.Min(priorDf + f.Df, pooledDf);
            // Without any variance t is 0/0 or ±∞: the same limits as in the Welch test.
            double p = double.IsNaN(t) ? 1.0 : 2 * StatisticsHelper.StudentTCdf(-Math.Abs(t), df);
            return (f.GeneId, f.Log2FoldChange, p);
        }).ToList();
        return SummarizeTests(tests, alpha, log2FoldChangeThreshold);
    }

    private static List<DifferentialExpression> SummarizeTests(
        List<(string GeneId, double Log2FoldChange, double PValue)> tests, double alpha, double log2FoldChangeThreshold)
    {
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(tests.Select(t => t.PValue).ToList());
        return tests.Select((t, i) => new DifferentialExpression(
            GeneId: t.GeneId,
            Log2FoldChange: t.Log2FoldChange,
            PValue: t.PValue,
            AdjustedPValue: adjusted[i],
            IsSignificant: Math.Abs(t.Log2FoldChange) >= log2FoldChangeThreshold && adjusted[i] < alpha,
            Regulation: RegulationOf(t.Log2FoldChange))).ToList();
    }

    private static string RegulationOf(double log2FoldChange) =>
        log2FoldChange switch { > 0 => "Upregulated", < 0 => "Downregulated", _ => "Unchanged" };

    private static double Log2FoldChange(IReadOnlyList<double> reference, IReadOnlyList<double> treatment, double pseudocount) =>
        Math.Log2((MeanExpression(treatment) + pseudocount) / (MeanExpression(reference) + pseudocount));

    private static double MeanExpression(IReadOnlyList<double> values)
    {
        foreach (double value in values)
        {
            if (!(value >= 0) || double.IsInfinity(value))
                throw new ArgumentException($"Expression values must be non-negative and finite (linear scale); got {value}.", nameof(values));
        }

        return values.Average();
    }

    private static double WelchPValue(IReadOnlyList<double> group1, IReadOnlyList<double> group2)
    {
        if (group1 is null || group2 is null || group1.Count < MinReplicatesForTTest || group2.Count < MinReplicatesForTTest)
            return 1.0;

        double p = StatisticsHelper.WelchTTestPValue(group1, group2);
        if (!double.IsNaN(p)) return p;

        // "Data are essentially constant" (R): the limit of t is 0/0 for equal and ±∞ for different means.
        double mean1 = StatisticsHelper.RMean(group1), mean2 = StatisticsHelper.RMean(group2);
        const double RelativeRounding = 1e-14;
        return Math.Abs(mean1 - mean2) <= RelativeRounding * Math.Max(Math.Abs(mean1), Math.Abs(mean2)) ? 1.0 : 0.0;
    }

    private static (string GeneId, double Log2FoldChange, double Variance, int Df, double UnscaledVariance) FitTwoGroups(
        string geneId, IReadOnlyList<double> group1, IReadOnlyList<double> group2)
    {
        if (group1 is null || group2 is null || group1.Count == 0 || group2.Count == 0)
            throw new ArgumentException($"Gene '{geneId}' has no value in one of the conditions.", nameof(group1));
        if (group1.Concat(group2).Any(v => !double.IsFinite(v)))
            throw new ArgumentException($"Gene '{geneId}' has a value that is not finite.", nameof(group1));

        int df = group1.Count + group2.Count - 2;
        double squares = group1.Count * StatisticsHelper.PopulationVariance(group1)
                         + group2.Count * StatisticsHelper.PopulationVariance(group2);
        return (geneId, StatisticsHelper.RMean(group2) - StatisticsHelper.RMean(group1),
            df > 0 ? squares / df : 0, df, 1.0 / group1.Count + 1.0 / group2.Count);
    }

    // Smyth (2004), section 6.2.
    private static (double Df, double Variance) EstimateVariancePrior(IReadOnlyList<(double Variance, int Df)> genes)
    {
        const double SmallestRelativeVariance = 1e-5;
        if (genes.Count == 0)
            throw new ArgumentException("No gene has a replicate, so no variance can be estimated.", nameof(genes));
        if (genes.Count == 1)
            return (0, genes[0].Variance);

        double median = StatisticsHelper.Median(genes.Select(g => g.Variance).ToList());
        if (median == 0) median = 1; // as limma when more than half of the variances are zero

        double[] e = genes.Select(g => Math.Log(Math.Max(g.Variance, SmallestRelativeVariance * median))
                                       - StatisticsHelper.Digamma(g.Df / 2.0) + Math.Log(g.Df / 2.0)).ToArray();
        double mean = e.Average();
        double excess = StatisticsHelper.RSampleVariance(e) - genes.Average(g => StatisticsHelper.Trigamma(g.Df / 2.0));
        // All variances are then estimates of one common variance, whose maximum-likelihood estimate is the pooled one.
        if (excess <= 0)
            return (double.PositiveInfinity, genes.Sum(g => g.Df * g.Variance) / genes.Sum(g => (double)g.Df));

        double halfDf = StatisticsHelper.TrigammaInverse(excess);
        return (2 * halfDf, Math.Exp(mean + StatisticsHelper.Digamma(halfDf) - Math.Log(halfDf)));
    }

    #endregion

    #region Gene Set Enrichment

    /// <summary>
    /// Performs over-representation analysis (ORA): the one-sided Fisher exact (hypergeometric) test of every gene set.
    /// </summary>
    /// <param name="differentiallyExpressedGenes">Genes of interest, all from the background.</param>
    /// <param name="pathways">Gene sets, restricted to the background.</param>
    /// <param name="backgroundGeneCount">Number of genes that could have been selected (the universe).</param>
    /// <returns>
    /// One result per gene set that shares a gene with the list: fold enrichment (observed / expected overlap), p-value
    /// P(X ≥ overlap) and its Benjamini-Hochberg adjustment over the sets returned. Empty when there are no genes of interest
    /// or no background.
    /// </returns>
    /// <remarks>
    /// Boyle et al. (2004), Bioinformatics 20:3710. Equals R <c>phyper(k − 1, M, N − M, n, lower.tail = FALSE)</c>. Sets without
    /// a gene of interest are not tested, as in clusterProfiler <c>enricher</c>.
    /// </remarks>
    /// <exception cref="ArgumentException">The background is smaller than the union of the list and a gene set.</exception>
    public static IEnumerable<EnrichmentResult> PerformOverRepresentationAnalysis(
        IReadOnlySet<string> differentiallyExpressedGenes,
        IEnumerable<(string PathwayId, string PathwayName, IReadOnlySet<string> Genes)> pathways,
        int backgroundGeneCount)
    {
        ArgumentNullException.ThrowIfNull(differentiallyExpressedGenes);
        ArgumentNullException.ThrowIfNull(pathways);
        int selected = differentiallyExpressedGenes.Count;
        if (selected == 0 || backgroundGeneCount <= 0)
            return [];

        var results = new List<EnrichmentResult>();
        foreach (var (pathwayId, pathwayName, pathwayGenes) in pathways)
        {
            List<string> overlapping = pathwayGenes.Where(differentiallyExpressedGenes.Contains).ToList();
            if (overlapping.Count == 0)
                continue;
            if ((long)selected + pathwayGenes.Count - overlapping.Count > backgroundGeneCount)
            {
                throw new ArgumentException(
                    $"The background of {backgroundGeneCount} genes cannot contain the {selected} selected genes and gene set '{pathwayId}'.",
                    nameof(backgroundGeneCount));
            }

            double expected = (double)selected * pathwayGenes.Count / backgroundGeneCount;
            results.Add(new EnrichmentResult(
                PathwayId: pathwayId,
                PathwayName: pathwayName,
                GenesInPathway: pathwayGenes.Count,
                OverlappingGenes: overlapping.Count,
                EnrichmentScore: overlapping.Count / expected,
                PValue: StatisticsHelper.HypergeometricUpperTail(
                    overlapping.Count, backgroundGeneCount, pathwayGenes.Count, selected),
                Genes: overlapping));
        }

        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(results.Select(r => r.PValue).ToList());
        return results.Select((r, i) => r with { AdjustedPValue = adjusted[i] }).ToList();
    }

    /// <summary>
    /// Calculates the unweighted ("classic", Kolmogorov-Smirnov) enrichment score of a gene set in a ranked gene list: GSEA with
    /// weight 0. The standard GSEA score, weighted by the ranking metric, is
    /// <see cref="CalculateEnrichmentScore(IReadOnlyList{ValueTuple{string, double}}, IReadOnlySet{string}, double)"/>.
    /// </summary>
    /// <param name="rankedGenes">Genes ordered by the ranking metric.</param>
    /// <param name="geneSet">Gene set.</param>
    /// <returns>Score in [−1, 1]; 0 when the list contains all or none of the set.</returns>
    public static double CalculateEnrichmentScore(
        IReadOnlyList<string> rankedGenes,
        IReadOnlySet<string> geneSet) =>
        CalculateEnrichmentScore(rankedGenes.Select(g => (g, 1.0)).ToList(), geneSet, weight: 0);

    #endregion

    #region Gene Set Enrichment Analysis (GSEA)

    /// <summary>
    /// Result of gene set enrichment analysis for one gene set.
    /// </summary>
    /// <param name="GeneSetId">Identifier of the gene set.</param>
    /// <param name="GeneSetName">Name of the gene set.</param>
    /// <param name="Size">Number of genes of the set in the ranked list.</param>
    /// <param name="EnrichmentScore">Enrichment score ES.</param>
    /// <param name="NormalizedEnrichmentScore">ES divided by the mean magnitude of the null scores of the same sign; NaN when no
    /// permutation gave a score of that sign.</param>
    /// <param name="PValue">Permutation p-value among the null scores of the same sign.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value over the gene sets tested.</param>
    /// <param name="LeadingEdge">Genes of the set that produce the score, in list order.</param>
    public readonly record struct GeneSetEnrichment(
        string GeneSetId,
        string GeneSetName,
        int Size,
        double EnrichmentScore,
        double NormalizedEnrichmentScore,
        double PValue,
        double AdjustedPValue,
        IReadOnlyList<string> LeadingEdge);

    /// <summary>
    /// Calculates the GSEA enrichment score of a gene set (Subramanian et al. 2005): the largest deviation from zero of
    /// P_hit − P_miss along the ranked list, where a gene of the set adds |metric|^weight and any other gene subtracts the same
    /// amount.
    /// </summary>
    /// <param name="rankedGenes">Genes with their ranking metric, in ranking order.</param>
    /// <param name="geneSet">Gene set.</param>
    /// <param name="weight">Exponent p of the metric: 1 is the GSEA default, 0 the unweighted score.</param>
    /// <returns>
    /// Score in [−1, 1]; 0 when the list contains all or none of the set. If the highest and the lowest deviation are equally
    /// large the negative one is returned, as in the Broad Institute's GSEA. A set whose metrics are all 0 is scored unweighted.
    /// </returns>
    /// <exception cref="ArgumentException">A metric is not finite.</exception>
    public static double CalculateEnrichmentScore(
        IReadOnlyList<(string GeneId, double Metric)> rankedGenes,
        IReadOnlySet<string> geneSet,
        double weight = 1.0)
    {
        ArgumentNullException.ThrowIfNull(rankedGenes);
        ArgumentNullException.ThrowIfNull(geneSet);
        double[] steps = HitWeights(rankedGenes, weight);
        int[] hits = Enumerable.Range(0, rankedGenes.Count).Where(i => geneSet.Contains(rankedGenes[i].GeneId)).ToArray();
        return RunningSumExtreme(steps, hits).Score;
    }

    /// <summary>
    /// Gene set enrichment analysis of a pre-ranked gene list (GSEA "preranked"): enrichment score, normalised score,
    /// permutation p-value and leading edge of every gene set.
    /// </summary>
    /// <param name="genes">Genes with their ranking metric in any order (for example a log2 fold change or a test statistic);
    /// they are sorted by decreasing metric, equal ones in input order.</param>
    /// <param name="geneSets">Gene sets.</param>
    /// <param name="weight">Exponent of the metric (1 = GSEA default).</param>
    /// <param name="permutations">Number of random permutations of the gene labels.</param>
    /// <param name="minSize">Sets with fewer genes in the list are skipped (GSEA default 15).</param>
    /// <param name="maxSize">Sets with more genes in the list are skipped (GSEA default 500).</param>
    /// <param name="seed">Seed of the permutations.</param>
    /// <remarks>
    /// Subramanian et al. (2005), PNAS 102:15545. The p-value is (1 + number of null scores of the same sign at least as
    /// extreme) / (1 + number of null scores of the same sign), which cannot be 0 (Phipson &amp; Smyth 2010), and is adjusted
    /// with Benjamini-Hochberg as in fgsea (Korotkevich et al.); GSEA's own FDR q-value is not computed. Permuting genes
    /// ignores the correlation between genes, a limit of every pre-ranked analysis.
    /// </remarks>
    /// <exception cref="ArgumentException">A gene occurs twice or a metric is not finite.</exception>
    public static IReadOnlyList<GeneSetEnrichment> PerformGeneSetEnrichmentAnalysis(
        IEnumerable<(string GeneId, double Metric)> genes,
        IEnumerable<(string PathwayId, string PathwayName, IReadOnlySet<string> Genes)> geneSets,
        double weight = 1.0,
        int permutations = 1000,
        int minSize = 15,
        int maxSize = 500,
        int seed = 1)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(geneSets);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(permutations);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(minSize);

        var ranked = genes.OrderByDescending(g => g.Metric).ToList();
        double[] steps = HitWeights(ranked, weight);
        var position = new Dictionary<string, int>(ranked.Count);
        foreach (var (geneId, _) in ranked)
        {
            if (!position.TryAdd(geneId, position.Count))
                throw new ArgumentException($"Gene '{geneId}' occurs more than once.", nameof(genes));
        }

        // A set that contains every gene of the list has no misses and cannot be scored.
        var tested = geneSets
            .Select(s => (s.PathwayId, s.PathwayName,
                Hits: s.Genes.Where(position.ContainsKey).Select(g => position[g]).Order().ToArray()))
            .Where(s => s.Hits.Length >= minSize && s.Hits.Length <= maxSize && s.Hits.Length < ranked.Count)
            .ToList();
        var observed = tested.Select(s => RunningSumExtreme(steps, s.Hits)).ToList();

        var sameSign = new int[tested.Count];
        var atLeastAsExtreme = new int[tested.Count];
        var magnitude = new double[tested.Count];
        var random = new Random(seed);
        int[] permuted = Enumerable.Range(0, ranked.Count).ToArray();
        for (int iteration = 0; iteration < permutations; iteration++)
        {
            random.Shuffle(permuted);
            for (int s = 0; s < tested.Count; s++)
            {
                double score = RunningSumExtreme(steps, tested[s].Hits.Select(h => permuted[h]).Order().ToArray()).Score;
                if (score >= 0 != observed[s].Score >= 0) continue;
                sameSign[s]++;
                magnitude[s] += Math.Abs(score);
                if (Math.Abs(score) >= Math.Abs(observed[s].Score) - ScoreRounding) atLeastAsExtreme[s]++;
            }
        }

        double[] pValues = tested.Select((_, s) => (1.0 + atLeastAsExtreme[s]) / (1.0 + sameSign[s])).ToArray();
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(pValues);
        return tested.Select((set, s) => new GeneSetEnrichment(
            set.PathwayId,
            set.PathwayName,
            set.Hits.Length,
            observed[s].Score,
            observed[s].Score / (magnitude[s] / sameSign[s]),
            pValues[s],
            adjusted[s],
            set.Hits.Skip(observed[s].LeadingFrom).Take(observed[s].LeadingCount).Select(h => ranked[h].GeneId).ToList()))
            .ToList();
    }

    // Deviations closer than this are equal; the running sum carries rounding errors of about this size.
    private const double ScoreRounding = 1e-12;

    private static double[] HitWeights(IReadOnlyList<(string GeneId, double Metric)> rankedGenes, double weight)
    {
        if (!(weight >= 0) || double.IsInfinity(weight))
            throw new ArgumentOutOfRangeException(nameof(weight), weight, "The weight must be non-negative and finite.");
        if (rankedGenes.Any(g => !double.IsFinite(g.Metric)))
            throw new ArgumentException("Every ranking metric must be finite.", nameof(rankedGenes));
        return rankedGenes.Select(g => weight == 0 ? 1.0 : Math.Pow(Math.Abs(g.Metric), weight)).ToArray();
    }

    // Extreme of P_hit − P_miss for hits at the given ascending positions, and the hits that form its leading edge.
    private static (double Score, int LeadingFrom, int LeadingCount) RunningSumExtreme(double[] steps, int[] hits)
    {
        int misses = steps.Length - hits.Length;
        if (hits.Length == 0 || misses == 0) return (0, 0, 0);

        double total = hits.Sum(h => steps[h]);
        bool unweighted = !(total > 0);
        double highest = 0, lowest = 0, sum = 0;
        int highestHit = -1, lowestHit = hits.Length;
        for (int k = 0; k < hits.Length; k++)
        {
            // The sum has its local minima just before a hit and its local maxima just after one.
            double missed = (double)(hits[k] - k) / misses;
            double before = Hit(k) - missed;
            if (before < lowest) (lowest, lowestHit) = (before, k);
            sum += steps[hits[k]];
            double after = Hit(k + 1) - missed;
            if (after > highest) (highest, highestHit) = (after, k);
        }

        return highest > -lowest + ScoreRounding
            ? (highest, 0, highestHit + 1)
            : (lowest, lowestHit, hits.Length - lowestHit);

        double Hit(int passed) => unweighted ? (double)passed / hits.Length : sum / total;
    }

    #endregion

    #region Alternative Splicing Analysis

    /// <summary>
    /// Calculates the Percent Spliced In (PSI, Ψ) of an alternative-splicing event from read counts.
    /// </summary>
    /// <param name="inclusionReads">Reads supporting the inclusion isoform (I); must be ≥ 0.</param>
    /// <param name="exclusionReads">Reads supporting the exclusion/skipping isoform (S); must be ≥ 0.</param>
    /// <param name="inclusionEffectiveLength">
    /// Optional effective length of the inclusion isoform (l_I); when this and
    /// <paramref name="exclusionEffectiveLength"/> are both &gt; 0 the rMATS length-normalized form is used.
    /// </param>
    /// <param name="exclusionEffectiveLength">Optional effective length of the skipping isoform (l_S).</param>
    /// <returns>
    /// Ψ = I / (I + S) by default; the rMATS length-normalized Ψ = (I/l_I) / (I/l_I + S/l_S) when both
    /// effective lengths are positive. Returns <see cref="double.NaN"/> when there are no supporting reads.
    /// </returns>
    /// <remarks>
    /// PSI is the expression of inclusion isoforms as a fraction of the total (inclusion + exclusion).
    /// Source: BMC Bioinformatics 13(Suppl 6):S11 (Ψ = γ_i/(γ_i+γ_e)); SUPPA2 (Trincado et al. 2018);
    /// length-normalized form: Shen et al. (2014) rMATS, PNAS 111(51):E5593, ψ̂ = (I/l_I)/(I/l_I + S/l_S).
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">If either read count is negative.</exception>
    public static double CalculatePSI(
        double inclusionReads,
        double exclusionReads,
        double inclusionEffectiveLength = 0,
        double exclusionEffectiveLength = 0)
    {
        if (inclusionReads < 0)
            throw new ArgumentOutOfRangeException(nameof(inclusionReads), "Read counts must be non-negative.");
        if (exclusionReads < 0)
            throw new ArgumentOutOfRangeException(nameof(exclusionReads), "Read counts must be non-negative.");

        // Length-normalized rMATS form when both effective lengths are supplied (>0).
        // ψ̂ = (I/l_I) / (I/l_I + S/l_S). Source: Shen et al. (2014) rMATS.
        if (inclusionEffectiveLength > 0 && exclusionEffectiveLength > 0)
        {
            double iRate = inclusionReads / inclusionEffectiveLength;
            double sRate = exclusionReads / exclusionEffectiveLength;
            double denom = iRate + sRate;
            // No supporting reads → 0/0 undefined. Source: BMC Bioinformatics PMC3330053.
            return denom == 0 ? double.NaN : iRate / denom;
        }

        // Unnormalized read-count ratio Ψ = I/(I+S). Source: BMC Bioinformatics PMC3330053; SUPPA2.
        double total = inclusionReads + exclusionReads;
        return total == 0 ? double.NaN : inclusionReads / total;
    }

    /// <summary>
    /// Detects and classifies alternative-splicing events from transcript isoforms, comparing pairs of
    /// isoforms of the same gene and assigning each structural difference to one of the five canonical
    /// alternative-splicing classes.
    /// </summary>
    /// <param name="isoforms">Transcript isoforms; each carries its gene id and ordered (5′→3′) exon coordinates.</param>
    /// <returns>
    /// One <see cref="SplicingEvent"/> per detected difference between an isoform pair of the same gene.
    /// Genes with fewer than two isoforms produce no events; identical isoform pairs produce no events.
    /// </returns>
    /// <remarks>
    /// The five canonical event classes are skipped exon (SE), intron retention (RI), alternative 5′ splice
    /// site (A5SS), alternative 3′ splice site (A3SS), and mutually exclusive exons (MXE).
    /// Source: Wang et al. (2008) Nature 456(7221):470–476; rMATS event vocabulary (Shen et al. 2014).
    /// Exon coordinates are treated as inclusive [Start, End] on one strand in ascending order.
    /// </remarks>
    public static IEnumerable<SplicingEvent> DetectAlternativeSplicing(
        IEnumerable<TranscriptIsoform> isoforms)
    {
        if (isoforms is null)
            yield break;

        var byGene = isoforms.GroupBy(i => i.GeneId);

        foreach (var gene in byGene)
        {
            var transcripts = gene.ToList();

            // An AS event requires two isoforms of the same gene (Wang et al. 2008).
            if (transcripts.Count < 2)
                continue;

            // Compare every distinct unordered isoform pair within the gene.
            for (int a = 0; a < transcripts.Count; a++)
            {
                for (int b = a + 1; b < transcripts.Count; b++)
                {
                    var classified = ClassifyIsoformPair(gene.Key, transcripts[a], transcripts[b]);
                    if (classified.HasValue)
                        yield return classified.Value;
                }
            }
        }
    }

    /// <summary>
    /// Classifies the structural difference between two isoforms of one gene into a canonical AS class.
    /// Returns null when the two isoforms are structurally identical (no event).
    /// </summary>
    /// <remarks>Source: Wang et al. (2008) five-class taxonomy (SE, RI, A5SS, A3SS, MXE).</remarks>
    private static SplicingEvent? ClassifyIsoformPair(
        string geneId,
        TranscriptIsoform first,
        TranscriptIsoform second)
    {
        var exonsA = (first.Exons ?? Array.Empty<(int Start, int End)>())
            .OrderBy(e => e.Start).ThenBy(e => e.End).ToList();
        var exonsB = (second.Exons ?? Array.Empty<(int Start, int End)>())
            .OrderBy(e => e.Start).ThenBy(e => e.End).ToList();

        // Identical exon structure → no alternative-splicing event.
        if (exonsA.SequenceEqual(exonsB))
            return null;

        var setA = new HashSet<(int, int)>(exonsA);
        var setB = new HashSet<(int, int)>(exonsB);

        var onlyA = exonsA.Where(e => !setB.Contains(e)).ToList();
        var onlyB = exonsB.Where(e => !setA.Contains(e)).ToList();

        // Retained intron: a unique exon in one isoform spans (covers) the intron between two consecutive
        // exons of the other isoform — the intron is retained as exon body. Checked first because such an
        // exon may coexist with the (now-merged) flanking exons appearing as unique on the other side.
        // Source: Wang et al. (2008).
        if (SpansIntron(onlyA, exonsB) || SpansIntron(onlyB, exonsA))
        {
            var retained = SpansIntron(onlyA, exonsB) ? FindSpanningExon(onlyA, exonsB) : FindSpanningExon(onlyB, exonsA);
            return MakeEvent(geneId, SplicingEventType.RetainedIntron, retained, retained);
        }

        // Mutually exclusive exons: each isoform has exactly one exon the other lacks, both occupying the
        // same internal slot between shared flanking exons (non-overlapping alternatives). Source: Wang 2008.
        if (onlyA.Count == 1 && onlyB.Count == 1 && !Overlaps(onlyA[0], onlyB[0]))
        {
            return MakeEvent(geneId, SplicingEventType.MutuallyExclusiveExons, onlyA[0], onlyB[0]);
        }

        // Alternative splice site: a unique exon in one isoform shares exactly one boundary with a unique
        // exon in the other. On the forward strand the 5′ splice site (donor) is an exon's END boundary and
        // the 3′ splice site (acceptor) is an exon's START boundary, so:
        //   same Start, different End  ⇒ alternative donor      ⇒ A5SS (AlternativeFivePrimeSS)
        //   same End,   different Start ⇒ alternative acceptor   ⇒ A3SS (AlternativeThreePrimeSS)
        // Source: Wang 2008; rMATS A5SS/A3SS coordinate convention (Xinglab/rmats-turbo).
        if (onlyA.Count == 1 && onlyB.Count == 1)
        {
            var ea = onlyA[0];
            var eb = onlyB[0];
            if (ea.Start == eb.Start && ea.End != eb.End)
                return MakeEvent(geneId, SplicingEventType.AlternativeFivePrimeSS, ea, eb);
            if (ea.End == eb.End && ea.Start != eb.Start)
                return MakeEvent(geneId, SplicingEventType.AlternativeThreePrimeSS, ea, eb);
        }

        // Otherwise: an exon present in one isoform and absent from the other is a skipped/cassette exon,
        // the most common AS class. Source: Wang et al. (2008).
        var diff = onlyA.Count > 0 ? onlyA[0] : onlyB[0];
        return MakeEvent(geneId, SplicingEventType.SkippedExon, diff, diff);
    }

    /// <summary>
    /// True when some unique exon in <paramref name="candidates"/> spans the intron between two consecutive
    /// exons of <paramref name="otherExons"/> (the intron is retained as exon body). Source: Wang et al. (2008).
    /// </summary>
    private static bool SpansIntron(
        IReadOnlyList<(int Start, int End)> candidates,
        IReadOnlyList<(int Start, int End)> otherExons)
        => candidates.Any(c => Spans(c, otherExons));

    private static (int Start, int End) FindSpanningExon(
        IReadOnlyList<(int Start, int End)> candidates,
        IReadOnlyList<(int Start, int End)> otherExons)
        => candidates.First(c => Spans(c, otherExons));

    private static bool Spans((int Start, int End) exon, IReadOnlyList<(int Start, int End)> otherExons)
    {
        // The exon bridges two consecutive `other` exons by covering the intron between them:
        // exon.Start ≤ left.End and exon.End ≥ right.Start, where left.End < right.Start is a real intron.
        for (int i = 0; i + 1 < otherExons.Count; i++)
        {
            var left = otherExons[i];
            var right = otherExons[i + 1];
            if (exon.Start <= left.End && exon.End >= right.Start && left.End < right.Start)
                return true;
        }
        return false;
    }

    private static bool Overlaps((int Start, int End) x, (int Start, int End) y)
        => x.Start <= y.End && y.Start <= x.End;

    private static SplicingEvent MakeEvent(
        string geneId,
        SplicingEventType type,
        (int Start, int End) primary,
        (int Start, int End) secondary)
    {
        // Event spans from the leftmost to the rightmost coordinate of the two affected exons.
        int start = Math.Min(primary.Start, secondary.Start);
        int end = Math.Max(primary.End, secondary.End);

        return new SplicingEvent(
            GeneId: geneId,
            EventType: type.ToString(),
            Start: start,
            End: end,
            InclusionLevel: double.NaN, // Inclusion level requires read counts; use CalculatePSI separately.
            DeltaPSI: 0);
    }

    /// <summary>
    /// Identifies potential skipped exon events.
    /// </summary>
    public static IEnumerable<SplicingEvent> FindSkippedExonEvents(
        IEnumerable<(string GeneId, int ExonStart, int ExonEnd, double InclusionReads, double SkippingReads)> exonData)
    {
        foreach (var (geneId, start, end, inclusion, skipping) in exonData)
        {
            double total = inclusion + skipping;
            if (total == 0)
                continue;

            double psi = inclusion / total; // Percent Spliced In

            yield return new SplicingEvent(
                GeneId: geneId,
                EventType: "SkippedExon",
                Start: start,
                End: end,
                InclusionLevel: psi,
                DeltaPSI: 0); // Would need comparison sample
        }
    }

    /// <summary>
    /// Detects differential splicing between conditions.
    /// </summary>
    public static IEnumerable<SplicingEvent> DetectDifferentialSplicing(
        IEnumerable<(string GeneId, int Start, int End, double PSI_Condition1, double PSI_Condition2)> splicingData,
        double deltaPsiThreshold = 0.1)
    {
        foreach (var (geneId, start, end, psi1, psi2) in splicingData)
        {
            double deltaPsi = psi2 - psi1;

            if (Math.Abs(deltaPsi) >= deltaPsiThreshold)
            {
                string eventType = deltaPsi > 0 ? "IncreasedInclusion" : "IncreasedSkipping";

                yield return new SplicingEvent(
                    GeneId: geneId,
                    EventType: eventType,
                    Start: start,
                    End: end,
                    InclusionLevel: psi2,
                    DeltaPSI: deltaPsi);
            }
        }
    }

    #endregion

    #region Transcript Isoform Analysis

    /// <summary>
    /// Identifies dominant transcript isoform for each gene.
    /// </summary>
    public static IEnumerable<(string GeneId, TranscriptIsoform DominantIsoform, double DominanceRatio)>
        FindDominantIsoforms(IEnumerable<TranscriptIsoform> isoforms)
    {
        var byGene = isoforms.GroupBy(i => i.GeneId);

        foreach (var group in byGene)
        {
            var sorted = group.OrderByDescending(i => i.Expression).ToList();

            if (sorted.Count == 0)
                continue;

            var dominant = sorted[0];
            double totalExpression = sorted.Sum(i => i.Expression);
            double dominanceRatio = totalExpression > 0 ? dominant.Expression / totalExpression : 0;

            yield return (group.Key, dominant, dominanceRatio);
        }
    }

    /// <summary>
    /// Detects isoform switching between conditions.
    /// </summary>
    public static IEnumerable<(string GeneId, string TranscriptId1, string TranscriptId2, double SwitchScore)>
        DetectIsoformSwitching(
            IEnumerable<(TranscriptIsoform Isoform, double Expression1, double Expression2)> isoformData,
            double switchThreshold = 0.3)
    {
        var byGene = isoformData.GroupBy(d => d.Isoform.GeneId);

        foreach (var group in byGene)
        {
            var isoforms = group.ToList();

            if (isoforms.Count < 2)
                continue;

            double total1 = isoforms.Sum(i => i.Expression1);
            double total2 = isoforms.Sum(i => i.Expression2);

            if (total1 == 0 || total2 == 0)
                continue;

            // Calculate usage ratios
            var usageChanges = isoforms
                .Select(i => (
                    i.Isoform.TranscriptId,
                    Usage1: i.Expression1 / total1,
                    Usage2: i.Expression2 / total2))
                .Select(u => (
                    u.TranscriptId,
                    u.Usage1,
                    u.Usage2,
                    Delta: u.Usage2 - u.Usage1))
                .OrderByDescending(u => Math.Abs(u.Delta))
                .ToList();

            if (usageChanges.Count < 2)
                continue;

            // Check for significant switching
            var increased = usageChanges.FirstOrDefault(u => u.Delta > switchThreshold);
            var decreased = usageChanges.FirstOrDefault(u => u.Delta < -switchThreshold);

            if (increased.TranscriptId != null && decreased.TranscriptId != null)
            {
                double switchScore = Math.Abs(increased.Delta) + Math.Abs(decreased.Delta);

                yield return (group.Key, decreased.TranscriptId, increased.TranscriptId, switchScore);
            }
        }
    }

    #endregion

    #region Co-Expression Analysis

    /// <summary>
    /// Calculates Pearson correlation between gene expression profiles.
    /// </summary>
    /// <returns>r in [−1, 1]; 0 when it is undefined (fewer than two samples, or a constant profile).</returns>
    /// <remarks><see cref="StatisticsHelper.PearsonCorrelation"/>, where the undefined case is NaN.</remarks>
    /// <exception cref="ArgumentException">The profiles differ in length or contain NaN.</exception>
    public static double CalculatePearsonCorrelation(
        IReadOnlyList<double> expression1,
        IReadOnlyList<double> expression2)
    {
        double r = StatisticsHelper.PearsonCorrelation(expression1, expression2);
        if (!double.IsNaN(r)) return r;
        if (expression1.Concat(expression2).Any(double.IsNaN))
            throw new ArgumentException("Expression profiles must not contain NaN.", nameof(expression1));
        return 0;
    }

    /// <summary>
    /// Builds a co-expression network: an edge joins every two genes whose |Pearson correlation| is at least the threshold
    /// (relevance network; Butte &amp; Kohane 2000).
    /// </summary>
    /// <param name="geneProfiles">Expression profiles of the genes over the same samples.</param>
    /// <param name="correlationThreshold">Minimum |r| of an edge.</param>
    /// <exception cref="ArgumentException">The profiles differ in length.</exception>
    public static IEnumerable<(string Gene1, string Gene2, double Correlation)> BuildCoExpressionNetwork(
        IEnumerable<(string GeneId, IReadOnlyList<double> Expression)> geneProfiles,
        double correlationThreshold = 0.7)
    {
        ArgumentNullException.ThrowIfNull(geneProfiles);
        return CorrelatedPairs(geneProfiles.ToList(), correlationThreshold);
    }

    private static IEnumerable<(string Gene1, string Gene2, double Correlation)> CorrelatedPairs(
        List<(string GeneId, IReadOnlyList<double> Expression)> genes, double correlationThreshold)
    {
        for (int i = 0; i < genes.Count; i++)
        {
            for (int j = i + 1; j < genes.Count; j++)
            {
                double corr = CalculatePearsonCorrelation(genes[i].Expression, genes[j].Expression);

                if (Math.Abs(corr) >= correlationThreshold)
                {
                    yield return (genes[i].GeneId, genes[j].GeneId, corr);
                }
            }
        }
    }

    /// <summary>
    /// Clusters genes by hierarchical average-linkage clustering of their expression profiles with the distance
    /// 1 − Pearson correlation (Eisen et al. 1998), cut into flat clusters.
    /// </summary>
    /// <param name="geneProfiles">Expression profiles of the genes over the same samples.</param>
    /// <param name="numClusters">Number of clusters; every gene is its own cluster when there are fewer genes.</param>
    /// <param name="correlationThreshold">Optional: clusters whose mean correlation with each other is below this are not
    /// joined, so more than <paramref name="numClusters"/> clusters can remain.</param>
    /// <param name="functionalGeneSets">Optional gene sets; the names of those over-represented in a cluster (adjusted
    /// p &lt; 0.05, all given genes as background) are reported as its functions.</param>
    /// <returns>
    /// Clusters numbered from 1 by their first gene. The representative is the gene with the highest mean correlation to the
    /// rest of its cluster; the mean correlation of a single gene is 0.
    /// </returns>
    /// <remarks>
    /// Equals R <c>cutree(hclust(as.dist(1 - cor(t(x))), "average"), k)</c> when no two distances are equal. A constant profile
    /// has correlation 0 with every gene (undefined in R).
    /// </remarks>
    /// <exception cref="ArgumentException">The profiles differ in length or contain NaN.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The number of clusters is not positive.</exception>
    public static IEnumerable<CoExpressionCluster> ClusterGenesByExpression(
        IEnumerable<(string GeneId, IReadOnlyList<double> Expression)> geneProfiles,
        int numClusters = 5,
        double? correlationThreshold = null,
        IEnumerable<(string PathwayId, string PathwayName, IReadOnlySet<string> Genes)>? functionalGeneSets = null)
    {
        const double FunctionFdr = 0.05;
        ArgumentNullException.ThrowIfNull(geneProfiles);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(numClusters);
        var genes = geneProfiles.ToList();
        if (genes.Count == 0) return [];

        double Correlation(int i, int j) => CalculatePearsonCorrelation(genes[i].Expression, genes[j].Expression);
        var merges = HierarchicalClustering.AverageLinkage(genes.Count, (i, j) => 1 - Correlation(i, j));
        int[] labels = HierarchicalClustering.Cut(
            merges, numClusters, correlationThreshold is { } r ? 1 - r + ScoreRounding : double.PositiveInfinity);

        var background = genes.Select(g => g.GeneId).ToHashSet();
        var functions = functionalGeneSets?
            .Select(s => (s.PathwayId, s.PathwayName, (IReadOnlySet<string>)s.Genes.Where(background.Contains).ToHashSet()))
            .ToList();

        return Enumerable.Range(0, genes.Count).GroupBy(i => labels[i]).Select(cluster =>
        {
            int[] members = cluster.ToArray();
            double[] meanCorrelation = members
                .Select(i => members.Length == 1 ? 0 : members.Where(j => j != i).Average(j => Correlation(i, j)))
                .ToArray();
            List<string> ids = members.Select(i => genes[i].GeneId).ToList();
            return new CoExpressionCluster(
                ClusterId: cluster.Key + 1,
                Genes: ids,
                MeanCorrelation: meanCorrelation.Average(),
                RepresentativeGene: ids[IndexOfLargest(meanCorrelation)],
                EnrichedFunctions: functions is null
                    ? []
                    : PerformOverRepresentationAnalysis(ids.ToHashSet(), functions, background.Count)
                        .Where(e => e.AdjustedPValue < FunctionFdr)
                        .OrderBy(e => e.PValue)
                        .Select(e => e.PathwayName)
                        .ToList());
        }).ToList();
    }

    // First index whose value is the largest up to rounding.
    private static int IndexOfLargest(double[] values)
    {
        double largest = values.Max();
        return Array.FindIndex(values, v => v >= largest - ScoreRounding);
    }

    #endregion

    #region RNA-seq Quality Control

    /// <summary>
    /// Calculates basic RNA-seq quality metrics with the definitions of RNA-SeQC 2 (Graubert et al. 2021).
    /// </summary>
    /// <param name="totalReads">Sequenced reads.</param>
    /// <param name="mappedReads">Mapped reads; the denominator of the exonic and rRNA rates.</param>
    /// <param name="exonicReads">Mapped reads in exons.</param>
    /// <param name="rRNAReads">Mapped reads in rRNA genes.</param>
    /// <param name="geneCounts">Reads per gene.</param>
    /// <param name="minimumGeneReads">Reads from which a gene counts as detected. By default any positive count; RNA-SeQC
    /// uses 5.</param>
    /// <returns>Rates are 0 when their denominator is 0.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A read number is negative or not finite.</exception>
    public static (double MappingRate, double ExonicRate, double RRNARate, int DetectedGenes)
        CalculateQualityMetrics(
            double totalReads,
            double mappedReads,
            double exonicReads,
            double rRNAReads,
            IEnumerable<double> geneCounts,
            double minimumGeneReads = 0)
    {
        ArgumentNullException.ThrowIfNull(geneCounts);
        RequireNonNegativeFinite(totalReads, nameof(totalReads));
        RequireNonNegativeFinite(mappedReads, nameof(mappedReads));
        RequireNonNegativeFinite(exonicReads, nameof(exonicReads));
        RequireNonNegativeFinite(rRNAReads, nameof(rRNAReads));

        double mappingRate = totalReads > 0 ? mappedReads / totalReads : 0;
        double exonicRate = mappedReads > 0 ? exonicReads / mappedReads : 0;
        double rrnaRate = mappedReads > 0 ? rRNAReads / mappedReads : 0;
        int detectedGenes = geneCounts.Count(c => c > 0 && c >= minimumGeneReads);

        return (mappingRate, exonicRate, rrnaRate, detectedGenes);
    }

    /// <summary>
    /// Projects samples onto the first two principal components of the most variable genes, for example to look for batch
    /// effects. See <see cref="AnalyzePrincipalComponents"/>, which also returns the variance explained.
    /// </summary>
    /// <param name="samples">Samples with the expression of the same genes, usually on a log scale.</param>
    /// <param name="topGenes">Number of genes with the highest variance to use.</param>
    /// <returns>One point per sample; a coordinate is 0 when the component has no variance (always for a single sample).</returns>
    /// <exception cref="ArgumentException">Samples with different numbers of genes, or a value that is not finite.</exception>
    public static IEnumerable<(string SampleId, double PC1, double PC2)> PerformPCA(
        IEnumerable<(string SampleId, IReadOnlyList<double> Expression)> samples,
        int topGenes = 500)
    {
        ArgumentNullException.ThrowIfNull(samples);
        var sampleList = samples.ToList();
        var pca = AnalyzePrincipalComponents(sampleList, topGenes, componentCount: 2);
        double Score(int sample, int component) =>
            component < pca.Scores[sample].Length ? pca.Scores[sample][component] : 0;
        return sampleList.Select((s, i) => (s.SampleId, Score(i, 0), Score(i, 1))).ToList();
    }

    /// <summary>
    /// Principal component analysis of samples: the genes with the highest variance are centred, not scaled, and decomposed by
    /// singular value decomposition, as DESeq2 <c>plotPCA(ntop = 500)</c> does with R <c>prcomp</c>.
    /// </summary>
    /// <param name="samples">Samples with the expression of the same genes, usually on a log scale.</param>
    /// <param name="topGenes">Number of genes with the highest variance to use; equal variances in gene order.</param>
    /// <param name="componentCount">Number of components.</param>
    /// <returns>Scores per sample, loadings per component (over the selected genes, in gene order) and variances. The sign of a
    /// component is arbitrary; see <see cref="PrincipalComponents"/>.</returns>
    /// <exception cref="ArgumentException">Samples with different numbers of genes, or a value that is not finite.</exception>
    public static PrincipalComponents.Result AnalyzePrincipalComponents(
        IEnumerable<(string SampleId, IReadOnlyList<double> Expression)> samples,
        int topGenes = 500,
        int componentCount = 2)
    {
        ArgumentNullException.ThrowIfNull(samples);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(topGenes);
        var rows = samples.Select(s => s.Expression).ToList();
        int geneCount = rows.Count == 0 ? 0 : rows[0].Count;
        if (rows.Any(r => r.Count != geneCount))
            throw new ArgumentException("All samples must have the same number of genes.", nameof(samples));

        int[] selected = Enumerable.Range(0, geneCount)
            .OrderByDescending(g => StatisticsHelper.PopulationVariance(rows.Select(r => r[g]).ToList()))
            .Take(topGenes)
            .Order()
            .ToArray();
        return PrincipalComponents.Compute(
            rows.Select(r => (IReadOnlyList<double>)selected.Select(g => r[g]).ToArray()).ToList(), componentCount);
    }

    #endregion
}
