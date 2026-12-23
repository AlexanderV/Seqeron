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
        IReadOnlyList<(int Start, int End)> Exons)
    {
        /// <summary>Strand of the gene, '+' or '-' (default '+'). Exon coordinates always lie on the forward axis.</summary>
        public char Strand { get; init; } = '+';

        /// <summary>Optional name of the sequence (chromosome) the exon coordinates refer to.</summary>
        public string SequenceName { get; init; } = "";
    }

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
        MutuallyExclusiveExons,
        AlternativeFirstExon,
        AlternativeLastExon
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

    // Added to both group means before the log2 ratio, so that a zero mean keeps it defined. 1 is the default of the same formula
    // in Seurat (FoldChange, pseudocount.use).
    private const double DefaultPseudocount = 1.0;

    // Fewer replicates give no unbiased variance (Welch 1947).
    private const int MinReplicatesForTTest = 2;

    /// <summary>
    /// <see cref="FindDifferentiallyExpressed"/> with the genes sorted by p-value and genes without values in one group left out.
    /// </summary>
    /// <param name="expressionData">Per-gene replicate values (normalised, linear scale) of the two groups.</param>
    /// <param name="foldChangeThreshold">Minimum |log2 fold change| of a significant gene.</param>
    /// <param name="pValueThreshold">A significant gene has an adjusted p-value below this.</param>
    /// <param name="pseudocount">Added to both means in the fold change; see <see cref="CalculateFoldChange"/>.</param>
    /// <exception cref="ArgumentException">An expression value is negative or not finite.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The pseudocount is negative or not finite.</exception>
    public static IEnumerable<DifferentialExpression> AnalyzeDifferentialExpression(
        IEnumerable<(string GeneId, IReadOnlyList<double> Group1, IReadOnlyList<double> Group2)> expressionData,
        double foldChangeThreshold = 1.0,
        double pValueThreshold = 0.05,
        double pseudocount = DefaultPseudocount)
    {
        ArgumentNullException.ThrowIfNull(expressionData);
        return FindDifferentiallyExpressed(
                expressionData.Where(g => g.Group1.Count > 0 && g.Group2.Count > 0),
                pValueThreshold, foldChangeThreshold, pseudocount)
            .OrderBy(r => r.PValue).ToList();
    }

    /// <summary>
    /// Calculates the log2 fold change between two expression conditions as
    /// log2((mean(expression2) + c) / (mean(expression1) + c)) with a pseudocount c.
    /// </summary>
    /// <param name="expression1">Replicate expression values for condition 1 (reference / control), linear scale.</param>
    /// <param name="expression2">Replicate expression values for condition 2 (treatment); the numerator.</param>
    /// <param name="pseudocount">Added to both means (≥ 0). It pulls the fold change of genes with low values towards 0; choose
    /// it small compared with the values of an expressed gene. With 0 a mean of 0 gives ±∞.</param>
    /// <returns>
    /// log2 fold change; positive means higher expression in condition 2 (treatment), negative means lower.
    /// Returns 0 when either condition has no replicates.
    /// </returns>
    /// <remarks>
    /// Fold change is the log2 ratio of mean expression between treatment and control.
    /// Source: Love, Huber &amp; Anders (2014) DESeq2 (log2 fold change between treatment and control);
    /// Science Park RNA-seq differential-expression lesson (log2(condition A / condition B), positive = up in numerator).
    /// The default pseudocount is that of the same formula in Seurat (<c>FoldChange</c>, <c>pseudocount.use = 1</c>).
    /// For log2 data the fold change is the difference of the means: see <see cref="FindDifferentiallyExpressedModerated"/>.
    /// </remarks>
    /// <exception cref="ArgumentException">An expression value is negative or not finite.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The pseudocount is negative or not finite.</exception>
    public static double CalculateFoldChange(
        IReadOnlyList<double> expression1,
        IReadOnlyList<double> expression2,
        double pseudocount = DefaultPseudocount)
    {
        RequireNonNegativeFinite(pseudocount, nameof(pseudocount));
        if (expression1 is null || expression2 is null || expression1.Count == 0 || expression2.Count == 0)
            return 0;

        double reference = MeanExpression(expression1) + pseudocount, treatment = MeanExpression(expression2) + pseudocount;
        return reference == treatment ? 0 : Math.Log2(treatment / reference);
    }

    /// <summary>
    /// Identifies differentially expressed genes between two conditions using the log2 fold change,
    /// a Welch (unequal-variance) two-sample t-test, and Benjamini-Hochberg FDR adjustment.
    /// </summary>
    /// <param name="genes">Per-gene replicate expression values (normalised, linear scale) of condition 1 (control) and 2 (treatment).</param>
    /// <param name="alpha">Adjusted-p-value significance threshold (FDR); a gene is significant only when its adjusted p-value is strictly below this.</param>
    /// <param name="log2FoldChangeThreshold">Minimum absolute log2 fold change required for significance.</param>
    /// <param name="pseudocount">Added to both means in the fold change; see <see cref="CalculateFoldChange"/>.</param>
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
    /// <exception cref="ArgumentOutOfRangeException">The pseudocount is negative or not finite.</exception>
    public static IEnumerable<DifferentialExpression> FindDifferentiallyExpressed(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0,
        double pseudocount = DefaultPseudocount)
    {
        if (genes is null) return [];
        var tests = genes
            .Select(g => (g.GeneId, CalculateFoldChange(g.Condition1, g.Condition2, pseudocount), WelchPValue(g.Condition1, g.Condition2)))
            .ToList();
        return SummarizeTests(tests, alpha, log2FoldChangeThreshold);
    }

    /// <summary>
    /// Differential expression of two groups with the moderated t-test (Smyth 2004; limma <c>lmFit</c> + <c>eBayes</c>): the
    /// variance of every gene is shrunk towards a common value, or a trend over the mean expression, estimated from all genes. This
    /// adds degrees of freedom when there are few replicates.
    /// </summary>
    /// <param name="genes">Per-gene replicate values on the log2 scale (for example from <see cref="Log2Transform"/>).</param>
    /// <param name="alpha">A significant gene has a Benjamini-Hochberg adjusted p-value below this.</param>
    /// <param name="log2FoldChangeThreshold">Minimum |log2 fold change| of a significant gene; the limit of the null hypothesis with
    /// <paramref name="testAgainstThreshold"/>.</param>
    /// <param name="meanVarianceTrend">Let the prior variance depend on the mean log2 value of the gene ("limma-trend"; limma
    /// <c>eBayes(trend = TRUE)</c>). For log2 counts per million, whose variance falls with the expression, when the library
    /// sizes are similar.</param>
    /// <param name="testAgainstThreshold">Test |β| ≤ τ for the threshold τ instead of β = 0 (TREAT, McCarthy &amp; Smyth 2009; limma
    /// <c>treat</c>). Without it the threshold only filters the estimates, and the adjusted p-value does not control the rate of genes
    /// with a smaller true change.</param>
    /// <returns>One result per gene in input order; the log2 fold change is mean(condition 2) − mean(condition 1).</returns>
    /// <remarks>
    /// Smyth (2004), Stat Appl Genet Mol Biol 3:3, sections 3 and 6.2: with the pooled variance s² on d degrees of freedom,
    /// e = ln s² − ψ(d/2) + ln(d/2), ψ′(d₀/2) = var(e) − mean ψ′(d/2), s₀² = exp(ē + ψ(d₀/2) − ln(d₀/2)), posterior variance
    /// s̃² = (d₀s₀² + ds²)/(d₀ + d), t̃ on d₀ + d degrees of freedom (at most the sum of all d, as limma).
    /// When var(e) does not exceed mean ψ′(d/2), d₀ is infinite and s̃² is the unweighted mean of the variances of all genes,
    /// as limma (the pooled variance when the genes have equal degrees of freedom).
    /// Variances below 10⁻⁵ of the median, among them zeros, are raised to that value when d₀ and s₀² are
    /// estimated, as limma does.
    /// <para>With <paramref name="meanVarianceTrend"/> (Law et al. 2014, Genome Biol 15:R29) ē is a regression spline of e on the
    /// mean log2 value A over all samples, so s₀² depends on A, and var(e) is the residual variance of that regression. The
    /// spline is a natural cubic one with 4 degrees of freedom, 3 for fewer than 30 genes and 2 (a line) for fewer than 6; its
    /// inner knots are quantiles of A. With an infinite d₀, s̃² = exp(ē). Fewer than 3 genes give no trend.</para>
    /// <para>With <paramref name="testAgainstThreshold"/> p = P(T &gt; (|β̂| − τ)/se) + P(T &gt; (|β̂| + τ)/se) with the same standard error
    /// and degrees of freedom (McCarthy &amp; Smyth 2009, Bioinformatics 25:765, section 2.2).</para>
    /// </remarks>
    /// <exception cref="ArgumentException">A value is not finite, a gene lacks values in a group, or no gene has a
    /// replicate.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The tested threshold is negative or not finite.</exception>
    public static IReadOnlyList<DifferentialExpression> FindDifferentiallyExpressedModerated(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0,
        bool meanVarianceTrend = false,
        bool testAgainstThreshold = false)
    {
        ArgumentNullException.ThrowIfNull(genes);
        FoldChangeAlternative alternative = testAgainstThreshold ? FoldChangeAlternative.GreaterAbsolute : FoldChangeAlternative.NotZero;
        RequireThreshold(log2FoldChangeThreshold, alternative);
        double testedThreshold = testAgainstThreshold ? log2FoldChangeThreshold : 0;
        var fits = genes.Select(g => FitTwoGroups(g.GeneId, g.Condition1, g.Condition2)).ToList();
        if (fits.Count == 0) return [];

        var (priorDf, priorVariance) = EstimateVariancePrior(
            fits.Where(f => f.Df > 0).Select(f => (f.Variance, f.Df, f.MeanValue)).ToList(), meanVarianceTrend);
        double pooledDf = fits.Sum(f => (double)f.Df);

        var tests = fits.Select(f =>
        {
            double variance = double.IsPositiveInfinity(priorDf)
                ? priorVariance(f.MeanValue)
                : (priorDf * priorVariance(f.MeanValue) + f.Df * f.Variance) / (priorDf + f.Df);
            double standardError = Math.Sqrt(variance * f.UnscaledVariance);
            double df = Math.Min(priorDf + f.Df, pooledDf);
            double UpperTail(double distance) => StatisticsHelper.StudentTCdf(-distance / standardError, df);
            double change = Math.Abs(f.Log2FoldChange);
            // Without any variance the distance is 0/0 or ±∞: the same limits as in the Welch test.
            double p = standardError == 0 && change == testedThreshold
                ? 1.0
                : UpperTail(change - testedThreshold) + UpperTail(change + testedThreshold);
            return (f.GeneId, f.Log2FoldChange, p);
        }).ToList();
        return SummarizeTests(tests, alpha, log2FoldChangeThreshold, alternative);
    }

    private static List<DifferentialExpression> SummarizeTests(
        List<(string GeneId, double Log2FoldChange, double PValue)> tests, double alpha, double log2FoldChangeThreshold,
        FoldChangeAlternative alternative = FoldChangeAlternative.NotZero)
    {
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(tests.Select(t => t.PValue).ToList(), ignoreNaN: true);
        return tests.Select((t, i) => new DifferentialExpression(
            GeneId: t.GeneId,
            Log2FoldChange: t.Log2FoldChange,
            PValue: t.PValue,
            AdjustedPValue: adjusted[i],
            IsSignificant: IsSignificant(t.Log2FoldChange, adjusted[i], alpha, log2FoldChangeThreshold, alternative),
            Regulation: RegulationOf(t.Log2FoldChange))).ToList();
    }

    private static string RegulationOf(double log2FoldChange) =>
        log2FoldChange switch { > 0 => "Upregulated", < 0 => "Downregulated", _ => "Unchanged" };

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

    private static (string GeneId, double Log2FoldChange, double MeanValue, double Variance, int Df, double UnscaledVariance)
        FitTwoGroups(string geneId, IReadOnlyList<double> group1, IReadOnlyList<double> group2)
    {
        if (group1 is null || group2 is null || group1.Count == 0 || group2.Count == 0)
            throw new ArgumentException($"Gene '{geneId}' has no value in one of the conditions.", nameof(group1));
        if (group1.Concat(group2).Any(v => !double.IsFinite(v)))
            throw new ArgumentException($"Gene '{geneId}' has a value that is not finite.", nameof(group1));

        int df = group1.Count + group2.Count - 2;
        double squares = group1.Count * StatisticsHelper.PopulationVariance(group1)
                         + group2.Count * StatisticsHelper.PopulationVariance(group2);
        return (geneId, StatisticsHelper.RMean(group2) - StatisticsHelper.RMean(group1),
            StatisticsHelper.RMean(group1.Concat(group2).ToArray()),
            df > 0 ? squares / df : 0, df, 1.0 / group1.Count + 1.0 / group2.Count);
    }

    // Smyth (2004), section 6.2; with a trend Law et al. (2014), "limma-trend". The prior variance is a function of the mean value.
    private static (double Df, Func<double, double> Variance) EstimateVariancePrior(
        IReadOnlyList<(double Variance, int Df, double MeanValue)> genes, bool withTrend)
    {
        const double SmallestRelativeVariance = 1e-5; // not in the paper; measured on the output of limma (Data/TranscriptomeAnalyzer.LICENSE.md)
        if (genes.Count == 0)
            throw new ArgumentException("No gene has a replicate, so no variance can be estimated.", nameof(genes));
        if (genes.Count == 1)
            return (0, _ => genes[0].Variance);

        double median = StatisticsHelper.Median(genes.Select(g => g.Variance).ToList());
        if (median == 0) median = 1; // as limma when more than half of the variances are zero

        double[] e = genes.Select(g => Math.Log(Math.Max(g.Variance, SmallestRelativeVariance * median))
                                       - StatisticsHelper.Digamma(g.Df / 2.0) + Math.Log(g.Df / 2.0)).ToArray();
        double samplingVariance = genes.Average(g => StatisticsHelper.Trigamma(g.Df / 2.0));
        double[] means = genes.Select(g => g.MeanValue).ToArray();
        // The degrees of freedom are not in the paper; they were found by comparison with the output of limma 3.58.1.
        int splineDf = genes.Count switch { >= 30 => 4, >= 6 => 3, >= 3 => 2, _ => 1 };
        if (withTrend && splineDf > 1 && NaturalCubicSpline.Fit(means, e, splineDf) is { DegreesOfFreedom: > 1 } trend)
        {
            double residual = e.Zip(means, (value, at) => Math.Pow(value - trend.Evaluate(at), 2)).Sum()
                              / (genes.Count - trend.DegreesOfFreedom);
            if (residual <= samplingVariance)
                return (double.PositiveInfinity, at => Math.Exp(trend.Evaluate(at)));

            double df = 2 * StatisticsHelper.TrigammaInverse(residual - samplingVariance);
            return (df, at => PriorVariance(trend.Evaluate(at), df));
        }

        double excess = StatisticsHelper.RSampleVariance(e) - samplingVariance;
        // All variances are then estimates of one common variance. limma takes their unweighted mean, whatever the degrees
        // of freedom of the genes (measured on the output of limma 3.58.1); with equal ones it is the pooled variance.
        if (excess <= 0)
        {
            double mean = genes.Average(g => Math.Max(g.Variance, SmallestRelativeVariance * median));
            return (double.PositiveInfinity, _ => mean);
        }

        double priorDf = 2 * StatisticsHelper.TrigammaInverse(excess);
        double common = PriorVariance(e.Average(), priorDf);
        return (priorDf, _ => common);

        static double PriorVariance(double meanLog, double df) =>
            Math.Exp(meanLog + StatisticsHelper.Digamma(df / 2) - Math.Log(df / 2));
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
        IReadOnlyList<string> LeadingEdge)
    {
        /// <summary>
        /// False discovery rate of GSEA (Subramanian et al. 2005): among the scores of the same sign, the fraction of null
        /// normalised scores of all gene sets at least as extreme as this one, divided by the fraction of observed ones; at
        /// most 1. NaN when <see cref="NormalizedEnrichmentScore"/> is NaN.
        /// </summary>
        public double FdrQValue { get; init; } = double.NaN;
    }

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
    /// permutation p-value, false discovery rate and leading edge of every gene set.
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
    /// with Benjamini-Hochberg as in fgsea (Korotkevich et al.). <see cref="GeneSetEnrichment.FdrQValue"/> is the q-value of
    /// GSEA itself (Appendix, "Multiple Hypothesis Testing"), which pools the normalised null scores of all gene sets tested:
    /// it needs many sets to be informative, can be 0, and need not rise with the p-value. Permuting genes ignores the
    /// correlation between genes, a limit of every pre-ranked analysis.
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

        double[][] nullScores = tested.Select(_ => new double[permutations]).ToArray();
        var random = new Random(seed);
        int[] permuted = Enumerable.Range(0, ranked.Count).ToArray();
        for (int iteration = 0; iteration < permutations; iteration++)
        {
            random.Shuffle(permuted);
            for (int s = 0; s < tested.Count; s++)
            {
                nullScores[s][iteration] =
                    RunningSumExtreme(steps, tested[s].Hits.Select(h => permuted[h]).Order().ToArray()).Score;
            }
        }

        double[] pValues = tested.Select((_, s) =>
        {
            double score = observed[s].Score;
            int sameSign = nullScores[s].Count(x => x >= 0 == score >= 0);
            int atLeastAsExtreme = nullScores[s]
                .Count(x => x >= 0 == score >= 0 && Math.Abs(x) >= Math.Abs(score) - ScoreRounding);
            return (1.0 + atLeastAsExtreme) / (1.0 + sameSign);
        }).ToArray();
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(pValues);
        double[] normalized = observed.Select((o, s) => NormalizeScores(nullScores[s], o.Score)).ToArray();
        double[] falseDiscoveryRates = GseaFalseDiscoveryRates(normalized, nullScores);
        return tested.Select((set, s) => new GeneSetEnrichment(
            set.PathwayId,
            set.PathwayName,
            set.Hits.Length,
            observed[s].Score,
            normalized[s],
            pValues[s],
            adjusted[s],
            set.Hits.Skip(observed[s].LeadingFrom).Take(observed[s].LeadingCount).Select(h => ranked[h].GeneId).ToList())
            { FdrQValue = falseDiscoveryRates[s] })
            .ToList();
    }

    // Divides the null scores of one gene set in place by the mean magnitude of those of the same sign, and returns the observed
    // score divided in the same way; NaN when no null score has its sign.
    private static double NormalizeScores(double[] nullScores, double observedScore)
    {
        double positive = MeanMagnitude(x => x >= 0), negative = MeanMagnitude(x => x < 0);
        double Normalize(double score) => score / (score >= 0 ? positive : negative);
        double observed = Normalize(observedScore);
        for (int i = 0; i < nullScores.Length; i++) nullScores[i] = Normalize(nullScores[i]);
        return observed;

        double MeanMagnitude(Func<double, bool> ofSign) =>
            nullScores.Where(ofSign).Select(Math.Abs).DefaultIfEmpty(double.NaN).Average();
    }

    /// <summary>
    /// FDR q-value of every normalised enrichment score (Subramanian et al. 2005, Appendix, "Multiple Hypothesis Testing", step 4).
    /// </summary>
    /// <param name="observed">Normalised score of every gene set.</param>
    /// <param name="nullScores">Normalised null scores of every gene set.</param>
    internal static double[] GseaFalseDiscoveryRates(double[] observed, double[][] nullScores)
    {
        var rates = new double[observed.Length];
        Array.Fill(rates, double.NaN);
        foreach (int sign in new[] { 1, -1 })
        {
            // Zero counts as positive, as in the p-value.
            bool ofSign(double score) => sign > 0 ? score >= 0 : score < 0;
            double[] magnitudes = observed.Where(ofSign).Select(Math.Abs).Order().ToArray();
            if (magnitudes.Length == 0) continue;

            // Index of the first of the ordered values that is not below the given one.
            int LowerBound(double value)
            {
                int low = 0, high = magnitudes.Length;
                while (low < high)
                {
                    int middle = (low + high) / 2;
                    if (magnitudes[middle] < value) low = middle + 1;
                    else high = middle;
                }

                return low;
            }

            // reached[k]: null scores at least as large as exactly the k smallest observed ones.
            var reached = new long[magnitudes.Length + 1];
            foreach (double score in nullScores.SelectMany(s => s).Where(ofSign))
                reached[LowerBound(Math.Abs(score) + ScoreRounding)]++;
            for (int k = magnitudes.Length - 1; k >= 0; k--) reached[k] += reached[k + 1];

            for (int s = 0; s < observed.Length; s++)
            {
                if (!ofSign(observed[s])) continue;
                int below = LowerBound(Math.Abs(observed[s]) - ScoreRounding);
                double nullFraction = reached[below + 1] / (double)reached[0];
                double observedFraction = (magnitudes.Length - below) / (double)magnitudes.Length;
                rates[s] = Math.Min(1, nullFraction / observedFraction);
            }
        }

        return rates;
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
    /// The inclusion form offers more positions to a read than the skipping form (e.g. two junctions against one), so the
    /// ratio of raw read counts overestimates Ψ; pass the effective lengths to correct for it. With only one of them the
    /// plain ratio is returned.
    /// PSI is the expression of inclusion isoforms as a fraction of the total (inclusion + exclusion).
    /// Source: BMC Bioinformatics 13(Suppl 6):S11 (Ψ = γ_i/(γ_i+γ_e)); SUPPA2 (Trincado et al. 2018);
    /// length-normalized form: Shen et al. (2014) rMATS, PNAS 111(51):E5593, ψ̂ = (I/l_I)/(I/l_I + S/l_S).
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">A read count or an effective length is negative, NaN or infinite.</exception>
    public static double CalculatePSI(
        double inclusionReads,
        double exclusionReads,
        double inclusionEffectiveLength = 0,
        double exclusionEffectiveLength = 0)
    {
        RequireNonNegativeFinite(inclusionReads, nameof(inclusionReads));
        RequireNonNegativeFinite(exclusionReads, nameof(exclusionReads));
        RequireNonNegativeFinite(inclusionEffectiveLength, nameof(inclusionEffectiveLength));
        RequireNonNegativeFinite(exclusionEffectiveLength, nameof(exclusionEffectiveLength));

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
    /// Detects the alternative-splicing events between the isoforms of each gene. Short form of
    /// <see cref="FindAlternativeSplicingEvents"/>, which documents the event definitions and also names the transcripts.
    /// </summary>
    /// <param name="isoforms">Transcript isoforms with their gene and inclusive exon coordinates. Null is treated as empty.</param>
    /// <returns>
    /// One <see cref="SplicingEvent"/> per event of a gene, ordered by position: every event of a pair of isoforms, and each
    /// event once even if several pairs show it. <c>InclusionLevel</c> is the PSI from the isoform expression (NaN when no
    /// isoform of the event is expressed); <c>DeltaPSI</c> is 0.
    /// </returns>
    public static IEnumerable<SplicingEvent> DetectAlternativeSplicing(
        IEnumerable<TranscriptIsoform> isoforms) =>
        FindAlternativeSplicingEvents(isoforms).Select(e => new SplicingEvent(
            e.GeneId, e.Type.ToString(), e.Start, e.End, e.InclusionLevel, DeltaPSI: 0));

    /// <summary>
    /// Calculates the PSI of skipped-exon events from raw read counts, I/(I + S). Events without reads are left out.
    /// </summary>
    /// <remarks>Not corrected for the length of the two forms; see the overload with effective lengths.</remarks>
    /// <exception cref="ArgumentOutOfRangeException">A read count is negative, NaN or infinite.</exception>
    public static IEnumerable<SplicingEvent> FindSkippedExonEvents(
        IEnumerable<(string GeneId, int ExonStart, int ExonEnd, double InclusionReads, double SkippingReads)> exonData)
    {
        ArgumentNullException.ThrowIfNull(exonData);
        return FindSkippedExonEvents(exonData.Select(e =>
            (e.GeneId, e.ExonStart, e.ExonEnd, e.InclusionReads, e.SkippingReads, 0.0, 0.0)));
    }

    /// <summary>
    /// Calculates the PSI of skipped-exon events from read counts and the effective lengths of the two forms (rMATS
    /// <c>IncFormLen</c>, <c>SkipFormLen</c>); see <see cref="CalculatePSI"/>. Events without reads are left out.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A read count or length is negative, NaN or infinite.</exception>
    public static IEnumerable<SplicingEvent> FindSkippedExonEvents(
        IEnumerable<(string GeneId, int ExonStart, int ExonEnd, double InclusionReads, double SkippingReads,
            double InclusionEffectiveLength, double SkippingEffectiveLength)> exonData)
    {
        ArgumentNullException.ThrowIfNull(exonData);
        return exonData
            .Select(e => new SplicingEvent(
                e.GeneId,
                nameof(SplicingEventType.SkippedExon),
                e.ExonStart,
                e.ExonEnd,
                CalculatePSI(e.InclusionReads, e.SkippingReads, e.InclusionEffectiveLength, e.SkippingEffectiveLength),
                DeltaPSI: 0)) // needs a second sample
            .Where(e => !double.IsNaN(e.InclusionLevel));
    }

    /// <summary>
    /// Selects the events whose PSI differs between two conditions by at least a threshold. This is an effect-size filter
    /// without a significance test; with replicates use <see cref="TestDifferentialSplicing"/>.
    /// </summary>
    /// <param name="splicingData">PSI of every event in the two conditions. Events with a NaN (undefined) PSI are left out.</param>
    /// <param name="deltaPsiThreshold">Smallest |PSI2 − PSI1| reported. Unchanged events are never reported.</param>
    /// <returns>"IncreasedInclusion" or "IncreasedSkipping" events with the PSI of condition 2 and ΔPSI = PSI2 − PSI1.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A PSI is outside [0, 1], or the threshold is negative or not finite.</exception>
    public static IEnumerable<SplicingEvent> DetectDifferentialSplicing(
        IEnumerable<(string GeneId, int Start, int End, double PSI_Condition1, double PSI_Condition2)> splicingData,
        double deltaPsiThreshold = 0.1)
    {
        ArgumentNullException.ThrowIfNull(splicingData);
        RequireNonNegativeFinite(deltaPsiThreshold, nameof(deltaPsiThreshold));
        return Select();

        IEnumerable<SplicingEvent> Select()
        {
            foreach (var (geneId, start, end, psi1, psi2) in splicingData)
            {
                RequirePsi(psi1, nameof(splicingData));
                RequirePsi(psi2, nameof(splicingData));
                double deltaPsi = psi2 - psi1;

                if (deltaPsi != 0 && Math.Abs(deltaPsi) >= deltaPsiThreshold)
                {
                    yield return new SplicingEvent(
                        GeneId: geneId,
                        EventType: deltaPsi > 0 ? "IncreasedInclusion" : "IncreasedSkipping",
                        Start: start,
                        End: end,
                        InclusionLevel: psi2,
                        DeltaPSI: deltaPsi);
                }
            }
        }
    }

    private static void RequirePsi(double psi, string parameterName)
    {
        // NaN is the undefined PSI of an event without reads.
        if (psi is < 0 or > 1)
            throw new ArgumentOutOfRangeException(parameterName, psi, "PSI must lie in [0, 1].");
    }

    #endregion

    #region Transcript Isoform Analysis

    /// <summary>
    /// Identifies the most expressed isoform of each gene and its share of the gene's expression (isoform fraction).
    /// </summary>
    /// <returns>One entry per gene. The first isoform given wins a tie; the share is 0 when the gene is not expressed, and the
    /// isoform is then arbitrary.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An expression value is negative, NaN or infinite.</exception>
    public static IEnumerable<(string GeneId, TranscriptIsoform DominantIsoform, double DominanceRatio)>
        FindDominantIsoforms(IEnumerable<TranscriptIsoform> isoforms)
    {
        ArgumentNullException.ThrowIfNull(isoforms);
        return isoforms.GroupBy(i => i.GeneId).Select(gene =>
        {
            foreach (var isoform in gene)
                RequireNonNegativeFinite(isoform.Expression, nameof(isoforms));

            var dominant = gene.MaxBy(i => i.Expression);
            double total = gene.Sum(i => i.Expression);
            return (gene.Key, dominant, total > 0 ? dominant.Expression / total : 0);
        });
    }

    /// <summary>
    /// Detects genes whose isoform usage shifts between two conditions: the fraction of the gene's expression rises by more than
    /// the threshold for one isoform and falls by more than it for another.
    /// </summary>
    /// <param name="isoformData">Isoforms with their expression in the two conditions.</param>
    /// <param name="switchThreshold">Smallest change of the isoform fraction (exclusive).</param>
    /// <returns>Per gene, the isoform with the largest fall, the one with the largest rise, and the sum of the two changes. The
    /// most expressed isoform need not change. Genes not expressed in both conditions are left out.</returns>
    /// <remarks>An effect-size filter on the difference in isoform fraction (dIF), without a significance test. With replicates
    /// use <see cref="TestIsoformSwitching"/>.</remarks>
    /// <exception cref="ArgumentOutOfRangeException">An expression value or the threshold is negative, NaN or infinite.</exception>
    public static IEnumerable<(string GeneId, string TranscriptId1, string TranscriptId2, double SwitchScore)>
        DetectIsoformSwitching(
            IEnumerable<(TranscriptIsoform Isoform, double Expression1, double Expression2)> isoformData,
            double switchThreshold = 0.3)
    {
        ArgumentNullException.ThrowIfNull(isoformData);
        RequireNonNegativeFinite(switchThreshold, nameof(switchThreshold));
        return Detect();

        IEnumerable<(string, string, string, double)> Detect()
        {
            foreach (var gene in isoformData.GroupBy(d => d.Isoform.GeneId))
            {
                foreach (var (_, expression1, expression2) in gene)
                {
                    RequireNonNegativeFinite(expression1, nameof(isoformData));
                    RequireNonNegativeFinite(expression2, nameof(isoformData));
                }

                double total1 = gene.Sum(i => i.Expression1);
                double total2 = gene.Sum(i => i.Expression2);
                if (total1 == 0 || total2 == 0)
                    continue;

                if (FindSwitch(gene.Select(i =>
                        (i.Isoform.TranscriptId, i.Expression2 / total2 - i.Expression1 / total1)), switchThreshold) is var (down, up))
                    yield return (gene.Key, down.TranscriptId, up.TranscriptId, up.UsageChange - down.UsageChange);
            }
        }
    }

    /// <summary>Result of the significance test of an isoform switch.</summary>
    /// <param name="GeneId">Gene identifier.</param>
    /// <param name="DecreasedTranscript">Isoform with the largest fall in usage from condition 1 to condition 2.</param>
    /// <param name="IncreasedTranscript">Isoform with the largest rise.</param>
    /// <param name="DecreasedUsageChange">Difference in isoform fraction (dIF) of the first, negative.</param>
    /// <param name="IncreasedUsageChange">dIF of the second, positive.</param>
    /// <param name="DecreasedPValue">p-value of the first isoform's change.</param>
    /// <param name="IncreasedPValue">p-value of the second isoform's change.</param>
    /// <param name="DecreasedAdjustedPValue">Benjamini-Hochberg adjusted over all isoforms of all genes.</param>
    /// <param name="IncreasedAdjustedPValue">Benjamini-Hochberg adjusted over all isoforms of all genes.</param>
    public readonly record struct IsoformSwitch(
        string GeneId,
        string DecreasedTranscript,
        string IncreasedTranscript,
        double DecreasedUsageChange,
        double IncreasedUsageChange,
        double DecreasedPValue,
        double IncreasedPValue,
        double DecreasedAdjustedPValue,
        double IncreasedAdjustedPValue)
    {
        /// <summary>Sum of the two changes, as in <see cref="DetectIsoformSwitching"/>.</summary>
        public double SwitchScore => IncreasedUsageChange - DecreasedUsageChange;
    }

    /// <summary>
    /// Finds isoform switches between two conditions with replicates and tests the change in usage of both isoforms.
    /// </summary>
    /// <param name="isoformData">Every isoform of every gene with its expression (e.g. TPM) in each replicate.</param>
    /// <param name="switchThreshold">Smallest change of the isoform fraction (exclusive).</param>
    /// <param name="window">See <see cref="TestDifferentialSplicing"/>.</param>
    /// <returns>The genes that <see cref="DetectIsoformSwitching"/> would report for the mean isoform fractions, whatever their
    /// p-values. Genes that are not expressed in some replicate are left out.</returns>
    /// <remarks>
    /// <para>The test is the differential transcript usage of SUPPA2 (Trincado et al. 2018, Genome Biology 19:40): the isoform
    /// fraction takes the place of the PSI, and the expression of the gene that of the event, in
    /// <see cref="TestDifferentialSplicing"/>. All isoforms given, those of genes without a switch or with a single isoform
    /// included, make up its null distribution, so pass the whole transcriptome. It is an empirical test that needs at least two
    /// replicates in one condition; otherwise the p-values are NaN.</para>
    /// <para>IsoformSwitchAnalyzeR (Vitting-Seerup &amp; Sandelin 2017) calls a switch when one isoform changes significantly by
    /// more than the cut-off (its default: q &lt; 0.05 and |dIF| &gt; 0.1) and another one compensates by as much in the
    /// opposite direction, so the smaller of the two adjusted p-values decides.</para>
    /// </remarks>
    /// <exception cref="ArgumentException">A condition has no replicate, or the isoforms of a gene differ in their number.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An expression value or the threshold is negative, NaN or infinite.</exception>
    public static IReadOnlyList<IsoformSwitch> TestIsoformSwitching(
        IEnumerable<(TranscriptIsoform Isoform, IReadOnlyList<double> Expression1, IReadOnlyList<double> Expression2)> isoformData,
        double switchThreshold = 0.3,
        int window = DefaultReplicateWindow)
    {
        ArgumentNullException.ThrowIfNull(isoformData);
        RequireNonNegativeFinite(switchThreshold, nameof(switchThreshold));

        var genes = isoformData.GroupBy(d => d.Isoform.GeneId).Select(g => (GeneId: g.Key, Isoforms: g.ToList())).ToList();
        var usage = new List<(string, IReadOnlyList<double>, IReadOnlyList<double>, IReadOnlyList<double>, IReadOnlyList<double>)>();
        foreach (var (geneId, isoforms) in genes)
        {
            double[] total1 = TotalExpression(geneId, isoforms.ConvertAll(i => i.Expression1), nameof(isoformData));
            double[] total2 = TotalExpression(geneId, isoforms.ConvertAll(i => i.Expression2), nameof(isoformData));
            foreach (var (isoform, expression1, expression2) in isoforms)
                usage.Add((isoform.TranscriptId, IsoformFractions(expression1, total1), total1,
                    IsoformFractions(expression2, total2), total2));
        }

        var tests = TestDifferentialSplicing(usage, window: window);
        var switches = new List<IsoformSwitch>();
        int first = 0;
        foreach (var (geneId, isoforms) in genes)
        {
            var results = tests.Skip(first).Take(isoforms.Count).ToList();
            first += isoforms.Count;
            if (!results.Exists(r => double.IsNaN(r.DeltaPSI))
                && FindSwitch(results.Select((r, i) => (i, r.DeltaPSI)), switchThreshold) is var (down, up))
            {
                var decreased = results[down.TranscriptId];
                var increased = results[up.TranscriptId];
                switches.Add(new IsoformSwitch(
                    geneId, decreased.EventId, increased.EventId, decreased.DeltaPSI, increased.DeltaPSI,
                    decreased.PValue, increased.PValue, decreased.AdjustedPValue, increased.AdjustedPValue));
            }
        }

        return switches;
    }

    private static ((TId TranscriptId, double UsageChange) Decreased, (TId TranscriptId, double UsageChange) Increased)?
        FindSwitch<TId>(IEnumerable<(TId TranscriptId, double UsageChange)> isoforms, double threshold)
    {
        var changes = isoforms.ToList();
        var increased = changes.MaxBy(c => c.UsageChange);
        var decreased = changes.MinBy(c => c.UsageChange);
        return increased.UsageChange > threshold && decreased.UsageChange < -threshold ? (decreased, increased) : null;
    }

    private static double[] TotalExpression(string geneId, List<IReadOnlyList<double>> isoforms, string parameterName)
    {
        if (isoforms.Exists(e => e is null || e.Count == 0 || e.Count != isoforms[0].Count))
            throw new ArgumentException(
                $"The isoforms of gene '{geneId}' need the same number of replicates, and at least one.", parameterName);
        foreach (double value in isoforms.SelectMany(e => e))
            RequireNonNegativeFinite(value, parameterName);
        return Enumerable.Range(0, isoforms[0].Count).Select(k => isoforms.Sum(e => e[k])).ToArray();
    }

    private static double[] IsoformFractions(IReadOnlyList<double> expression, double[] geneExpression) =>
        geneExpression.Select((total, k) => total > 0 ? Math.Min(1, expression[k] / total) : double.NaN).ToArray();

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
