using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Expression filter and aberrant events (ONCO-EXPR-001, OUTRIDER)

    /// <summary>
    /// Selects the genes that are expressed: FPKM above a cutoff in at least a given share of the samples (Brechtmann et al. 2018:
    /// FPKM &gt; 1 in 5 % of the samples), i.e. the matching quantile of the FPKM values (R type 7) exceeds the cutoff. Genes that
    /// <see cref="DetectAberrantExpression"/> refuses, with fewer than one read per 100 samples, are not selected either.
    /// </summary>
    /// <remarks>
    /// FPKM as in DESeq2 <c>fpkm(robust = TRUE)</c>: the number of reads of a sample is its size factor times the geometric mean
    /// of the read numbers of all samples.
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="counts">Raw read counts, one row per gene and one column per sample.</param>
    /// <param name="exonLengths">Total length of the merged exons of each gene, in bases.</param>
    /// <param name="fpkmCutoff">FPKM that must be exceeded.</param>
    /// <param name="sampleShare">Share of the samples, in [0, 1].</param>
    /// <returns>One value per gene: true = expressed.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Malformed counts, or not one positive length per gene.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The cutoff is negative or the share is not in [0, 1].</exception>
    public static IReadOnlyList<bool> SelectExpressedGenes(
        IReadOnlyList<string> genes, IReadOnlyList<IReadOnlyList<double>> counts, IReadOnlyList<int> exonLengths,
        double fpkmCutoff = 1.0, double sampleShare = 0.05)
    {
        ArgumentNullException.ThrowIfNull(exonLengths);
        double[][] k = ValidateReadCountMatrix(genes, counts);
        if (exonLengths.Count != k.Length || exonLengths.Any(static l => l <= 0))
        {
            throw new ArgumentException("Every gene needs a positive length.", nameof(exonLengths));
        }

        if (!(fpkmCutoff >= 0.0))
        {
            throw new ArgumentOutOfRangeException(nameof(fpkmCutoff), fpkmCutoff, "The cutoff must not be negative.");
        }

        if (!(sampleShare >= 0.0 && sampleShare <= 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(sampleShare), sampleShare, "The share must be in [0, 1].");
        }

        double[] sizeFactors = MedianOfRatiosSizeFactors(k);
        double[][] testable = Array.FindAll(k, static row => HasEnoughReads(row));
        double meanLogReads = sizeFactors.Select((_, i) => Math.Log(testable.Sum(row => row[i]))).Average();
        double[] reads = Array.ConvertAll(sizeFactors, s => s * Math.Exp(meanLogReads));
        return [.. k.Select((row, j) => HasEnoughReads(row) && StatisticsHelper.SampleQuantileType7(
            [.. row.Select((v, i) => TranscriptomeAnalyzer.CalculateFPKM(v, exonLengths[j], reads[i]))], 1.0 - sampleShare) > fpkmCutoff)];
    }

    /// <summary>
    /// Corrects the p-values of each sample within a set of genes of interest only, e.g. the disease genes that fit the
    /// phenotype of the person: Benjamini–Yekutieli over the genes of the set.
    /// </summary>
    /// <param name="result">Result of <see cref="DetectAberrantExpression"/>.</param>
    /// <param name="genesOfSample">Genes of interest of each sample; null = none. Unknown genes are ignored.</param>
    /// <returns>Adjusted p-values [gene][sample]; NaN for genes outside the set.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">There is not one entry per sample.</exception>
    public static IReadOnlyList<double[]> AdjustWithinGenesOfInterest(
        AberrantExpressionResult result, IReadOnlyList<IReadOnlyCollection<string>?> genesOfSample)
    {
        ArgumentNullException.ThrowIfNull(result);
        ArgumentNullException.ThrowIfNull(genesOfSample);
        int samples = result.SizeFactors.Count;
        if (genesOfSample.Count != samples)
        {
            throw new ArgumentException("One set of genes per sample is needed.", nameof(genesOfSample));
        }

        double[][] adjusted = [.. result.Genes.Select(_ => Enumerable.Repeat(double.NaN, samples).ToArray())];
        for (int i = 0; i < samples; i++)
        {
            HashSet<string> interest = [.. genesOfSample[i] ?? []];
            int[] rows = [.. Enumerable.Range(0, adjusted.Length).Where(j => interest.Contains(result.Genes[j]))];
            double[] corrected = StatisticsHelper.AdjustPValues(
                Array.ConvertAll(rows, j => result.PValues[j][i]), PAdjustMethod.BenjaminiYekutieli);
            for (int row = 0; row < rows.Length; row++)
            {
                adjusted[rows[row]][i] = corrected[row];
            }
        }

        return adjusted;
    }

    /// <summary>Aberrant expression of one gene in one sample.</summary>
    /// <param name="Gene">The gene.</param>
    /// <param name="Sample">Index of the sample.</param>
    /// <param name="PValue">Two-sided p-value.</param>
    /// <param name="AdjustedPValue">Adjusted p-value that was compared with the cutoff.</param>
    /// <param name="ZScore">Z-score; positive = overexpression.</param>
    /// <param name="Log2FoldChange">log2((k + 1)/(c + 1)).</param>
    /// <param name="Count">Read count.</param>
    /// <param name="NormalizedCount">
    /// Count divided by its expectation and multiplied by the geometric mean of the expectations of the gene (each at least 0.5).
    /// </param>
    public sealed record AberrantExpressionEvent(
        string Gene, int Sample, double PValue, double AdjustedPValue, double ZScore, double Log2FoldChange, double Count,
        double NormalizedCount);

    /// <summary>Lists the aberrant events of a result, the most significant first.</summary>
    /// <param name="result">Result of <see cref="DetectAberrantExpression"/>.</param>
    /// <param name="maximumFalseDiscoveryRate">Largest adjusted p-value; 0.05 in the paper.</param>
    /// <param name="minimumAbsoluteZScore">Smallest absolute z-score; 0 = no condition.</param>
    /// <param name="adjustedPValues">
    /// Adjusted p-values to use, e.g. from <see cref="AdjustWithinGenesOfInterest"/>; null = those of the result.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="result"/> is null.</exception>
    /// <exception cref="ArgumentException">The adjusted p-values do not have the shape of the result.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A cutoff is out of range.</exception>
    public static IReadOnlyList<AberrantExpressionEvent> FindAberrantEvents(
        AberrantExpressionResult result, double maximumFalseDiscoveryRate = 0.05, double minimumAbsoluteZScore = 0.0,
        IReadOnlyList<double[]>? adjustedPValues = null)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (!(maximumFalseDiscoveryRate >= 0.0 && maximumFalseDiscoveryRate <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(maximumFalseDiscoveryRate), maximumFalseDiscoveryRate, "The false discovery rate must be in [0, 1].");
        }

        if (!(minimumAbsoluteZScore >= 0.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(minimumAbsoluteZScore), minimumAbsoluteZScore, "The z-score cutoff must not be negative.");
        }

        IReadOnlyList<double[]> adjusted = adjustedPValues ?? result.AdjustedPValues;
        int samples = result.SizeFactors.Count;
        if (adjusted.Count != result.Genes.Count || adjusted.Any(row => row.Length != samples))
        {
            throw new ArgumentException("One adjusted p-value per gene and sample is needed.", nameof(adjustedPValues));
        }

        var events =
            from j in Enumerable.Range(0, result.Genes.Count)
            from i in Enumerable.Range(0, samples)
            where adjusted[j][i] <= maximumFalseDiscoveryRate && Math.Abs(result.ZScores[j][i]) >= minimumAbsoluteZScore
            select new AberrantExpressionEvent(
                result.Genes[j], i, result.PValues[j][i], adjusted[j][i], result.ZScores[j][i], result.Log2FoldChanges[j][i],
                result.Counts[j][i], NormalizedCount(result, j, i));
        return [.. events.OrderBy(static e => e.AdjustedPValue).ThenBy(static e => e.PValue)];
    }

    private static double NormalizedCount(AberrantExpressionResult result, int gene, int sample)
    {
        const double SmallestExpectation = 0.5;
        double[] expected = Array.ConvertAll(result.ControlledCounts[gene], static c => Math.Max(c, SmallestExpectation));
        return result.Counts[gene][sample] / expected[sample] * Math.Exp(expected.Average(Math.Log));
    }

    #endregion
}
