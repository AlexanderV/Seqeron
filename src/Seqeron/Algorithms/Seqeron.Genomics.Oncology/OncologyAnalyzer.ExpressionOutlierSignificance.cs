using System.Numerics;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Mutually exclusive outlier pairs (ONCO-EXPR-001, Bioconductor copa)

    /// <summary>Value that the Bioconductor <c>copa</c> package puts in place of a MAD of 0.</summary>
    public const double CopaZeroMadReplacement = 0.001;

    /// <summary>Settings of the search for gene pairs with mutually exclusive outliers; defaults of Bioconductor <c>copa()</c>.</summary>
    public sealed record CopaPairOptions
    {
        /// <summary>A sample is an outlier of a gene when its median-centred, MAD-scaled value is greater than this.</summary>
        public double OutlierCutoff { get; init; } = 5.0;

        /// <summary>Largest number of cancer samples in which both genes of a reported pair may be outliers.</summary>
        public int MaximumOverlap { get; init; }

        /// <summary>Largest number of normal samples in which a gene may be an outlier; genes above it are removed.</summary>
        public int MaximumNormalOutliers { get; init; }

        /// <summary>
        /// Genes are kept when their number of outlying cancer samples is at least this quantile (R type 7) of the numbers of
        /// all genes left by <see cref="MaximumNormalOutliers"/>.
        /// </summary>
        public double GenePercentile { get; init; } = 0.95;
    }

    /// <summary>A pair of genes whose outlying cancer samples do not overlap, or overlap little.</summary>
    /// <param name="Gene1">The gene that comes later in the input (first column of <c>copa</c>'s <c>ord.prs</c>).</param>
    /// <param name="Gene2">The gene that comes earlier in the input.</param>
    /// <param name="OutlierCount">Number of outlying cancer samples of both genes together.</param>
    /// <param name="UpperQuartileDifference">
    /// Sum over both genes of q75(cancer) − q75(normal) of the scaled expression; it orders pairs of equal count.
    /// </param>
    public readonly record struct CopaGenePair(
        string Gene1, string Gene2, int OutlierCount, double UpperQuartileDifference);

    /// <summary>Significance of the number of gene pairs with many mutually exclusive outliers (<c>copaPerm</c>).</summary>
    /// <param name="PairCounts">Per permutation, the number of pairs with at least the requested number of outliers.</param>
    /// <param name="PValue">Fraction of the permutations with at least the requested number of pairs.</param>
    /// <param name="FalseDiscoveryRate">
    /// Mean of <paramref name="PairCounts"/> divided by the requested number of pairs, as a fraction (<c>copaPerm</c> prints
    /// percent); it can exceed 1.
    /// </param>
    public sealed record CopaPairSignificance(IReadOnlyList<int> PairCounts, double PValue, double FalseDiscoveryRate);

    /// <summary>
    /// Finds pairs of genes with mutually exclusive outliers, the pattern of two genes that fuse with the same partner in
    /// different tumours (cancer outlier profile analysis; Tomlins et al. 2005; MacDonald &amp; Ghosh 2006, Bioinformatics
    /// 22:2950).
    /// </summary>
    /// <remarks>
    /// <para>As Bioconductor <c>copa()</c>: every gene is centred on its median and scaled by its MAD over all samples (a MAD of
    /// 0 becomes <see cref="CopaZeroMadReplacement"/>); genes with outliers in normal samples, and genes with fewer outlying
    /// cancer samples than the chosen quantile, are removed; the remaining pairs whose overlap is small enough are ordered by
    /// their number of outliers, then by <see cref="CopaGenePair.UpperQuartileDifference"/>.</para>
    /// <para>The number of pairs grows with the square of the number of kept genes.</para>
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample; finite.</param>
    /// <param name="isCancer">Class of each sample; both classes are needed.</param>
    /// <param name="options">Settings; null = the defaults of the package.</param>
    /// <returns>The pairs, most outliers first.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// Malformed matrix or classes; no gene passes the normal-sample filter; or the chosen quantile of the outlier counts is 0,
    /// so that the filter would keep every gene (an error in the package too: raise the percentile).
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static IReadOnlyList<CopaGenePair> FindMutuallyExclusiveOutlierPairs(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> isCancer,
        CopaPairOptions? options = null)
    {
        options ??= new CopaPairOptions();
        (int[] kept, double[][] scaled) = SelectCopaGenes(genes, expression, isCancer, options);
        ulong[][] outliers = OutlierSamples(scaled, isCancer, options.OutlierCutoff);
        int[] counts = Array.ConvertAll(outliers, CountBits);
        double[] quartileDifferences = Array.ConvertAll(
            scaled,
            row => StatisticsHelper.SampleQuantileType7(SelectClass(row, isCancer, cancer: true), 0.75)
                - StatisticsHelper.SampleQuantileType7(SelectClass(row, isCancer, cancer: false), 0.75));

        var pairs = new List<CopaGenePair>();
        for (int j = 0; j < kept.Length; j++)
        {
            for (int i = j + 1; i < kept.Length; i++)
            {
                if (CountCommonBits(outliers[i], outliers[j]) <= options.MaximumOverlap)
                {
                    pairs.Add(new CopaGenePair(
                        genes[kept[i]], genes[kept[j]], counts[i] + counts[j], quartileDifferences[j] + quartileDifferences[i]));
                }
            }
        }

        // Stable, like R order(..., decreasing = TRUE).
        return [.. pairs.OrderByDescending(static p => p.OutlierCount).ThenByDescending(static p => p.UpperQuartileDifference)];
    }

    /// <summary>
    /// Assesses by permutation of the sample classes whether <paramref name="pairCount"/> gene pairs with at least
    /// <paramref name="minimumOutliers"/> mutually exclusive outliers can be expected by chance (Bioconductor
    /// <c>copaPerm</c>).
    /// </summary>
    /// <remarks>
    /// As in the package the genes are filtered once, with the observed classes, and only the outliers are counted again. The
    /// filter removes genes with outliers in normal samples, so the permuted counts are not free of the selection.
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample; finite.</param>
    /// <param name="isCancer">Observed class of each sample.</param>
    /// <param name="minimumOutliers">Number of outliers to test for (<c>outlier.num</c>).</param>
    /// <param name="pairCount">Number of gene pairs to test for (<c>gene.pairs</c>), normally the observed number.</param>
    /// <param name="permutations">Permuted classes, e.g. from <see cref="CreateClassPermutations"/>; the package advises 500–1000.</param>
    /// <param name="options">Settings; null = the defaults of the package.</param>
    /// <returns>Counts per permutation, p-value and FDR.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">As <see cref="FindMutuallyExclusiveOutlierPairs"/>, or malformed permutations.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range, or <paramref name="pairCount"/> &lt; 1.</exception>
    public static CopaPairSignificance AssessMutuallyExclusiveOutlierPairs(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> isCancer,
        int minimumOutliers,
        int pairCount,
        IReadOnlyList<IReadOnlyList<bool>> permutations,
        CopaPairOptions? options = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(pairCount, 1);
        options ??= new CopaPairOptions();
        (_, double[][] scaled) = SelectCopaGenes(genes, expression, isCancer, options);
        ValidatePermutations(permutations, isCancer);

        var pairCounts = new int[permutations.Count];
        for (int b = 0; b < pairCounts.Length; b++)
        {
            ulong[][] outliers = OutlierSamples(scaled, permutations[b], options.OutlierCutoff);
            int[] counts = Array.ConvertAll(outliers, CountBits);
            for (int i = 1; i < outliers.Length; i++)
            {
                for (int j = 0; j < i; j++)
                {
                    if (counts[i] + counts[j] >= minimumOutliers
                        && CountCommonBits(outliers[i], outliers[j]) <= options.MaximumOverlap)
                    {
                        pairCounts[b]++;
                    }
                }
            }
        }

        return new CopaPairSignificance(
            pairCounts, pairCounts.Count(c => c >= pairCount) / (double)pairCounts.Length, pairCounts.Average() / pairCount);
    }

    /// <summary>
    /// Random permutations of the sample classes, the same as <c>set.seed(seed)</c> followed by one <c>sample(cl)</c> per
    /// permutation in R ≥ 3.6 (<c>perm.mat</c> of Bioconductor <c>copa</c>).
    /// </summary>
    /// <param name="isCancer">Observed class of each sample.</param>
    /// <param name="count">Number of permutations (≥ 1).</param>
    /// <param name="seed">Seed of the generator.</param>
    /// <returns>One class vector per permutation.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="isCancer"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="count"/> &lt; 1.</exception>
    public static IReadOnlyList<bool[]> CreateClassPermutations(IReadOnlyList<bool> isCancer, int count, int seed)
    {
        ArgumentNullException.ThrowIfNull(isCancer);
        ArgumentOutOfRangeException.ThrowIfLessThan(count, 1);
        var random = new RDefaultRandom(seed);
        return [.. Enumerable.Range(0, count).Select(_ => Array.ConvertAll(
            random.SampleWithoutReplacement(isCancer.Count, isCancer.Count), i => isCancer[i]))];
    }

    // do.copaFilter of the package: rows kept, and their scaled expression.
    private static (int[] Kept, double[][] Scaled) SelectCopaGenes(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> isCancer,
        CopaPairOptions options)
    {
        ArgumentNullException.ThrowIfNull(isCancer);
        ValidateClasses(genes, expression, isCancer, nameof(isCancer), minimumSamples: 2);
        if (!double.IsFinite(options.OutlierCutoff) || options.MaximumOverlap < 0 || options.MaximumNormalOutliers < 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), options, "The cutoff must be finite and the numbers of samples must not be negative.");
        }

        ValidatePercentile(options.GenePercentile, nameof(options));
        var candidates = new List<(int Row, double[] Scaled, int Outliers)>();
        for (int g = 0; g < genes.Count; g++)
        {
            TryStandardizeByMedian([.. expression[g]], CopaZeroMadReplacement, out double[] scaled);
            if (SelectClass(scaled, isCancer, cancer: false).Count(v => v > options.OutlierCutoff) <= options.MaximumNormalOutliers)
            {
                candidates.Add((g, scaled, SelectClass(scaled, isCancer, cancer: true).Count(v => v > options.OutlierCutoff)));
            }
        }

        if (candidates.Count == 0)
        {
            throw new ArgumentException("Every gene has too many outliers in the normal samples.", nameof(expression));
        }

        double minimum = StatisticsHelper.SampleQuantileType7(
            candidates.ConvertAll(static c => (double)c.Outliers), options.GenePercentile);
        if (!(minimum > 0.0))
        {
            throw new ArgumentException(
                $"The {options.GenePercentile} quantile of the numbers of outliers is 0; raise GenePercentile.", nameof(options));
        }

        candidates.RemoveAll(c => c.Outliers < minimum);
        return ([.. candidates.Select(static c => c.Row)], [.. candidates.Select(static c => c.Scaled)]);
    }

    // Per gene, the cancer samples above the cutoff as a bit set.
    private static ulong[][] OutlierSamples(double[][] scaled, IReadOnlyList<bool> isCancer, double cutoff) =>
        Array.ConvertAll(scaled, row =>
        {
            var bits = new ulong[(row.Length + 63) / 64];
            for (int s = 0; s < row.Length; s++)
            {
                if (isCancer[s] && row[s] > cutoff)
                {
                    bits[s / 64] |= 1UL << (s % 64);
                }
            }

            return bits;
        });

    private static int CountBits(ulong[] bits) => CountCommonBits(bits, bits);

    private static int CountCommonBits(ulong[] a, ulong[] b)
    {
        int count = 0;
        for (int i = 0; i < a.Length; i++)
        {
            count += BitOperations.PopCount(a[i] & b[i]);
        }

        return count;
    }

    private static double[] SelectClass(double[] row, IReadOnlyList<bool> isCancer, bool cancer) =>
        [.. row.Where((_, s) => isCancer[s] == cancer)];

    private static int ValidateClasses(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> classes,
        string name,
        int minimumSamples)
    {
        int samples = ValidateExpressionMatrix(genes, expression, minimumSamples);
        return classes.Count == samples && classes.Contains(true) && classes.Contains(false)
            ? samples
            : throw new ArgumentException("One class per sample and at least one sample of each class are required.", name);
    }

    private static void ValidatePermutations(IReadOnlyList<IReadOnlyList<bool>> permutations, IReadOnlyList<bool> isCancer)
    {
        ArgumentNullException.ThrowIfNull(permutations);
        int cancers = isCancer.Count(static c => c);
        if (permutations.Count == 0
            || permutations.Any(p => p is null || p.Count != isCancer.Count || p.Count(static c => c) != cancers))
        {
            throw new ArgumentException(
                "At least one permutation is required, each with the class sizes of the observed classes.", nameof(permutations));
        }
    }

    #endregion

    #region Permutation significance of COPA, OS, ORT and MOST (ONCO-EXPR-001)

    /// <summary>Cancer outlier statistic of one gene.</summary>
    public enum CancerOutlierStatistic
    {
        /// <summary><see cref="CalculateCopaScore"/>.</summary>
        Copa,

        /// <summary><see cref="CalculateOutlierSum"/>.</summary>
        OutlierSum,

        /// <summary><see cref="CalculateOutlierRobustT"/>.</summary>
        OutlierRobustT,

        /// <summary><see cref="CalculateMaximumOrderedSubsetT"/>.</summary>
        MaximumOrderedSubsetT,
    }

    /// <summary>Cancer outlier statistic of a gene with its permutation significance. All values are NaN for a scale of 0.</summary>
    /// <param name="Gene">The gene.</param>
    /// <param name="Statistic">The statistic for the observed classes.</param>
    /// <param name="PValue">Gene-specific p-value: fraction of the gene's permuted statistics at least as extreme.</param>
    /// <param name="PooledPValue">Fraction of the permuted statistics of all genes at least as extreme.</param>
    /// <param name="FalseDiscoveryRate">
    /// Smallest estimated FDR of a gene list that contains this gene: Benjamini–Hochberg over the pooled p-values, i.e. the
    /// mean number of genes per permutation at least as extreme divided by the observed number.
    /// </param>
    public readonly record struct OutlierSignificance(
        string Gene, double Statistic, double PValue, double PooledPValue, double FalseDiscoveryRate);

    /// <summary>
    /// Cancer outlier statistic of every gene with p-values and false discovery rate from permuted sample classes.
    /// </summary>
    /// <remarks>
    /// <para>The FDR is that of SAM (Tusher et al. 2001, PNAS 98:5116), the procedure with which Tibshirani &amp; Hastie 2007
    /// (section 4) and Lian 2008 assess the outlier sum and MOST: the average number of genes beyond the threshold over the
    /// permutations, divided by the number observed. Written with pooled p-values (Storey &amp; Tibshirani 2003, PNAS
    /// 100:9440, remark C) it is their Benjamini–Hochberg adjustment. The proportion of unchanged genes is taken as 1; for
    /// Storey's estimate pass the pooled p-values to <see cref="StatisticsHelper.StoreyQValues"/>.</para>
    /// <para>As in Bioconductor <c>qvalue::empPvals</c> a p-value is not smaller than one over the number of permuted
    /// statistics. Equal statistics count as at least as extreme; this matters for OS and ORT, which are 0 for many genes.</para>
    /// </remarks>
    /// <param name="genes">Gene of each row; unique.</param>
    /// <param name="expression">Expression, one row per gene and one column per sample; finite.</param>
    /// <param name="isCancer">Observed class of each sample; both classes are needed.</param>
    /// <param name="statistic">The statistic.</param>
    /// <param name="permutations">Permuted classes, e.g. from <see cref="CreateClassPermutations"/>.</param>
    /// <param name="direction">Direction of the outliers looked for.</param>
    /// <param name="copaPercentile">
    /// COPA percentile r for over-expression; with <see cref="ExpressionDirection.Under"/> 1 − r is used.
    /// </param>
    /// <param name="zeroMadReplacement">Value in place of a MAD of 0 for COPA and OS; 0 = the gene is NaN.</param>
    /// <returns>One result per gene, in input order.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Malformed matrix, classes or permutations.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An unknown statistic, a percentile or replacement out of range.</exception>
    public static IReadOnlyList<OutlierSignificance> CalculateOutlierSignificance(
        IReadOnlyList<string> genes,
        IReadOnlyList<IReadOnlyList<double>> expression,
        IReadOnlyList<bool> isCancer,
        CancerOutlierStatistic statistic,
        IReadOnlyList<IReadOnlyList<bool>> permutations,
        ExpressionDirection direction = ExpressionDirection.Over,
        double copaPercentile = DefaultCopaPercentile,
        double zeroMadReplacement = 0.0)
    {
        ArgumentNullException.ThrowIfNull(isCancer);
        ValidateClasses(genes, expression, isCancer, nameof(isCancer), minimumSamples: 2);
        ValidatePermutations(permutations, isCancer);
        ValidatePercentile(copaPercentile, nameof(copaPercentile));
        if (!Enum.IsDefined(statistic))
        {
            throw new ArgumentOutOfRangeException(nameof(statistic), statistic, "Unknown statistic.");
        }

        // MOST is positive for outliers in either direction; the other statistics of low outliers are negative.
        double sign = direction == ExpressionDirection.Under && statistic != CancerOutlierStatistic.MaximumOrderedSubsetT ? -1.0 : 1.0;
        (double Mean, double Deviation)[] moments = statistic == CancerOutlierStatistic.MaximumOrderedSubsetT
            ? TopNormalSumMoments(isCancer.Count(static c => c))
            : [];
        var observed = new double[genes.Count];
        var permuted = new double[genes.Count][];
        for (int g = 0; g < genes.Count; g++)
        {
            double[] row = [.. expression[g]];
            Func<IReadOnlyList<bool>, double> evaluate = CreateOutlierEvaluator(
                row, statistic, direction, direction == ExpressionDirection.Over ? copaPercentile : 1.0 - copaPercentile,
                zeroMadReplacement, moments);
            observed[g] = evaluate(isCancer);
            permuted[g] = double.IsNaN(observed[g])
                ? []
                : [.. permutations.Select(p => sign * evaluate(p)).Where(static v => !double.IsNaN(v)).Order()];
        }

        double[] pooled = [.. permuted.SelectMany(static v => v).Order()];
        int[] tested = [.. Enumerable.Range(0, genes.Count).Where(g => permuted[g].Length > 0)];
        double[] pooledPValues = Array.ConvertAll(tested, g => EmpiricalPValue(pooled, sign * observed[g]));
        double[] falseDiscoveryRates = StatisticsHelper.BenjaminiHochbergAdjust(pooledPValues);

        var results = Array.ConvertAll(
            [.. genes], static g => new OutlierSignificance(g, double.NaN, double.NaN, double.NaN, double.NaN));
        for (int i = 0; i < tested.Length; i++)
        {
            int g = tested[i];
            results[g] = new OutlierSignificance(
                genes[g], observed[g], EmpiricalPValue(permuted[g], sign * observed[g]), pooledPValues[i], falseDiscoveryRates[i]);
        }

        return results;
    }

    // Statistic of one gene as a function of the classes. The scaling of COPA and OS uses all samples, so it is done once.
    private static Func<IReadOnlyList<bool>, double> CreateOutlierEvaluator(
        double[] row,
        CancerOutlierStatistic statistic,
        ExpressionDirection direction,
        double percentile,
        double zeroMadReplacement,
        (double Mean, double Deviation)[] moments)
    {
        switch (statistic)
        {
            case CancerOutlierStatistic.OutlierRobustT:
                return classes => CalculateOutlierRobustT(
                    SelectClass(row, classes, cancer: false), SelectClass(row, classes, cancer: true), direction);
            case CancerOutlierStatistic.MaximumOrderedSubsetT:
                return classes => MaximumOrderedSubsetT(
                    SelectClass(row, classes, cancer: false), SelectClass(row, classes, cancer: true), direction, moments);
            default:
                if (!TryStandardizeByMedian(row, zeroMadReplacement, out double[] scaled))
                {
                    return static _ => double.NaN;
                }

                return statistic == CancerOutlierStatistic.Copa
                    ? classes => StatisticsHelper.SampleQuantileType7(SelectClass(scaled, classes, cancer: true), percentile)
                    : classes => SelectOutliers(SelectClass(scaled, classes, cancer: true), scaled, direction).Sum();
        }
    }

    // Fraction of the ascending null values that are >= the value, not below 1/n (Bioconductor qvalue::empPvals). Equal
    // statistics of different sample sets can differ by rounding, hence the tolerance.
    private static double EmpiricalPValue(double[] sortedNull, double value)
    {
        const double RelativeTolerance = 1e-10;
        value -= RelativeTolerance * Math.Max(1.0, Math.Abs(value));
        int low = 0, high = sortedNull.Length;
        while (low < high)
        {
            int middle = (low + high) / 2;
            if (sortedNull[middle] >= value)
            {
                high = middle;
            }
            else
            {
                low = middle + 1;
            }
        }

        return Math.Max(sortedNull.Length - low, 1) / (double)sortedNull.Length;
    }

    #endregion
}
