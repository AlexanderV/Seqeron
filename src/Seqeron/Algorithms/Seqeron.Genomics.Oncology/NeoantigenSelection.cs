using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Expression filtering and weighting of neoantigen candidates as run by pVACtools 7.1.1 (NEO-EXPR-001, gap-analysis item 54):
/// the coverage / RNA-VAF / expression filter, allele expression (gene expression x RNA VAF), the allele-expression cutoff,
/// the tumour-purity clonal VAF, the expression tiers (Pass / Subclonal / LowExpr / NoExpr / Poor), the expression-plus-binding
/// rank-sum order and the median / lowest top-score scheme. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Sources: pVACtools 7.1.1 (coverage_filter.py, filter.py, aggregate_all_epitopes.py, update_tiers.py, sort.py,
/// run_argument_parser.py, output_parser.py; BSD-3-Clause-Clear, https://github.com/griffithlab/pVACtools/tree/v7.1.1);
/// Hundal J et al. (2020) Cancer Immunol Res 8(3):409-420, https://doi.org/10.1158/2326-6066.CIR-19-0401;
/// Wells DK et al. (2020) Cell 183(3):818-834, https://doi.org/10.1016/j.cell.2020.09.015;
/// Wagner GP, Kin K, Lynch VJ (2012) Theory Biosci 131(4):281-285, https://doi.org/10.1007/s12064-012-0162-3 (TPM).
/// The unit works on caller-supplied values (expression in the caller's unit, TPM recommended); it neither quantifies expression
/// from reads nor maps a variant to its gene or transcript, and the cutoffs are heuristics that the sources call suggestions.
/// Missing values are <c>null</c> (pVACtools <c>NA</c>); an NA never filters a candidate.
/// </remarks>
public static class NeoantigenExpression
{
    /// <summary>coverage_filter.py <c>--normal-cov</c> (inclusive minimum).</summary>
    public const int DefaultNormalDepth = 5;

    /// <summary>coverage_filter.py <c>--tdna-cov</c> (inclusive minimum).</summary>
    public const int DefaultTumorDnaDepth = 10;

    /// <summary>coverage_filter.py <c>--trna-cov</c> (inclusive minimum).</summary>
    public const int DefaultTumorRnaDepth = 10;

    /// <summary>coverage_filter.py <c>--normal-vaf</c> (inclusive maximum).</summary>
    public const double DefaultNormalVaf = 0.02;

    /// <summary>coverage_filter.py <c>--tdna-vaf</c> (inclusive minimum).</summary>
    public const double DefaultTumorDnaVaf = 0.25;

    /// <summary>coverage_filter.py <c>--trna-vaf</c> (inclusive minimum).</summary>
    public const double DefaultTumorRnaVaf = 0.25;

    /// <summary>coverage_filter.py <c>--expn-val</c> for gene and transcript expression (inclusive minimum).</summary>
    public const double DefaultExpressionCutoff = 1.0;

    /// <summary>update_tiers.py: <c>allele_expr_threshold = trna_vaf * expn_val * 10</c>.</summary>
    public const double AlleleExpressionCutoffFactor = 10.0;

    /// <summary>Wells 2020: a tumour transcript is abundant when its abundance is greater than 33 TPM.</summary>
    public const double WellsAbundantTpm = 33.0;

    private const double ClonalVafCeiling = 0.6;   // aggregate_all_epitopes.py calculate_clonal_vaf
    private const double ClonalVafCap = 0.5;
    private const double PurityClonalFactor = 0.5;
    private const int AlleleExpressionDecimals = 3;

    /// <summary>One candidate's read support; <c>null</c> = NA. +Infinity is accepted (pVACtools replaces <c>inf</c> by <c>sys.maxsize</c>).</summary>
    public readonly record struct ReadSupport(
        int? NormalDepth, double? NormalVaf, int? TumorDnaDepth, double? TumorDnaVaf,
        int? TumorRnaDepth, double? TumorRnaVaf, double? GeneExpression, double? TranscriptExpression);

    /// <summary>The eight criteria of the pVACseq coverage filter, in the order of coverage_filter.py.</summary>
    public enum CoverageCriterion
    {
        /// <summary>Normal Depth &gt;= cutoff.</summary>
        NormalDepth,
        /// <summary>Normal VAF &lt;= cutoff.</summary>
        NormalVaf,
        /// <summary>Tumor DNA Depth &gt;= cutoff.</summary>
        TumorDnaDepth,
        /// <summary>Tumor DNA VAF &gt;= cutoff.</summary>
        TumorDnaVaf,
        /// <summary>Tumor RNA Depth &gt;= cutoff.</summary>
        TumorRnaDepth,
        /// <summary>Tumor RNA VAF &gt;= cutoff.</summary>
        TumorRnaVaf,
        /// <summary>Gene Expression &gt;= cutoff.</summary>
        GeneExpression,
        /// <summary>Transcript Expression &gt;= cutoff.</summary>
        TranscriptExpression,
    }

    /// <summary>Cutoffs of the coverage filter (defaults = pVACtools 7.1.1). All comparisons are inclusive, as in the code.</summary>
    public sealed record CoverageFilterOptions
    {
        /// <summary>Minimum normal depth.</summary>
        public int NormalDepth { get; init; } = DefaultNormalDepth;
        /// <summary>Maximum normal VAF.</summary>
        public double NormalVaf { get; init; } = DefaultNormalVaf;
        /// <summary>Minimum tumour DNA depth.</summary>
        public int TumorDnaDepth { get; init; } = DefaultTumorDnaDepth;
        /// <summary>Minimum tumour DNA VAF.</summary>
        public double TumorDnaVaf { get; init; } = DefaultTumorDnaVaf;
        /// <summary>Minimum tumour RNA depth.</summary>
        public int TumorRnaDepth { get; init; } = DefaultTumorRnaDepth;
        /// <summary>Minimum tumour RNA VAF.</summary>
        public double TumorRnaVaf { get; init; } = DefaultTumorRnaVaf;
        /// <summary>Minimum gene and transcript expression.</summary>
        public double ExpressionCutoff { get; init; } = DefaultExpressionCutoff;
    }

    /// <summary>
    /// pVACseq coverage filter (coverage_filter.py + filter.py): <c>false</c> iff some non-NA value violates its cutoff
    /// (inclusive). +Infinity passes the lower bounds and fails the NormalVaf upper bound. Research-grade, alpha, not for
    /// clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A value or cutoff is NaN or negative.</exception>
    public static bool PassesCoverageFilter(ReadSupport support, CoverageFilterOptions? options = null)
        => GetFailedCriteria(support, options).Count == 0;

    /// <summary>The violated criteria of <see cref="PassesCoverageFilter"/>, in <see cref="CoverageCriterion"/> order (empty when kept).
    /// Research-grade, alpha, not for clinical or diagnostic use.</summary>
    /// <exception cref="ArgumentOutOfRangeException">A value or cutoff is NaN or negative.</exception>
    public static IReadOnlyList<CoverageCriterion> GetFailedCriteria(ReadSupport support, CoverageFilterOptions? options = null)
    {
        options ??= new CoverageFilterOptions();
        RequireNonNegative(options.NormalDepth, nameof(options.NormalDepth));
        RequireNonNegative(options.NormalVaf, nameof(options.NormalVaf));
        RequireNonNegative(options.TumorDnaDepth, nameof(options.TumorDnaDepth));
        RequireNonNegative(options.TumorDnaVaf, nameof(options.TumorDnaVaf));
        RequireNonNegative(options.TumorRnaDepth, nameof(options.TumorRnaDepth));
        RequireNonNegative(options.TumorRnaVaf, nameof(options.TumorRnaVaf));
        RequireNonNegative(options.ExpressionCutoff, nameof(options.ExpressionCutoff));
        RequireNonNegative(support.NormalDepth, nameof(support.NormalDepth));
        RequireNonNegative(support.NormalVaf, nameof(support.NormalVaf));
        RequireNonNegative(support.TumorDnaDepth, nameof(support.TumorDnaDepth));
        RequireNonNegative(support.TumorDnaVaf, nameof(support.TumorDnaVaf));
        RequireNonNegative(support.TumorRnaDepth, nameof(support.TumorRnaDepth));
        RequireNonNegative(support.TumorRnaVaf, nameof(support.TumorRnaVaf));
        RequireNonNegative(support.GeneExpression, nameof(support.GeneExpression));
        RequireNonNegative(support.TranscriptExpression, nameof(support.TranscriptExpression));

        var failed = new List<CoverageCriterion>();
        if (support.NormalDepth < options.NormalDepth) failed.Add(CoverageCriterion.NormalDepth);
        if (support.NormalVaf > options.NormalVaf) failed.Add(CoverageCriterion.NormalVaf);
        if (support.TumorDnaDepth < options.TumorDnaDepth) failed.Add(CoverageCriterion.TumorDnaDepth);
        if (support.TumorDnaVaf < options.TumorDnaVaf) failed.Add(CoverageCriterion.TumorDnaVaf);
        if (support.TumorRnaDepth < options.TumorRnaDepth) failed.Add(CoverageCriterion.TumorRnaDepth);
        if (support.TumorRnaVaf < options.TumorRnaVaf) failed.Add(CoverageCriterion.TumorRnaVaf);
        if (support.GeneExpression < options.ExpressionCutoff) failed.Add(CoverageCriterion.GeneExpression);
        if (support.TranscriptExpression < options.ExpressionCutoff) failed.Add(CoverageCriterion.TranscriptExpression);
        return failed;
    }

    /// <summary>
    /// Allele expression = <c>round(geneExpression x rnaVaf, 3)</c> (aggregate_all_epitopes.py <c>calculate_allele_expr</c>);
    /// <c>null</c> if either input is <c>null</c>. Rounding is exact on the binary value, half to even, as Python's
    /// <c>round</c>. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Expression is negative or not finite, or the VAF is outside [0, 1].</exception>
    public static double? CalculateAlleleExpression(double? geneExpression, double? rnaVaf)
    {
        if (geneExpression is double g && (!double.IsFinite(g) || g < 0))
            throw new ArgumentOutOfRangeException(nameof(geneExpression), geneExpression, "Expression must be finite and non-negative.");
        if (rnaVaf is double v && !(v >= 0 && v <= 1))
            throw new ArgumentOutOfRangeException(nameof(rnaVaf), rnaVaf, "VAF must be in [0, 1].");
        if (geneExpression is null || rnaVaf is null)
            return null;
        return RoundHalfEvenExact(geneExpression.Value * rnaVaf.Value, AlleleExpressionDecimals);
    }

    /// <summary>
    /// Allele-expression cutoff of update_tiers.py: <c>rnaVafCutoff x expressionCutoff x 10</c> (2.5 for the defaults).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A cutoff is NaN or negative.</exception>
    public static double GetAlleleExpressionCutoff(double rnaVafCutoff = DefaultTumorRnaVaf, double expressionCutoff = DefaultExpressionCutoff)
    {
        RequireNonNegative(rnaVafCutoff, nameof(rnaVafCutoff));
        RequireNonNegative(expressionCutoff, nameof(expressionCutoff));
        return rnaVafCutoff * expressionCutoff * AlleleExpressionCutoffFactor;
    }

    /// <summary>
    /// Clonal VAF of aggregate_all_epitopes.py <c>calculate_clonal_vaf</c>: <c>purity x 0.5</c> when a purity is given; otherwise the
    /// largest unique tumour DNA VAF below 0.6 (assumed copy-number neutral) capped at 0.5, or 0.6 if there is none.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="tumorDnaVafs"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Purity or a VAF is outside [0, 1] or NaN.</exception>
    public static double EstimateClonalVaf(double? tumorPurity, IEnumerable<double> tumorDnaVafs)
    {
        ArgumentNullException.ThrowIfNull(tumorDnaVafs);
        if (tumorPurity is double p && !(p >= 0 && p <= 1))
            throw new ArgumentOutOfRangeException(nameof(tumorPurity), tumorPurity, "Tumour purity must be in [0, 1].");
        double best = double.NegativeInfinity;
        foreach (double vaf in tumorDnaVafs)
        {
            if (!(vaf >= 0 && vaf <= 1))
                throw new ArgumentOutOfRangeException(nameof(tumorDnaVafs), vaf, "Every tumour DNA VAF must be in [0, 1].");
            if (vaf < ClonalVafCeiling && vaf > best) best = vaf;
        }
        if (tumorPurity is double purity)
            return purity * PurityClonalFactor;
        return double.IsNegativeInfinity(best) ? ClonalVafCeiling : Math.Min(best, ClonalVafCap);
    }

    /// <summary>
    /// Subclonal threshold <c>clonalVaf / 2</c>: a candidate with tumour DNA VAF strictly below it is subclonal.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The clonal VAF is outside [0, 1] or NaN.</exception>
    public static double GetSubclonalVafThreshold(double clonalVaf)
    {
        if (!(clonalVaf >= 0 && clonalVaf <= 1))
            throw new ArgumentOutOfRangeException(nameof(clonalVaf), clonalVaf, "Clonal VAF must be in [0, 1].");
        return clonalVaf / 2;
    }

    /// <summary>Expression tiers of update_tiers.py (the expression part of <c>get_tier</c>).</summary>
    public enum ExpressionTier
    {
        /// <summary>Expressed and clonal.</summary>
        Pass,
        /// <summary>Expressed but the tumour DNA VAF is below the subclonal threshold.</summary>
        Subclonal,
        /// <summary>Meets the low-expression criteria and is clonal.</summary>
        LowExpr,
        /// <summary>RNA expression or RNA VAF is zero (and not LowExpr).</summary>
        NoExpr,
        /// <summary>None of the above.</summary>
        Poor,
    }

    /// <summary>Expression evidence of one candidate (null = NA).</summary>
    public readonly record struct ExpressionEvidence(double? RnaExpression, double? RnaVaf, int? RnaDepth, double? DnaVaf);

    /// <summary>Parameters of the tiering (defaults = pVACtools 7.1.1); <paramref name="ClonalVaf"/> from <see cref="EstimateClonalVaf"/>.</summary>
    public sealed record ExpressionTierOptions(double ClonalVaf)
    {
        /// <summary>update_tiers.py <c>trna_vaf</c>.</summary>
        public double RnaVafCutoff { get; init; } = DefaultTumorRnaVaf;
        /// <summary>update_tiers.py <c>trna_cov</c>.</summary>
        public int RnaDepthCutoff { get; init; } = DefaultTumorRnaDepth;
        /// <summary>update_tiers.py <c>expn_val</c>.</summary>
        public double ExpressionCutoff { get; init; } = DefaultExpressionCutoff;
    }

    /// <summary>
    /// The expression part of <c>PvacseqUpdateTiers.get_tier</c>, evaluated as if every non-expression criterion passed:
    /// allele-expression pass = not (Allele Expr &lt;= x trna_vaf x expn_val x 10); clonal pass = not (DNA VAF &lt; clonal / 2);
    /// LowExpr needs all of RNA VAF, RNA Expr, RNA depth and Allele Expr and (Allele Expr &gt; 0 or (RNA Expr == 0 and RNA depth &gt;
    /// cutoff and RNA VAF &gt; cutoff)). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A value or cutoff is out of range (VAFs in [0, 1]; expression, depth, cutoffs non-negative).</exception>
    public static ExpressionTier ClassifyExpressionTier(ExpressionEvidence evidence, ExpressionTierOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        if (!(options.ClonalVaf >= 0 && options.ClonalVaf <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.ClonalVaf, "Clonal VAF must be in [0, 1].");
        RequireNonNegative(options.RnaVafCutoff, nameof(options.RnaVafCutoff));
        RequireNonNegative(options.RnaDepthCutoff, nameof(options.RnaDepthCutoff));
        RequireNonNegative(options.ExpressionCutoff, nameof(options.ExpressionCutoff));
        RequireNonNegative(evidence.RnaDepth, nameof(evidence.RnaDepth));
        if (evidence.DnaVaf is double d && !(d >= 0 && d <= 1))
            throw new ArgumentOutOfRangeException(nameof(evidence), evidence.DnaVaf, "DNA VAF must be in [0, 1].");

        double? alleleExpr = CalculateAlleleExpression(evidence.RnaExpression, evidence.RnaVaf);
        double threshold = GetAlleleExpressionCutoff(options.RnaVafCutoff, options.ExpressionCutoff);
        bool alleleExprPass = !(alleleExpr <= threshold);
        bool clonalPass = !(evidence.DnaVaf < GetSubclonalVafThreshold(options.ClonalVaf));
        bool lowExpr = alleleExpr is not null && evidence.RnaDepth is not null
            && (alleleExpr > 0
                || (evidence.RnaExpression == 0 && evidence.RnaDepth > options.RnaDepthCutoff && evidence.RnaVaf > options.RnaVafCutoff));

        if (alleleExprPass && clonalPass) return ExpressionTier.Pass;
        if (alleleExprPass) return ExpressionTier.Subclonal;
        if (lowExpr && clonalPass) return ExpressionTier.LowExpr;
        if ((evidence.RnaExpression == 0 || evidence.RnaVaf == 0) && !lowExpr) return ExpressionTier.NoExpr;
        return ExpressionTier.Poor;
    }

    /// <summary>
    /// Dense rank (1 = best) as pandas <c>rank(method="dense", na_option="bottom")</c>: descending for expression (largest = 1),
    /// ascending for binding metrics; <c>null</c> ranks after the last value and all <c>null</c> tie. Research-grade, alpha,
    /// not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="values"/> is null.</exception>
    /// <exception cref="ArgumentException">A value is NaN.</exception>
    public static IReadOnlyList<int> DenseRank(IReadOnlyList<double?> values, bool descending)
    {
        ArgumentNullException.ThrowIfNull(values);
        var distinct = new SortedSet<double>(descending ? Comparer<double>.Create((a, b) => b.CompareTo(a)) : Comparer<double>.Default);
        foreach (double? v in values)
        {
            if (v is double x)
            {
                if (double.IsNaN(x)) throw new ArgumentException("Values must not be NaN (use null for NA).", nameof(values));
                distinct.Add(x);
            }
        }
        var rankOf = new Dictionary<double, int>();
        int rank = 1;
        foreach (double x in distinct) rankOf[x] = rank++;
        var result = new int[values.Count];
        for (int i = 0; i < result.Length; i++)
            result[i] = values[i] is double y ? rankOf[y] : rank;
        return result;
    }

    /// <summary>One candidate of the expression-and-binding order; <paramref name="Metrics"/> are the binding scores (lower = better).</summary>
    public readonly record struct ExpressionRankCandidate(double? AlleleExpression, IReadOnlyList<double?> Metrics, string Gene, string Change);

    /// <summary>
    /// Indices of the candidates in pVACseq order (sort.py): rank sum = DenseRank(AlleleExpression, descending) + sum of the ascending
    /// DenseRank of each metric; ties by the rank of Metrics[0], then Gene, then Change (ordinal); remaining ties keep input order.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">Input, metrics, gene or change is null.</exception>
    /// <exception cref="ArgumentException">Metrics counts differ or are zero.</exception>
    public static IReadOnlyList<int> OrderByExpressionAndBinding(IReadOnlyList<ExpressionRankCandidate> candidates)
    {
        ArgumentNullException.ThrowIfNull(candidates);
        int n = candidates.Count;
        if (n == 0) return Array.Empty<int>();
        int metricCount = candidates[0].Metrics?.Count ?? 0;
        if (metricCount < 1)
            throw new ArgumentException("Every candidate needs at least one metric.", nameof(candidates));
        foreach (var c in candidates)
        {
            if (c.Metrics is null || c.Gene is null || c.Change is null)
                throw new ArgumentNullException(nameof(candidates), "Metrics, Gene and Change of every candidate are required.");
            if (c.Metrics.Count != metricCount)
                throw new ArgumentException("All candidates must have the same number of metrics.", nameof(candidates));
        }

        IReadOnlyList<int> exprRank = DenseRank(candidates.Select(c => c.AlleleExpression).ToList(), descending: true);
        int[] sum = exprRank.ToArray();
        int[] firstMetricRank = new int[n];
        for (int k = 0; k < metricCount; k++)
        {
            int col = k;
            IReadOnlyList<int> r = DenseRank(candidates.Select(c => c.Metrics[col]).ToList(), descending: false);
            for (int i = 0; i < n; i++)
            {
                sum[i] += r[i];
                if (k == 0) firstMetricRank[i] = r[i];
            }
        }
        return Enumerable.Range(0, n)
            .OrderBy(i => sum[i])
            .ThenBy(i => firstMetricRank[i])
            .ThenBy(i => candidates[i].Gene, StringComparer.Ordinal)
            .ThenBy(i => candidates[i].Change, StringComparer.Ordinal)
            .ThenBy(i => i)
            .ToList();
    }

    /// <summary>pVACtools <c>--top-score-metric</c>.</summary>
    public enum TopScoreMetric
    {
        /// <summary>Median of the per-algorithm scores.</summary>
        Median,
        /// <summary>Lowest (best) per-algorithm score.</summary>
        Lowest,
    }

    /// <summary>
    /// pVACtools <c>--top-score-metric</c>: the median (mean of the two middle values for an even count, Python <c>statistics.median</c>)
    /// or the lowest of the per-algorithm scores. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="scores"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty, or a score is NaN.</exception>
    public static double SummarizePredictorScores(IReadOnlyList<double> scores, TopScoreMetric metric)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (scores.Count == 0) throw new ArgumentException("At least one score is required.", nameof(scores));
        if (scores.Any(double.IsNaN)) throw new ArgumentException("Scores must not be NaN.", nameof(scores));
        double[] sorted = scores.OrderBy(s => s).ToArray();
        switch (metric)
        {
            case TopScoreMetric.Lowest:
                return sorted[0];
            case TopScoreMetric.Median:
                int mid = sorted.Length / 2;
                return sorted.Length % 2 == 1 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
            default:
                throw new ArgumentOutOfRangeException(nameof(metric), metric, "Unknown top-score metric.");
        }
    }

    /// <summary>Wells 2020: abundant iff <c>tpm &gt; 33</c> (strict). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    /// <exception cref="ArgumentOutOfRangeException">TPM is NaN or negative.</exception>
    public static bool IsAbundantTranscript(double tpm)
    {
        RequireNonNegative(tpm, nameof(tpm));
        return tpm > WellsAbundantTpm;
    }

    /// <summary>
    /// Hundal 2020 Methods rank score <c>B + F + 2 M + D / 2</c> on caller-supplied ranks (rank 1 = best; lower score is better,
    /// an assumption, the paper is silent). The pVACtools 7.1.1 code does not run this formula (see
    /// <see cref="OrderByExpressionAndBinding"/>). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A rank is below 1.</exception>
    public static double CalculateHundalRankScore(int bindingRank, int foldChangeRank, int expressionRank, int dnaVafRank)
    {
        if (bindingRank < 1) throw new ArgumentOutOfRangeException(nameof(bindingRank), bindingRank, "Ranks start at 1.");
        if (foldChangeRank < 1) throw new ArgumentOutOfRangeException(nameof(foldChangeRank), foldChangeRank, "Ranks start at 1.");
        if (expressionRank < 1) throw new ArgumentOutOfRangeException(nameof(expressionRank), expressionRank, "Ranks start at 1.");
        if (dnaVafRank < 1) throw new ArgumentOutOfRangeException(nameof(dnaVafRank), dnaVafRank, "Ranks start at 1.");
        return bindingRank + foldChangeRank + 2.0 * expressionRank + dnaVafRank / 2.0;
    }

    /// <summary>
    /// Caller-TPM path: the gene's TPM, or <c>null</c> (NA) when the gene is absent. Matching follows the dictionary's comparer
    /// (ordinal, case-sensitive for a default <see cref="Dictionary{TKey, TValue}"/>). Research-grade, alpha, not for clinical or
    /// diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static double? LookupGeneTpm(IReadOnlyDictionary<string, double> tpmByGene, string gene)
    {
        ArgumentNullException.ThrowIfNull(tpmByGene);
        ArgumentNullException.ThrowIfNull(gene);
        return tpmByGene.TryGetValue(gene, out double tpm) ? tpm : null;
    }

    private static void RequireNonNegative(double value, string name)
    {
        if (!(value >= 0)) throw new ArgumentOutOfRangeException(name, value, "Value must be non-negative and not NaN.");
    }

    private static void RequireNonNegative(double? value, string name)
    {
        if (value is double v) RequireNonNegative(v, name);
    }

    private static void RequireNonNegative(int value, string name)
    {
        if (value < 0) throw new ArgumentOutOfRangeException(name, value, "Value must be non-negative.");
    }

    private static void RequireNonNegative(int? value, string name)
    {
        if (value is int v) RequireNonNegative(v, name);
    }

    /// <summary>round(x, decimals) of a finite non-negative double exactly as Python: decimal expansion of the binary value, ties to even.</summary>
    private static double RoundHalfEvenExact(double x, int decimals)
    {
        if (!double.IsFinite(x) || x == 0) return x;
        string s = Math.Abs(x).ToString("F60", CultureInfo.InvariantCulture); // .NET Core 3.0+: exact digits
        int dot = s.IndexOf('.');
        string kept = s[..(dot + 1 + decimals)];
        string rest = s[(dot + 1 + decimals)..];
        bool above = rest[0] > '5' || (rest[0] == '5' && rest.AsSpan(1).IndexOfAnyExcept('0') >= 0);
        bool tie = rest[0] == '5' && rest.AsSpan(1).IndexOfAnyExcept('0') < 0;
        decimal d = decimal.Parse(kept, CultureInfo.InvariantCulture);
        decimal ulp = 1m / (decimal)Math.Pow(10, decimals);
        bool lastOdd = ((long)(d / ulp)) % 2 != 0;
        if (above || (tie && lastOdd)) d += ulp;
        return (double)d * Math.Sign(x);
    }
}
