namespace Seqeron.Genomics.Annotation;

// Differential expression of raw read counts with the negative binomial model of DESeq2 (Love, Huber & Anders 2014, Genome
// Biology 15:550). This file holds the two-group comparison and the fit of a gene for any design matrix; other designs, contrasts
// and the likelihood-ratio test are in TranscriptomeAnalyzer.CountDesigns.cs. Written from the Methods section of the paper; constants the paper leaves
// open follow PyDESeq2 (Muzellec et al. 2023, MIT licence, see Data/TranscriptomeAnalyzer.LICENSE.md) or were found by comparison with the output of DESeq2 1.42.0. No code
// of the LGPL-licensed R package was used. Oracles: tools/review/oracles/B19/diff_count_model_oracle.py and diff_deseq2_oracle.R.
public static partial class TranscriptomeAnalyzer
{
    /// <summary>
    /// Result of the negative binomial test for one gene.
    /// </summary>
    /// <param name="GeneId">Gene identifier.</param>
    /// <param name="BaseMean">Mean of the normalised counts over all samples.</param>
    /// <param name="Log2FoldChange">Maximum-likelihood log2 fold change of condition 2 over condition 1; NaN without reads.</param>
    /// <param name="StandardError">Standard error of the log2 fold change.</param>
    /// <param name="Dispersion">Dispersion α used in the test (variance = μ + αμ²).</param>
    /// <param name="PValue">Two-sided Wald p-value; NaN for a gene without reads or with a count outlier.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value; NaN when the gene has no p-value or was removed by
    /// independent filtering.</param>
    /// <param name="IsSignificant">The adjusted p-value is below the significance threshold and, unless the test itself is against a
    /// fold-change threshold, the fold change reaches its threshold.</param>
    /// <param name="Regulation">"Upregulated", "Downregulated" or "Unchanged", by the sign of the fold change.</param>
    public readonly record struct CountDifferentialExpression(
        string GeneId,
        double BaseMean,
        double Log2FoldChange,
        double StandardError,
        double Dispersion,
        double PValue,
        double AdjustedPValue,
        bool IsSignificant,
        string Regulation);

    private const double MinDispersion = 1e-8;
    // Slope of the log-likelihood in ln α treated as zero: the gradient tolerance of the optimiser in PyDESeq2 (L-BFGS-B).
    private const double NegligibleSlope = 1e-5;
    private const double MinFittedMean = 0.5;
    // A count with a smaller weight counts as missing (weightThreshold of estimateDispersionsGeneEst).
    private const double NegligibleWeight = 0.01;
    private const double CoefficientRidge = 1e-6;
    // Larger counts are no longer exact in a double, and their squares can overflow.
    private const double MaxCount = 1L << 53;
    private const int MinReplicatesToReplaceOutliers = 7;
    private const double SmallestPriorVariance = 0.25;
    // End of the range searched for few residual degrees of freedom; DESeq2 never reports a larger value there.
    private const double LargestSimulatedPriorVariance = 8;
    private const int FewResidualDf = 3;

    /// <summary>
    /// Differential expression of raw read counts between two conditions with the negative binomial model of DESeq2:
    /// median-of-ratios size factors, dispersions shrunk towards a mean-dependent trend (parametric, or a local regression where
    /// the parametric fit fails), Wald test, treatment of count outliers and independent filtering.
    /// </summary>
    /// <param name="genes">Raw (not normalised) read counts per gene; the samples in the same order in every gene.</param>
    /// <param name="alpha">Significance threshold of the adjusted p-value; also the target of the independent filtering.</param>
    /// <param name="log2FoldChangeThreshold">Threshold of the log2 fold change, used as <paramref name="alternative"/> says.</param>
    /// <param name="filterOutliers">Detect count outliers by Cook's distance: in a condition with seven or more replicates they
    /// are replaced and the gene is fitted again, otherwise a gene with an outlier gets no p-value.</param>
    /// <param name="independentFiltering">Leave out genes with low mean counts from the multiple-testing correction where that
    /// increases the number of significant genes.</param>
    /// <param name="foldChangePrior">Prior that shrinks the reported fold changes and replaces their standard errors by posterior
    /// ones, see <see cref="CountModel.ShrinkFoldChanges"/>. The p-values do not change; a threshold that filters applies to the
    /// shrunken value.</param>
    /// <param name="alternative">Alternative hypothesis, see <see cref="CountModel.WaldTest"/>: by default the fold change is tested
    /// against 0 and the threshold filters the estimates; the others test against the threshold.</param>
    /// <param name="normalization">Factors that make the samples comparable, those of condition 1 before those of condition 2;
    /// <see cref="CountNormalization.MedianOfRatios"/> by default.</param>
    /// <remarks>
    /// Love et al. (2014), Methods. By default the fold change is the maximum-likelihood estimate, as <c>results()</c> of DESeq2
    /// since version 1.16. For more groups, covariates or observation weights use <see cref="FitCountModel"/>. Differences from the R package: with three or fewer residual degrees of
    /// freedom the prior variance of the dispersions is fitted to the exact density of the residuals instead of a simulated one,
    /// and dispersions are the exact maxima of their likelihood, where the line search of DESeq2 can stop earlier.
    /// </remarks>
    /// <exception cref="ArgumentException">Genes with different numbers of samples, a condition without samples, no replicate,
    /// invalid counts, no gene with reads in every sample (use <see cref="CountNormalization.PositiveCounts"/> then), or factors that do
    /// not match the counts.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count above 2^53, where doubles stop being exact integers; an unknown alternative
    /// or a threshold that it cannot test.</exception>
    public static IReadOnlyList<CountDifferentialExpression> FindDifferentiallyExpressedFromCounts(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0,
        bool filterOutliers = true,
        bool independentFiltering = true,
        FoldChangePrior foldChangePrior = FoldChangePrior.None,
        FoldChangeAlternative alternative = FoldChangeAlternative.NotZero,
        CountNormalization? normalization = null)
    {
        ArgumentNullException.ThrowIfNull(genes);
        RequireThreshold(log2FoldChangeThreshold, alternative);
        var input = genes.ToList();
        if (input.Count == 0) return [];

        int first = input[0].Condition1.Count, second = input[0].Condition2.Count;
        if (input.Any(g => g.Condition1.Count != first || g.Condition2.Count != second))
            throw new ArgumentException("Every gene must have the same samples.", nameof(genes));
        if (first == 0 || second == 0 || first + second <= 2)
            throw new ArgumentException("Both conditions need a sample and at least one needs a replicate.", nameof(genes));

        const string Condition = "condition";
        var design = CountModelDesign.Create(CountModelVariable.Factor(
            Condition, Enumerable.Range(0, first + second).Select(j => j < first ? "1" : "2").ToList()));
        CountModel model = FitCountModel(
            input.Select(g => (g.GeneId, (IReadOnlyList<double>)g.Condition1.Concat(g.Condition2).ToArray())), design, filterOutliers, normalization);
        CountModelContrast effect = design.Contrast(Condition, "2", "1");
        var results = model.WaldTest(effect, alpha, log2FoldChangeThreshold, independentFiltering, alternative);
        if (foldChangePrior == FoldChangePrior.None) return results;

        return results.Zip(model.ShrinkFoldChanges(design.CoefficientNames[1], foldChangePrior).Genes, (tested, shrunken) => tested with
        {
            Log2FoldChange = shrunken.Log2FoldChange,
            StandardError = shrunken.PosteriorDeviation,
            IsSignificant = IsSignificant(
                shrunken.Log2FoldChange, tested.AdjustedPValue, alpha, log2FoldChangeThreshold, alternative),
            Regulation = RegulationOf(shrunken.Log2FoldChange),
        }).ToList();
    }

    /// <summary>Design matrix (one row per sample).</summary>
    private sealed class CountDesign
    {
        private readonly double[,] _inverseGram;
        private readonly int[] _cells; // first sample with the same row

        /// <param name="rows">Rows of the matrix.</param>
        /// <param name="ridge">Added to the squares in <see cref="LeastSquares"/>; needed for a matrix without full rank.</param>
        public CountDesign(double[][] rows, double ridge = 0)
        {
            Rows = rows;
            _inverseGram = Inverse(CrossProduct(rows, _ => 1, Enumerable.Repeat(ridge, rows[0].Length).ToArray()));
            _cells = rows.Select(row => Array.FindIndex(rows, other => other.SequenceEqual(row))).ToArray();
            CellCount = _cells.Distinct().Count();
        }

        public double[][] Rows { get; }
        public int SampleCount => Rows.Length;
        public int CoefficientCount => Rows[0].Length;
        public int ResidualDf => SampleCount - CoefficientCount;
        public double MaxDispersion => Math.Max(10, SampleCount);

        /// <summary>Number of different rows: the experimental groups.</summary>
        public int CellCount { get; }

        public int Replicates(int sample) => _cells.Count(cell => cell == _cells[sample]);

        /// <summary>Replicates of a sample whose counts of this gene have a weight.</summary>
        public int WeightedReplicates(CountFit fit, int sample) => Enumerable.Range(0, SampleCount)
            .Count(j => _cells[j] == _cells[sample] && fit.Weights[j] > NegligibleWeight);

        public IEnumerable<double[]> GroupByCell(double[] values) =>
            values.Select((value, j) => (value, Cell: _cells[j])).GroupBy(v => v.Cell, v => v.value).Select(g => g.ToArray());

        public double[] LeastSquares(double[] values) => Multiply(_inverseGram, TransposeMultiply(Rows, values));

        public double Predict(int sample, double[] coefficients) => Dot(Rows[sample], coefficients);

        /// <summary>Mean counts of a gene.</summary>
        public double[] Means(CountFit fit, double[] coefficients) =>
            fit.SizeFactors.Select((s, j) => s * Math.Exp(Predict(j, coefficients))).ToArray();

        /// <summary>Mean count of a gene in a sample, not below the bound that keeps the weights stable.</summary>
        public double FittedMean(CountFit fit, int sample, double[] coefficients) =>
            Math.Max(fit.SizeFactors[sample] * Math.Exp(Predict(sample, coefficients)), MinFittedMean);
    }

    private static double Dot(double[] a, double[] b)
    {
        double sum = 0;
        for (int i = 0; i < a.Length; i++) sum += a[i] * b[i];
        return sum;
    }

    private static double[] Multiply(double[,] matrix, double[] vector) => Enumerable.Range(0, matrix.GetLength(0))
        .Select(i => Enumerable.Range(0, vector.Length).Sum(k => matrix[i, k] * vector[k])).ToArray();

    // Xᵀv
    private static double[] TransposeMultiply(double[][] rows, double[] values)
    {
        var product = new double[rows[0].Length];
        for (int j = 0; j < rows.Length; j++)
        {
            for (int i = 0; i < product.Length; i++) product[i] += rows[j][i] * values[j];
        }

        return product;
    }

    // XᵀWX + diag(ridge)
    private static double[,] CrossProduct(double[][] rows, Func<int, double> weight, double[]? ridge = null)
    {
        int size = rows[0].Length;
        var product = new double[size, size];
        for (int j = 0; j < rows.Length; j++)
        {
            double w = weight(j);
            for (int i = 0; i < size; i++)
            {
                double scaled = w * rows[j][i];
                for (int k = 0; k <= i; k++) product[i, k] += scaled * rows[j][k];
            }
        }

        for (int i = 0; i < size; i++)
        {
            if (ridge is not null) product[i, i] += ridge[i];
            for (int k = 0; k < i; k++) product[k, i] = product[i, k];
        }

        return product;
    }

    private static bool HasFullRank(double[][] rows)
    {
        // Smallest 1 − R² of a column on the preceding ones.
        const double CollinearityTolerance = 1e-12;
        return StatisticsHelper.TryCholesky(CrossProduct(rows, _ => 1), CollinearityTolerance, out _);
    }

    private static double[,] Inverse(double[,] matrix)
    {
        int size = matrix.GetLength(0);
        var inverse = new double[size, size];
        for (int column = 0; column < size; column++)
        {
            var unit = new double[size];
            unit[column] = 1;
            double[] solution = StatisticsHelper.SolveSymmetricPositiveDefinite(matrix, unit);
            for (int row = 0; row < size; row++) inverse[row, column] = solution[row];
        }

        return inverse;
    }

    /// <summary>State of the model of one gene; coefficients are on the natural log scale.</summary>
    /// <param name="counts">Raw counts.</param>
    /// <param name="sizeFactors">Factor of every sample for this gene.</param>
    /// <param name="weights">Weight of every count in the likelihood; the largest is 1.</param>
    /// <param name="determined">The counts with a weight determine all coefficients of the design.</param>
    private sealed class CountFit(double[] counts, double[] sizeFactors, double[] weights, bool determined)
    {
        public double[] Counts { get; set; } = counts;
        public double[] SizeFactors { get; } = sizeFactors;
        public double[] Weights { get; } = weights;
        public bool IsWeighted { get; } = weights.Any(w => w != 1);
        public double BaseMean { get; set; }
        public double[] DispersionMeans { get; set; } = []; // means at which the dispersion is estimated
        public double GeneDispersion { get; set; } = double.NaN;
        public double Dispersion { get; set; } = double.NaN;
        public double[] Coefficients { get; set; } = [];
        public double[,] Covariance { get; set; } = new double[0, 0];

        /// <summary>The gene has reads with a weight, and the model can be fitted to it.</summary>
        public bool IsEstimable { get; } = determined && counts.Where((c, j) => c > 0 && weights[j] > 0).Any();
        public bool HasOutlier { get; set; }
        /// <summary>No reads are left after the replacement of outliers.</summary>
        public bool IsEmptied { get; set; }

        public double[] NormalizedCounts() => Counts.Select((c, j) => c / SizeFactors[j]).ToArray();
        public double[] WeightedNormalizedCounts() => Counts.Select((c, j) => Weights[j] * c / SizeFactors[j]).ToArray();
    }

    // Trend of the dispersion over the mean normalised count, and the log-normal prior of the dispersions around it.
    private sealed record DispersionPrior(Func<double, double> Trend, double ResidualDeviation, double Variance)
    {
        public static DispersionPrior Estimate(List<CountFit> genes, CountDesign design)
        {
            // Both curves leave out the genes at the lower bound, whose dispersion is not measurable: many of them among high counts
            // would pull the curve below the others. The paper gives no limit; this one gives the trends of DESeq2.
            var informative = genes.Where(g => g.GeneDispersion >= 100 * MinDispersion).ToList();
            var trend = new DispersionPrior(
                FitParametricTrend(informative) ?? FitLocalTrend(informative) ?? MeanDispersion(genes), 0, SmallestPriorVariance);
            var residuals = informative
                .Select(g => Math.Log(g.GeneDispersion) - Math.Log(trend.Trend(g.BaseMean)))
                .ToList();
            if (residuals.Count == 0) return trend;

            const double NormalUpperQuartile = 0.67448975019608171;
            double centre = StatisticsHelper.Median(residuals);
            double deviation = StatisticsHelper.Median(residuals.Select(r => Math.Abs(r - centre)).ToList()) / NormalUpperQuartile;
            double variance = design.ResidualDf <= FewResidualDf
                ? VarianceFromResidualDistribution(residuals, design.ResidualDf)
                : Math.Max(deviation * deviation - StatisticsHelper.Trigamma(design.ResidualDf / 2.0), SmallestPriorVariance);
            return trend with { ResidualDeviation = deviation, Variance = variance };
        }

        // Love et al., "Three or less residuals degrees of freedom": the residuals are modelled as ln(χ²/df) + N(0, σ²), and σ²
        // minimises the Kullback-Leibler divergence from their observed density to the modelled one. That is the σ² of maximum
        // likelihood. The density is integrated numerically here, so the result has no simulation noise.
        private static double VarianceFromResidualDistribution(List<double> residuals, int df)
        {
            const int GridSize = 24;
            const double NodeSpacing = 0.25, LargestNode = 8;
            const double SmallestDensity = 1e-300;
            double[] nodes = Enumerable.Range(0, (int)(2 * LargestNode / NodeSpacing) + 1)
                .Select(i => i * NodeSpacing - LargestNode).ToArray();
            double[] logWeights = nodes.Select(z => -z * z / 2).ToArray();

            // Density of x at variance σ², up to a constant factor: E[exp(df·u/2 − df·eᵘ/2)] with u = x − σz, z ~ N(0, 1).
            double Loss(double logVariance)
            {
                double deviation = Math.Exp(logVariance / 2), loss = 0;
                foreach (double residual in residuals)
                {
                    double density = 0;
                    for (int i = 0; i < nodes.Length; i++)
                    {
                        double u = residual - deviation * nodes[i];
                        density += Math.Exp(logWeights[i] + df / 2.0 * (u - Math.Exp(u)));
                    }

                    loss -= Math.Log(Math.Max(density, SmallestDensity));
                }

                return loss;
            }

            double low = Math.Log(SmallestPriorVariance), high = Math.Log(LargestSimulatedPriorVariance);
            double step = (high - low) / GridSize;
            int best = Enumerable.Range(0, GridSize + 1).MinBy(i => Loss(low + i * step));
            double interior = GoldenSectionMinimum(
                Loss, low + Math.Max(best - 1, 0) * step, low + Math.Min(best + 1, GridSize) * step);
            return Math.Exp(new[] { low, interior, high }.MinBy(Loss));
        }
    }

    private static void EstimateGeneDispersion(CountFit fit, CountDesign design)
    {
        double[] normalized = fit.NormalizedCounts();
        fit.BaseMean = fit.WeightedNormalizedCounts().Average();
        double[] linear = design.LeastSquares(normalized);
        double start = MomentDispersion(fit, normalized, linear, design);

        // The means of the groups if the design has a coefficient for each, otherwise those of the model with the first estimate
        // of the dispersion (manual page of estimateDispersionsGeneEst: linearMu, niter = 1); with weights always the latter.
        if (design.CellCount == design.CoefficientCount && !fit.IsWeighted)
        {
            fit.DispersionMeans = fit.SizeFactors
                .Select((s, j) => Math.Max(s * design.Predict(j, linear), MinFittedMean)).ToArray();
        }
        else
        {
            double[] coefficients = FitCoefficients(
                fit, Math.Clamp(start, MinDispersion, design.MaxDispersion), design, UniformRidge(design));
            fit.DispersionMeans = Enumerable.Range(0, design.SampleCount).Select(j => design.FittedMean(fit, j, coefficients)).ToArray();
        }

        // Neither the moments nor the likelihood show overdispersion: the gene stays at the lower bound and informs neither
        // the trend nor its prior.
        fit.GeneDispersion = start <= MinDispersion && MinDispersion * PoissonLimitSlope(fit, design) <= NegligibleSlope
            ? MinDispersion
            : MaximizeDispersion(fit, design, Math.Clamp(start, MinDispersion, design.MaxDispersion), prior: null);
    }

    // Derivative of the Cox-Reid adjusted log-likelihood with respect to α at α = 0:
    // ½·Σ w[(k − μ)² − k] + ½·Σ μ²·x'(XᵀMX)⁻¹x with M = diag(μ); the second sum as in AdjustmentTerm.
    private static double PoissonLimitSlope(CountFit fit, CountDesign design)
    {
        double[] means = fit.DispersionMeans;
        double likelihood = means.Select((mean, j) => fit.Weights[j] * (Math.Pow(fit.Counts[j] - mean, 2) - fit.Counts[j])).Sum();
        var (rows, used) = AdjustmentRows(fit, design);
        double[,] inverse = Inverse(CrossProduct(rows, i => means[used[i]]));
        double adjustment = rows.Select((row, i) => Math.Pow(means[used[i]], 2) * Dot(row, Multiply(inverse, row))).Sum();
        return 0.5 * (likelihood + adjustment);
    }

    // Starting value: the smaller of the estimates from the residuals of a linear model and from the overall mean and variance. Weights
    // enter only the second one, as in DESeq2.
    private static double MomentDispersion(CountFit fit, double[] normalized, double[] linearCoefficients, CountDesign design)
    {
        double fromResiduals = normalized.Select((value, j) =>
        {
            double mean = Math.Max(design.Predict(j, linearCoefficients), 1);
            return (Math.Pow(value - mean, 2) - mean) / (mean * mean);
        }).Sum() / design.ResidualDf;
        double overall = (StatisticsHelper.RSampleVariance(fit.WeightedNormalizedCounts())
                          - fit.SizeFactors.Average(s => 1 / s) * fit.BaseMean) / (fit.BaseMean * fit.BaseMean);
        return Math.Min(fromResiduals, overall);
    }

    // Rows of the design for the Cox-Reid adjustment with the samples they belong to: the counts of more than negligible weight, and the
    // columns that these determine.
    private static (double[][] Rows, int[] Samples) AdjustmentRows(CountFit fit, CountDesign design)
    {
        int[] samples = Enumerable.Range(0, design.SampleCount).Where(j => fit.Weights[j] > NegligibleWeight).ToArray();
        if (samples.Length == design.SampleCount) return (design.Rows, samples);

        var columns = new List<int>();
        double[][] Select(List<int> kept) => samples.Select(j => kept.Select(i => design.Rows[j][i]).ToArray()).ToArray();
        for (int i = 0; i < design.CoefficientCount; i++)
        {
            columns.Add(i);
            if (!HasFullRank(Select(columns))) columns.RemoveAt(columns.Count - 1);
        }

        return (Select(columns), samples);
    }

    /// <summary>
    /// Local maximum, uphill from <paramref name="start"/>, of the Cox-Reid adjusted profile likelihood of ln α, plus the log
    /// prior if one is given (Love et al., eq. 7 and 9), on [ln 1e-8, ln max(10, samples)]. The paper uses a line search from
    /// a moment estimate too: for low counts the likelihood can have a second, meaningless maximum at the upper bound.
    /// </summary>
    private static double MaximizeDispersion(CountFit fit, CountDesign design, double start, DispersionPrior? prior)
    {
        const double Step = 0.25;
        double low = Math.Log(MinDispersion), high = Math.Log(design.MaxDispersion);
        double centre = Math.Log(start);
        var adjustment = AdjustmentRows(fit, design);

        double Loss(double logDispersion)
        {
            double value = -CoxReidLogLikelihood(fit, Math.Exp(logDispersion), adjustment);
            return prior is null ? value : value + Math.Pow(logDispersion - centre, 2) / (2 * prior.Variance);
        }

        double position = Math.Clamp(centre, low, high), loss = Loss(position);
        double direction = Loss(Math.Min(high, position + Step)) < loss ? Step : -Step;
        // Ends at the bound at the latest, where the position stays the same; a NaN loss ends it too.
        while (true)
        {
            double next = Math.Clamp(position + direction, low, high);
            double nextLoss = Loss(next);
            if (!(nextLoss < loss)) break;
            (position, loss) = (next, nextLoss);
        }

        double a = Math.Max(low, position - Step), b = Math.Min(high, position + Step);
        return Math.Exp(GoldenSectionMinimum(Loss, a, b));
    }

    // Weighted ln NB(counts; means, α) minus ½·ln det(XᵀWX) with W = 1/(1/μ + α), up to a constant. The observation weights are no
    // factor of the determinant and only decide which rows it has: the output of DESeq2 is the maximum of this function.
    private static double CoxReidLogLikelihood(CountFit fit, double dispersion, (double[][] Rows, int[] Samples) adjustment)
    {
        double[] means = fit.DispersionMeans;
        double Information(int i)
        {
            double mean = means[adjustment.Samples[i]];
            return mean / (1 + dispersion * mean);
        }

        StatisticsHelper.TryCholesky(CrossProduct(adjustment.Rows, Information), 0, out double[,] factor);
        double logDeterminant = 0;
        for (int i = 0; i < factor.GetLength(0); i++) logDeterminant += 2 * Math.Log(factor[i, i]);
        return LogLikelihood(fit, means, dispersion) - 0.5 * logDeterminant;
    }

    // Σ w·ln NB(counts; means, α) up to a constant that does not depend on the means or α.
    private static double LogLikelihood(CountFit fit, double[] means, double dispersion)
    {
        double sum = 0;
        for (int j = 0; j < means.Length; j++)
        {
            double count = fit.Counts[j], mean = means[j];
            sum += fit.Weights[j] * (StatisticsHelper.LogRisingFactorialRatio(count, 1 / dispersion) + count * Math.Log(mean)
                                     - (count + 1 / dispersion) * StatisticsHelper.Log1P(dispersion * mean));
        }

        return sum;
    }

    // Gamma-family regression of the gene-wise dispersions on 1/mean; every round leaves out the genes that are far from the
    // trend of the round before (Love et al., "Dispersion trend"). Null when a round has no solution with two positive
    // coefficients or the rounds do not converge. The paper gives neither the first trend nor the number of rounds: these
    // values reproduce the coefficients of DESeq2 and its choice between this trend and the local one.
    private static Func<double, double>? FitParametricTrend(List<CountFit> genes)
    {
        const int MaxRounds = 10;
        (double Asymptotic, double PerMean) previous = (0.1, 1);
        for (int round = 0; round < MaxRounds; round++)
        {
            var used = genes.Where(g =>
                g.GeneDispersion / (previous.Asymptotic + previous.PerMean / g.BaseMean) is >= 1e-4 and < 15).ToList();
            if (FitGammaTrend(used, previous) is not { } trend) return null;
            if (Math.Pow(Math.Log(trend.Asymptotic / previous.Asymptotic), 2)
                + Math.Pow(Math.Log(trend.PerMean / previous.PerMean), 2) < 1e-6)
            {
                return mean => trend.Asymptotic + trend.PerMean / mean;
            }

            previous = trend;
        }

        return null;
    }

    // Local regression of ln dispersion on ln mean, weighted by the mean: the trend DESeq2 substitutes when the parametric
    // one fails (manual page of estimateDispersions, fitType "local"). Null when there are too few genes for it.
    private static Func<double, double>? FitLocalTrend(List<CountFit> genes)
    {
        if (genes.Count == 0) return null;
        var curve = LocalRegression.Fit(
            genes.Select(g => Math.Log(g.BaseMean)).ToArray(),
            genes.Select(g => Math.Log(g.GeneDispersion)).ToArray(),
            genes.Select(g => g.BaseMean).ToArray());
        return curve is null ? null : mean => Math.Exp(curve.Evaluate(Math.Log(mean)));
    }

    // Trimmed mean dispersion, the same for every gene.
    private static Func<double, double> MeanDispersion(List<CountFit> genes)
    {
        var dispersions = genes.Select(g => g.GeneDispersion).Where(d => d > 10 * MinDispersion).Order().ToList();
        if (dispersions.Count == 0) return _ => MinDispersion;
        int trimmed = (int)(0.001 * dispersions.Count);
        double average = dispersions.Skip(trimmed).Take(dispersions.Count - 2 * trimmed).Average();
        return _ => average;
    }

    // Gamma-family GLM y ~ a + b/mean with identity link by iteratively reweighted least squares (McCullagh & Nelder 1989, section
    // 2.5): the weight of a gene is 1/fitted², and a step to a fitted value that is not positive is halved. The limits are the
    // documented defaults of glm.control in R. For widely scattered dispersions the iteration can oscillate, or the best line can
    // have a negative coefficient (then null).
    private static (double Asymptotic, double PerMean)? FitGammaTrend(
        List<CountFit> genes, (double Asymptotic, double PerMean) start)
    {
        const int MaxIterations = 25;
        const double Tolerance = 1e-8;
        double Fitted(CountFit gene, (double Asymptotic, double PerMean) line) => line.Asymptotic + line.PerMean / gene.BaseMean;
        double Deviance((double Asymptotic, double PerMean) line) =>
            2 * genes.Sum(g => g.GeneDispersion / Fitted(g, line) - 1 - Math.Log(g.GeneDispersion / Fitted(g, line)));

        var trend = start;
        double deviance = Deviance(trend);
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            double[] weights = genes.Select(g => Math.Pow(Fitted(g, trend), -2)).ToArray();
            double total = weights.Sum();
            double meanInverse = genes.Zip(weights, (g, w) => w / g.BaseMean).Sum() / total;
            double meanDispersion = genes.Zip(weights, (g, w) => w * g.GeneDispersion).Sum() / total;
            double slope = genes.Zip(weights, (g, w) => w * (1 / g.BaseMean - meanInverse) * (g.GeneDispersion - meanDispersion)).Sum()
                           / genes.Zip(weights, (g, w) => w * Math.Pow(1 / g.BaseMean - meanInverse, 2)).Sum();
            (double Asymptotic, double PerMean) next = (meanDispersion - slope * meanInverse, slope);
            if (!double.IsFinite(next.Asymptotic) || !double.IsFinite(next.PerMean)) return null; // no genes, or all of one mean
            while (genes.Any(g => Fitted(g, next) <= 0))
                next = ((trend.Asymptotic + next.Asymptotic) / 2, (trend.PerMean + next.PerMean) / 2);

            double nextDeviance = Deviance(next);
            bool converged = Math.Abs(nextDeviance - deviance) < Tolerance * (Math.Abs(nextDeviance) + 0.1);
            (trend, deviance) = (next, nextDeviance);
            if (converged) break;
        }

        return trend is { Asymptotic: > 0, PerMean: > 0 } ? trend : null;
    }

    private static double GoldenSectionMinimum(Func<double, double> function, double a, double b)
    {
        const double Tolerance = 1e-9;
        double ratio = (Math.Sqrt(5) - 1) / 2;
        double x1 = b - ratio * (b - a), x2 = a + ratio * (b - a);
        double f1 = function(x1), f2 = function(x2);
        while (b - a > Tolerance)
        {
            if (f1 <= f2)
            {
                (b, x2, f2) = (x2, x1, f1);
                x1 = b - ratio * (b - a);
                f1 = function(x1);
            }
            else
            {
                (a, x1, f1) = (x1, x2, f2);
                x2 = a + ratio * (b - a);
                f2 = function(x2);
            }
        }

        return (a + b) / 2;
    }

    // Final dispersion (posterior mode, or the gene's own for a dispersion outlier), the coefficients and their covariance.
    private static void FitGene(CountFit fit, CountDesign design, DispersionPrior prior)
    {
        fit.Dispersion = MaximizeDispersion(fit, design, prior.Trend(fit.BaseMean), prior);
        if (Math.Log(fit.GeneDispersion) > Math.Log(prior.Trend(fit.BaseMean)) + 2 * prior.ResidualDeviation)
            fit.Dispersion = fit.GeneDispersion;

        double[] ridge = UniformRidge(design);
        fit.Coefficients = FitCoefficients(fit, fit.Dispersion, design, ridge);
        fit.Covariance = Covariance(fit, fit.Coefficients, design, ridge);
    }

    private static double[] UniformRidge(CountDesign design) => Enumerable.Repeat(CoefficientRidge, design.CoefficientCount).ToArray();

    // Iteratively reweighted least squares with fitted means of at least 0.5. The iteration starts at the maximum of the likelihood:
    // from the mean of the logarithms it can diverge when the dispersion is large. Without convergence that maximum is the result.
    private static double[] FitCoefficients(CountFit fit, double dispersion, CountDesign design, double[] ridge)
    {
        const int MaxIterations = 250;
        const double Tolerance = 1e-12;
        const double StartOffset = 0.1; // keeps the logarithm finite without reads
        double[] start = design.LeastSquares(fit.NormalizedCounts().Select(c => Math.Log(c + StartOffset)).ToArray());
        double[] maximum = MaximizePosterior(fit, dispersion, design, new CoefficientPrior(ridge), start);
        double[] coefficients = maximum;
        var weights = new double[design.SampleCount];
        var weighted = new double[design.SampleCount];
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            for (int j = 0; j < weights.Length; j++)
            {
                double mean = design.FittedMean(fit, j, coefficients);
                weights[j] = fit.Weights[j] * mean / (1 + mean * dispersion);
                weighted[j] = weights[j] * (Math.Log(mean / fit.SizeFactors[j]) + (fit.Counts[j] - mean) / mean);
            }

            double[] next = StatisticsHelper.SolveSymmetricPositiveDefinite(
                CrossProduct(design.Rows, j => weights[j], ridge), TransposeMultiply(design.Rows, weighted));
            if (!next.All(double.IsFinite)) return maximum;
            double change = next.Zip(coefficients, (a, b) => Math.Abs(a - b)).Sum();
            coefficients = next;
            if (change < Tolerance) return coefficients;
        }

        return maximum;
    }

    /// <summary>Prior of the coefficients: normal ones of the given precisions and, for one coefficient, a Cauchy one.</summary>
    private sealed record CoefficientPrior(double[] Precisions, int CauchyIndex = -1, double CauchyScale = 1)
    {
        public double Loss(double[] coefficients) => coefficients.Select((b, i) => i == CauchyIndex
            ? StatisticsHelper.Log1P(b / CauchyScale * (b / CauchyScale))
            : Precisions[i] * b * b / 2).Sum();

        public double Slope(int i, double b) =>
            i == CauchyIndex ? 2 * b / (CauchyScale * CauchyScale + b * b) : Precisions[i] * b;

        public double Curvature(int i, double b) => i == CauchyIndex
            ? 2 * (CauchyScale * CauchyScale - b * b) / Math.Pow(CauchyScale * CauchyScale + b * b, 2)
            : Precisions[i];

        /// <summary>Curvature of the parabola that touches the prior at ±b and lies above it.</summary>
        public double MajorizingCurvature(int i, double b) =>
            i == CauchyIndex ? 2 / (CauchyScale * CauchyScale + b * b) : Precisions[i];
    }

    // Mode of likelihood × prior, downhill from the start by Newton steps, halved until the loss decreases. The log-likelihood is
    // concave in the coefficients; where a Cauchy prior is not, its majorizing parabola replaces it.
    private static double[] MaximizePosterior(
        CountFit fit, double dispersion, CountDesign design, CoefficientPrior prior, double[] start)
    {
        const int MaxIterations = 500, MaxHalvings = 50;
        const double FinalStep = 1e-7; // the error after a Newton step is of the order of its square
        double Loss(double[] coefficients) => NegativeLogPosterior(fit, dispersion, design, prior, coefficients);

        double[] position = start;
        double loss = Loss(position);
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            double[] current = position;
            double[] means = design.Means(fit, current);
            double[] downhill = TransposeMultiply(
                design.Rows, means.Select((mean, j) => fit.Weights[j] * (fit.Counts[j] - mean) / (1 + dispersion * mean)).ToArray());
            for (int i = 0; i < downhill.Length; i++) downhill[i] -= prior.Slope(i, current[i]);

            double[,] information = PosteriorInformation(fit, means, dispersion, design, prior.Curvature, current);
            if (!StatisticsHelper.TrySolveSymmetricPositiveDefinite(information, downhill, 0, out double[] step))
            {
                information = PosteriorInformation(fit, means, dispersion, design, prior.MajorizingCurvature, current);
                step = StatisticsHelper.SolveSymmetricPositiveDefinite(information, downhill);
            }

            if (!step.All(double.IsFinite)) return position;
            if (step.All(s => Math.Abs(s) < FinalStep)) return current.Zip(step, (b, s) => b + s).ToArray();

            double factor = 1, nextLoss = double.NaN;
            double[] next = current;
            for (int halving = 0; halving < MaxHalvings; halving++, factor /= 2)
            {
                next = current.Zip(step, (b, s) => b + factor * s).ToArray();
                nextLoss = Loss(next);
                if (nextLoss < loss) break;
            }

            if (!(nextLoss < loss)) return position; // the rest of the way is below the rounding error of the loss
            (position, loss) = (next, nextLoss);
        }

        return position;
    }

    // Up to a constant that does not depend on the coefficients.
    private static double NegativeLogPosterior(
        CountFit fit, double dispersion, CountDesign design, CoefficientPrior prior, double[] coefficients)
    {
        double sum = prior.Loss(coefficients);
        for (int j = 0; j < design.SampleCount; j++)
        {
            double count = fit.Counts[j], logMean = Math.Log(fit.SizeFactors[j]) + design.Predict(j, coefficients);
            sum += fit.Weights[j]
                   * ((count + 1 / dispersion) * StatisticsHelper.Log1P(dispersion * Math.Exp(logMean)) - count * logMean);
        }

        return sum;
    }

    // Second derivatives of the negative log posterior.
    private static double[,] PosteriorInformation(CountFit fit, double[] means, double dispersion, CountDesign design,
        Func<int, double, double> priorCurvature, double[] coefficients) =>
        CrossProduct(
            design.Rows,
            j => fit.Weights[j] * means[j] / (1 + dispersion * means[j])
                 * ((1 + dispersion * fit.Counts[j]) / (1 + dispersion * means[j])),
            coefficients.Select((b, i) => priorCurvature(i, b)).ToArray());

    // Covariance H·(XᵀWX)·H with H = (XᵀWX + λI)⁻¹ (Love et al., "Wald test").
    private static double[,] Covariance(CountFit fit, double[] coefficients, CountDesign design, double[] ridge)
    {
        double[,] information = CrossProduct(design.Rows, j => Weight(fit, coefficients, design, j));
        double[,] inverse = Inverse(CrossProduct(design.Rows, j => Weight(fit, coefficients, design, j), ridge));
        int size = ridge.Length;
        var covariance = new double[size, size];
        for (int column = 0; column < size; column++)
        {
            double[] h = Enumerable.Range(0, size).Select(i => inverse[i, column]).ToArray();
            double[] product = Multiply(inverse, Multiply(information, h));
            for (int row = 0; row < size; row++) covariance[row, column] = product[row];
        }

        return covariance;
    }

    private static double Weight(CountFit fit, double[] coefficients, CountDesign design, int sample)
    {
        double mean = design.FittedMean(fit, sample, coefficients);
        return fit.Weights[sample] * mean / (1 + mean * fit.Dispersion);
    }

    // Count outliers by Cook's distance (Love et al., "Cook's distance for outlier detection").
    private static void HandleOutliers(List<CountFit> genes, CountDesign design, DispersionPrior prior)
    {
        double cutoff = StatisticsHelper.FQuantile(0.99, design.CoefficientCount, design.ResidualDf);
        bool twoGroups = design is { CoefficientCount: 2, CellCount: 2 };
        foreach (CountFit gene in genes)
        {
            double[] cooks = CooksDistances(gene, design);
            double[] original = gene.Counts;
            bool replaceable(int j) => design.Replicates(j) >= MinReplicatesToReplaceOutliers;
            if (Enumerable.Range(0, cooks.Length).Any(j => cooks[j] > cutoff && replaceable(j)))
            {
                ReplaceOutliers(gene, design, prior, j => cooks[j] > cutoff && replaceable(j));
            }

            bool remaining = Enumerable.Range(0, cooks.Length)
                .Any(j => cooks[j] > cutoff && design.WeightedReplicates(gene, j) >= 3 && !replaceable(j));
            // Between two groups it is no outlier when at least three samples have higher counts than the one with the largest
            // distance.
            int worst = Array.IndexOf(cooks, cooks.Max());
            gene.HasOutlier = remaining && !(twoGroups && original.Count(c => c > original[worst]) >= 3);
        }
    }

    private static double[] CooksDistances(CountFit fit, CountDesign design)
    {
        double dispersion = RobustDispersion(fit.NormalizedCounts(), design);
        double[,] inverse = Inverse(CrossProduct(
            design.Rows, j => Weight(fit, fit.Coefficients, design, j), UniformRidge(design)));
        double[] means = design.Means(fit, fit.Coefficients);
        return fit.Counts.Select((count, j) =>
        {
            double leverage = Weight(fit, fit.Coefficients, design, j) * Dot(design.Rows[j], Multiply(inverse, design.Rows[j]));
            double mean = means[j];
            double variance = mean + dispersion * mean * mean;
            return Math.Pow(count - mean, 2) / variance / design.CoefficientCount * leverage / Math.Pow(1 - leverage, 2);
        }).ToArray();
    }

    // Moment estimate of the dispersion from trimmed variances, so that an outlier does not hide itself.
    private static double RobustDispersion(double[] normalized, CountDesign design)
    {
        const double SmallestRobustDispersion = 0.04;
        double[][] groups = design.GroupByCell(normalized).Where(g => g.Length >= 3).ToArray();
        double variance = groups.Length == 0
            ? TrimmedVariance(normalized, 1.0 / 8, 1.51)
            : groups.Max(g => g.Length switch
            {
                >= 24 => TrimmedVariance(g, 1.0 / 8, 1.51),
                >= 4 => TrimmedVariance(g, 1.0 / 4, 1.86),
                _ => TrimmedVariance(g, 1.0 / 3, 2.04),
            });
        double mean = normalized.Average();
        return Math.Max((variance - mean) / (mean * mean), SmallestRobustDispersion);
    }

    private static double TrimmedVariance(double[] values, double trim, double scale)
    {
        double centre = TrimmedMean(values, trim);
        return scale * TrimmedMean(values.Select(v => Math.Pow(v - centre, 2)), trim);
    }

    private static double TrimmedMean(IEnumerable<double> values, double trim)
    {
        double[] sorted = values.Order().ToArray();
        int cut = (int)(sorted.Length * trim);
        return sorted[cut..(sorted.Length - cut)].Average();
    }

    // Replaces outliers by the trimmed mean of the normalised counts and fits the gene again with the same trend and prior.
    private static void ReplaceOutliers(CountFit gene, CountDesign design, DispersionPrior prior, Func<int, bool> isOutlier)
    {
        double replacement = TrimmedMean(gene.NormalizedCounts(), 0.2);
        gene.Counts = gene.Counts
            .Select((c, j) => isOutlier(j) ? Math.Floor(replacement * gene.SizeFactors[j]) : c).ToArray();
        if (gene.Counts.All(c => c == 0))
        {
            (gene.BaseMean, gene.IsEmptied) = (0, true);
            return;
        }

        EstimateGeneDispersion(gene, design);
        FitGene(gene, design, prior);
    }

    // Love et al., "Automatic independent filtering": among 50 quantiles of the mean count the lowest cutoff whose number of
    // rejections is within one residual deviation of the maximum of a LOWESS curve.
    private static double[] AdjustWithIndependentFiltering(List<CountFit> genes, double[] pValues, double alpha)
    {
        const int CutoffCount = 50;
        const int FewRejections = 10;
        double[] means = genes.Select(g => g.BaseMean).ToArray();
        double lowest = means.Count(m => m == 0) / (double)means.Length;
        double highest = lowest < 0.95 ? 0.95 : 1;
        double[] theta = Enumerable.Range(0, CutoffCount)
            .Select(i => lowest + (highest - lowest) * i / (CutoffCount - 1)).ToArray();

        double[] Adjust(double quantile)
        {
            double cutoff = StatisticsHelper.SampleQuantileType7(means, Math.Min(quantile, 1));
            return StatisticsHelper.BenjaminiHochbergAdjust(
                pValues.Select((p, i) => means[i] >= cutoff ? p : double.NaN).ToList(), ignoreNaN: true);
        }

        double[] rejections = theta.Select(t => (double)Adjust(t).Count(p => p < alpha)).ToArray();
        int chosen = 0;
        if (rejections.Max() > FewRejections)
        {
            double[] smooth = StatisticsHelper.Lowess(theta, rejections, span: 1.0 / 5);
            double deviation = Math.Sqrt(Enumerable.Range(0, CutoffCount).Where(i => rejections[i] > 0)
                .Average(i => Math.Pow(rejections[i] - smooth[i], 2)));
            chosen = Math.Max(0, Array.FindIndex(rejections, r => r > smooth.Max() - deviation));
        }

        return Adjust(theta[chosen]);
    }
}
