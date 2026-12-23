namespace Seqeron.Genomics.Annotation;

// Differential expression of raw read counts with the negative binomial model of DESeq2 (Love, Huber & Anders 2014, Genome
// Biology 15:550), for the comparison of two groups. Written from the Methods section of the paper; constants the paper leaves
// open follow PyDESeq2 (Muzellec et al. 2023, MIT licence) or were found by comparison with the output of DESeq2 1.42.0. No code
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
    /// <param name="IsSignificant">Both the fold-change and the adjusted-p criterion hold.</param>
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
    private const double CoefficientRidge = 1e-6;
    private const int CoefficientCount = 2; // intercept and condition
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
    /// <param name="log2FoldChangeThreshold">Minimum |log2 fold change| of a significant gene.</param>
    /// <param name="filterOutliers">Detect count outliers by Cook's distance: in a condition with seven or more replicates they
    /// are replaced and the gene is fitted again, otherwise a gene with an outlier gets no p-value.</param>
    /// <param name="independentFiltering">Leave out genes with low mean counts from the multiple-testing correction where that
    /// increases the number of significant genes.</param>
    /// <remarks>
    /// Love et al. (2014), Methods. The fold change is the maximum-likelihood estimate (no fold-change shrinkage), as
    /// <c>results()</c> of DESeq2 since version 1.16. Differences from the R package: with three or fewer residual degrees of
    /// freedom the prior variance of the dispersions is fitted to the exact density of the residuals instead of a simulated one,
    /// and dispersions are the exact maxima of their likelihood, where the line search of DESeq2 can stop earlier.
    /// </remarks>
    /// <exception cref="ArgumentException">Genes with different numbers of samples, a condition without samples, no replicate,
    /// invalid counts, or no gene with reads in every sample.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count above 2^53, where doubles stop being exact integers.</exception>
    public static IReadOnlyList<CountDifferentialExpression> FindDifferentiallyExpressedFromCounts(
        IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes,
        double alpha = 0.05,
        double log2FoldChangeThreshold = 1.0,
        bool filterOutliers = true,
        bool independentFiltering = true)
    {
        ArgumentNullException.ThrowIfNull(genes);
        var input = genes.ToList();
        if (input.Count == 0) return [];

        var design = CountDesign.Create(input);
        var fits = input.Select(g => new CountFit(g.Condition1.Concat(g.Condition2).ToArray())).ToList();
        var expressed = fits.Where(f => f.Counts.Any(c => c > 0)).ToList();

        foreach (CountFit fit in expressed) EstimateGeneDispersion(fit, design);
        DispersionPrior prior = DispersionPrior.Estimate(expressed, design);
        foreach (CountFit unexpressed in fits.Except(expressed)) unexpressed.Effect = double.NaN;
        foreach (CountFit fit in expressed)
        {
            FitCoefficients(fit, design, prior);
            WaldTest(fit, design);
        }

        if (filterOutliers) HandleOutliers(expressed, design, prior);

        double[] adjusted = independentFiltering
            ? AdjustWithIndependentFiltering(fits, alpha)
            : StatisticsHelper.BenjaminiHochbergAdjust(fits.Select(f => f.PValue).ToList(), ignoreNaN: true);

        return input.Select((g, i) => new CountDifferentialExpression(
            g.GeneId,
            fits[i].BaseMean,
            fits[i].Effect / Math.Log(2),
            fits[i].StandardError / Math.Log(2),
            fits[i].Dispersion,
            fits[i].PValue,
            adjusted[i],
            Math.Abs(fits[i].Effect / Math.Log(2)) >= log2FoldChangeThreshold && adjusted[i] < alpha,
            RegulationOf(fits[i].Effect))).ToList();
    }

    /// <summary>Samples of the two conditions: condition 1 first, then condition 2.</summary>
    private sealed record CountDesign(double[] SizeFactors, int FirstCount)
    {
        public int SampleCount => SizeFactors.Length;
        public int ResidualDf => SampleCount - CoefficientCount;
        public double MaxDispersion => Math.Max(10, SampleCount);

        public int Replicates(int sample) => sample < FirstCount ? FirstCount : SampleCount - FirstCount;

        public double[] Normalize(double[] counts) => counts.Select((c, j) => c / SizeFactors[j]).ToArray();

        public static CountDesign Create(
            List<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)> genes)
        {
            int first = genes[0].Condition1.Count, second = genes[0].Condition2.Count;
            if (genes.Any(g => g.Condition1.Count != first || g.Condition2.Count != second))
                throw new ArgumentException("Every gene must have the same samples.", nameof(genes));
            if (first == 0 || second == 0 || first + second <= CoefficientCount)
                throw new ArgumentException("Both conditions need a sample and at least one needs a replicate.", nameof(genes));
            if (genes.Any(g => g.Condition1.Concat(g.Condition2).Any(count => count > MaxCount)))
                throw new ArgumentOutOfRangeException(nameof(genes), "Counts above 2^53 are not supported.");

            var samples = Enumerable.Range(0, first + second)
                .Select(j => (IReadOnlyList<double>)genes
                    .Select(g => j < first ? g.Condition1[j] : g.Condition2[j - first]).ToArray())
                .ToList();
            return new CountDesign(CalculateSizeFactors(samples).ToArray(), first);
        }
    }

    /// <summary>State of the model of one gene; coefficients are on the natural log scale.</summary>
    private sealed class CountFit(double[] counts)
    {
        public double[] Counts { get; set; } = counts;
        public double BaseMean { get; set; }
        public double[] GroupMeans { get; set; } = [];
        public double GeneDispersion { get; set; } = double.NaN;
        public double Dispersion { get; set; } = double.NaN;
        public double Intercept { get; set; }
        public double Effect { get; set; }
        public double StandardError { get; set; } = double.NaN;
        public double PValue { get; set; } = double.NaN;
    }

    // Trend of the dispersion over the mean normalised count, and the log-normal prior of the dispersions around it.
    private sealed record DispersionPrior(Func<double, double> Trend, double ResidualDeviation, double Variance)
    {
        public static DispersionPrior Estimate(List<CountFit> genes, CountDesign design)
        {
            var informative = genes.Where(g => g.GeneDispersion >= 100 * MinDispersion).ToList();
            var trend = new DispersionPrior(
                FitParametricTrend(genes) ?? FitLocalTrend(informative) ?? MeanDispersion(genes), 0, SmallestPriorVariance);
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
        double[] normalized = design.Normalize(fit.Counts);
        fit.BaseMean = normalized.Average();
        double first = normalized.Take(design.FirstCount).Average(), second = normalized.Skip(design.FirstCount).Average();
        fit.GroupMeans = design.SizeFactors
            .Select((s, j) => Math.Max(s * (j < design.FirstCount ? first : second), MinFittedMean)).ToArray();

        // Neither the moments nor the likelihood show overdispersion: the gene stays at the lower bound and informs neither
        // the trend nor its prior.
        double start = MomentDispersion(normalized, first, second, design);
        fit.GeneDispersion = start <= MinDispersion && MinDispersion * PoissonLimitSlope(fit, design) <= NegligibleSlope
            ? MinDispersion
            : MaximizeDispersion(fit, design, Math.Clamp(start, MinDispersion, design.MaxDispersion), prior: null);
    }

    // Derivative of the Cox-Reid adjusted log-likelihood with respect to α at α = 0:
    // ½·Σ[(k − μ)² − k] + ½·Σ over groups of Σμ²/Σμ.
    private static double PoissonLimitSlope(CountFit fit, CountDesign design)
    {
        double likelihood = fit.Counts.Zip(fit.GroupMeans, (count, mean) => Math.Pow(count - mean, 2) - count).Sum();
        double adjustment = new[] { fit.GroupMeans[..design.FirstCount], fit.GroupMeans[design.FirstCount..] }
            .Sum(means => means.Sum(m => m * m) / means.Sum());
        return 0.5 * (likelihood + adjustment);
    }

    // Starting value: the smaller of the estimates from the within-group residuals and from the overall mean and variance.
    private static double MomentDispersion(double[] normalized, double firstMean, double secondMean, CountDesign design)
    {
        double withinGroups = normalized.Select((value, j) =>
        {
            double mean = Math.Max(j < design.FirstCount ? firstMean : secondMean, 1);
            return (Math.Pow(value - mean, 2) - mean) / (mean * mean);
        }).Sum() / design.ResidualDf;
        double overallMean = normalized.Average();
        double overall = (StatisticsHelper.RSampleVariance(normalized)
                          - design.SizeFactors.Average(s => 1 / s) * overallMean) / (overallMean * overallMean);
        return Math.Min(withinGroups, overall);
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

        double Loss(double logDispersion)
        {
            double value = -CoxReidLogLikelihood(fit.Counts, fit.GroupMeans, Math.Exp(logDispersion), design.FirstCount);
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

    // ln NB(counts; means, α) up to a constant, minus ½·ln det(XᵀWX); for two groups the determinant is the product of the
    // group sums of the weights W = 1/(1/μ + α).
    private static double CoxReidLogLikelihood(double[] counts, double[] means, double dispersion, int firstCount)
    {
        double logLikelihood = 0, firstWeight = 0, secondWeight = 0;
        for (int j = 0; j < counts.Length; j++)
        {
            logLikelihood += StatisticsHelper.LogRisingFactorialRatio(counts[j], 1 / dispersion) + counts[j] * Math.Log(means[j])
                             - (counts[j] + 1 / dispersion) * StatisticsHelper.Log1P(dispersion * means[j]);
            double weight = means[j] / (1 + dispersion * means[j]);
            if (j < firstCount) firstWeight += weight;
            else secondWeight += weight;
        }

        return logLikelihood - 0.5 * Math.Log(firstWeight * secondWeight);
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

    // Final dispersion (posterior mode, or the gene's own for a dispersion outlier) and the coefficients by iteratively
    // reweighted least squares.
    private static void FitCoefficients(CountFit fit, CountDesign design, DispersionPrior prior)
    {
        fit.Dispersion = MaximizeDispersion(fit, design, prior.Trend(fit.BaseMean), prior);
        if (Math.Log(fit.GeneDispersion) > Math.Log(prior.Trend(fit.BaseMean)) + 2 * prior.ResidualDeviation)
            fit.Dispersion = fit.GeneDispersion;

        // For two groups the normal equations with the ridge are those of a 2×2 system in the group sums. The iteration starts at
        // the maximum of each group: from the mean of the logarithms it can diverge when the dispersion is large.
        const int MaxIterations = 250;
        const double Tolerance = 1e-12;
        const double StartOffset = 0.1; // keeps the logarithm finite in a group without reads
        double intercept = Math.Log(GroupMean(fit, design, 0, design.FirstCount) + StartOffset);
        double effect = Math.Log(GroupMean(fit, design, design.FirstCount, fit.Counts.Length) + StartOffset) - intercept;
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            double w1 = 0, w2 = 0, wz1 = 0, wz2 = 0;
            for (int j = 0; j < fit.Counts.Length; j++)
            {
                double mean = FittedMean(design, j, intercept, effect);
                double weight = mean / (1 + mean * fit.Dispersion);
                double z = Math.Log(mean / design.SizeFactors[j]) + (fit.Counts[j] - mean) / mean;
                if (j < design.FirstCount) { w1 += weight; wz1 += weight * z; }
                else { w2 += weight; wz2 += weight * z; }
            }

            double a = w1 + w2 + CoefficientRidge, d = w2 + CoefficientRidge;
            double determinant = a * d - w2 * w2;
            double nextIntercept = (d * (wz1 + wz2) - w2 * wz2) / determinant;
            double nextEffect = (a * wz2 - w2 * (wz1 + wz2)) / determinant;
            bool converged = Math.Abs(nextIntercept - intercept) + Math.Abs(nextEffect - effect) < Tolerance;
            (intercept, effect) = (nextIntercept, nextEffect);
            if (converged) break;
        }

        (fit.Intercept, fit.Effect) = (intercept, effect);
    }

    // Maximum-likelihood mean q of the samples [from, to) at the final dispersion, on the scale of the normalised counts: the only
    // root of the decreasing function Σ (k − sq)/(1 + αsq), by bisection to the last bit.
    private static double GroupMean(CountFit fit, CountDesign design, int from, int to)
    {
        double low = double.PositiveInfinity, high = 0;
        for (int j = from; j < to; j++)
        {
            double value = fit.Counts[j] / design.SizeFactors[j];
            (low, high) = (Math.Min(low, value), Math.Max(high, value));
        }

        while (true)
        {
            double middle = low + (high - low) / 2, score = 0;
            if (middle <= low || middle >= high) return middle;
            for (int j = from; j < to; j++)
            {
                double mean = design.SizeFactors[j] * middle;
                score += (fit.Counts[j] - mean) / (1 + fit.Dispersion * mean);
            }

            if (score > 0) low = middle;
            else high = middle;
        }
    }

    private static double FittedMean(CountDesign design, int sample, double intercept, double effect) =>
        Math.Max(design.SizeFactors[sample] * Math.Exp(sample < design.FirstCount ? intercept : intercept + effect), MinFittedMean);

    private static (double First, double Second) WeightSums(CountFit fit, CountDesign design)
    {
        double first = 0, second = 0;
        for (int j = 0; j < fit.Counts.Length; j++)
        {
            double mean = FittedMean(design, j, fit.Intercept, fit.Effect);
            double weight = mean / (1 + mean * fit.Dispersion);
            if (j < design.FirstCount) first += weight;
            else second += weight;
        }

        return (first, second);
    }

    // Covariance H·(XᵀWX)·H with H = (XᵀWX + λI)⁻¹ (Love et al., "Wald test").
    private static void WaldTest(CountFit fit, CountDesign design)
    {
        var (w1, w2) = WeightSums(fit, design);
        double a = w1 + w2 + CoefficientRidge, d = w2 + CoefficientRidge;
        double determinant = a * d - w2 * w2;
        double h0 = -w2 / determinant, h1 = a / determinant;
        fit.StandardError = Math.Sqrt(h0 * h0 * (w1 + w2) + 2 * h0 * h1 * w2 + h1 * h1 * w2);
        fit.PValue = StatisticsHelper.Erfc(Math.Abs(fit.Effect / fit.StandardError) / Math.Sqrt(2));
    }

    // Count outliers by Cook's distance (Love et al., "Cook's distance for outlier detection").
    private static void HandleOutliers(List<CountFit> genes, CountDesign design, DispersionPrior prior)
    {
        // 99 % quantile of F(2, m − 2), which has a closed form for 2 numerator degrees of freedom.
        double cutoff = design.ResidualDf / 2.0 * (Math.Pow(0.01, -2.0 / design.ResidualDf) - 1);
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
                .Any(j => cooks[j] > cutoff && design.Replicates(j) >= 3 && !replaceable(j));
            // Not an outlier when at least three samples have higher counts than the one with the largest distance.
            int worst = Array.IndexOf(cooks, cooks.Max());
            if (remaining && original.Count(c => c > original[worst]) < 3) gene.PValue = double.NaN;
        }
    }

    private static double[] CooksDistances(CountFit fit, CountDesign design)
    {
        double dispersion = RobustDispersion(design.Normalize(fit.Counts), design);
        var (w1, w2) = WeightSums(fit, design);
        double a = w1 + w2 + CoefficientRidge, d = w2 + CoefficientRidge;
        double determinant = a * d - w2 * w2;
        return fit.Counts.Select((count, j) =>
        {
            bool first = j < design.FirstCount;
            double floored = FittedMean(design, j, fit.Intercept, fit.Effect);
            double leverage = floored / (1 + floored * fit.Dispersion) * (first ? d : a + d - 2 * w2) / determinant;
            double mean = design.SizeFactors[j] * Math.Exp(first ? fit.Intercept : fit.Intercept + fit.Effect);
            double variance = mean + dispersion * mean * mean;
            return Math.Pow(count - mean, 2) / variance / CoefficientCount * leverage / Math.Pow(1 - leverage, 2);
        }).ToArray();
    }

    // Moment estimate of the dispersion from trimmed variances, so that an outlier does not hide itself.
    private static double RobustDispersion(double[] normalized, CountDesign design)
    {
        const double SmallestRobustDispersion = 0.04;
        double[][] groups = new[] { normalized[..design.FirstCount], normalized[design.FirstCount..] }
            .Where(g => g.Length >= 3).ToArray();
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
        double replacement = TrimmedMean(design.Normalize(gene.Counts), 0.2);
        gene.Counts = gene.Counts
            .Select((c, j) => isOutlier(j) ? Math.Floor(replacement * design.SizeFactors[j]) : c).ToArray();
        if (gene.Counts.All(c => c == 0))
        {
            (gene.BaseMean, gene.Intercept, gene.Effect, gene.StandardError, gene.PValue) = (0, 0, 0, 0, 1);
            return;
        }

        EstimateGeneDispersion(gene, design);
        FitCoefficients(gene, design, prior);
        WaldTest(gene, design);
    }

    // Love et al., "Automatic independent filtering": among 50 quantiles of the mean count the lowest cutoff whose number of
    // rejections is within one residual deviation of the maximum of a LOWESS curve.
    private static double[] AdjustWithIndependentFiltering(List<CountFit> genes, double alpha)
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
                genes.Select(g => g.BaseMean >= cutoff ? g.PValue : double.NaN).ToList(), ignoreNaN: true);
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
