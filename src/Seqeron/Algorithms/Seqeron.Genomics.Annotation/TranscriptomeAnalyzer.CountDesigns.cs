namespace Seqeron.Genomics.Annotation;

// Negative binomial model of read counts for any design matrix: covariates, more than two groups, contrasts and the likelihood-ratio
// test (Love, Huber & Anders 2014, Genome Biology 15:550, "Contrasts", "Wald test", "Hypothesis tests for differential expression").
// Details that the paper leaves open follow PyDESeq2 0.7.0 (MIT licence, see Data/TranscriptomeAnalyzer.LICENSE.md) and the manual pages of DESeq2. Oracles:
// tools/review/oracles/B19/diff_design_oracle.R and diff_design_oracle.py.
public static partial class TranscriptomeAnalyzer
{
    /// <summary>One variable of a design, with a value for every sample. Created by <see cref="Factor"/> or
    /// <see cref="Covariate"/>.</summary>
    public sealed class CountModelVariable
    {
        private CountModelVariable(string name, IReadOnlyList<string> levels, IReadOnlyList<string>? sampleLevels, IReadOnlyList<double[]> columns)
        {
            (Name, Levels, SampleLevels, Columns) = (name, levels, sampleLevels, columns);
        }

        /// <summary>Name of the variable.</summary>
        public string Name { get; }

        /// <summary>Levels of a factor, the reference first; empty for a covariate.</summary>
        public IReadOnlyList<string> Levels { get; }

        internal IReadOnlyList<string>? SampleLevels { get; }
        internal IReadOnlyList<double[]> Columns { get; }

        /// <summary>
        /// Categorical variable with treatment coding: one coefficient per level other than the reference, the log fold change of
        /// that level over the reference, named <c>name_level_vs_reference</c>.
        /// </summary>
        /// <param name="name">Name of the variable.</param>
        /// <param name="sampleLevels">Level of every sample.</param>
        /// <param name="reference">Reference level; the first in ordinal order by default.</param>
        /// <exception cref="ArgumentException">Fewer than two levels, or an unknown reference.</exception>
        public static CountModelVariable Factor(string name, IReadOnlyList<string> sampleLevels, string? reference = null)
        {
            ArgumentException.ThrowIfNullOrEmpty(name);
            ArgumentNullException.ThrowIfNull(sampleLevels);
            var ordered = sampleLevels.Distinct().Order(StringComparer.Ordinal).ToList();
            if (ordered.Count < 2)
                throw new ArgumentException($"Factor '{name}' needs at least two levels.", nameof(sampleLevels));
            if (reference is not null && !ordered.Contains(reference))
                throw new ArgumentException($"Factor '{name}' has no level '{reference}'.", nameof(reference));
            reference ??= ordered[0];
            var levels = ordered.Where(l => l == reference).Concat(ordered.Where(l => l != reference)).ToList();
            var columns = levels.Skip(1).Select(level => sampleLevels.Select(l => l == level ? 1.0 : 0.0).ToArray()).ToList();
            return new CountModelVariable(name, levels, sampleLevels.ToArray(), columns);
        }

        /// <summary>
        /// Numeric variable with one coefficient, the log fold change per unit. Values far from 0 compared with their spread should be
        /// centred for the accuracy of the fit.
        /// </summary>
        /// <param name="name">Name of the variable and of its coefficient.</param>
        /// <param name="values">Value of every sample.</param>
        public static CountModelVariable Covariate(string name, IReadOnlyList<double> values)
        {
            ArgumentException.ThrowIfNullOrEmpty(name);
            ArgumentNullException.ThrowIfNull(values);
            return new CountModelVariable(name, [], null, [values.ToArray()]);
        }

        internal IEnumerable<string> CoefficientNames =>
            Levels.Count == 0 ? [Name] : Levels.Skip(1).Select(level => $"{Name}_{level}_vs_{Levels[0]}");
    }

    /// <summary>Linear combination of the coefficients of a design. Created by <see cref="CountModelDesign"/>.</summary>
    public sealed class CountModelContrast
    {
        internal CountModelContrast(CountModelDesign design, double[] weights, IReadOnlyList<int>? comparedSamples)
        {
            (Design, WeightValues, ComparedSamples) = (design, weights, comparedSamples);
        }

        /// <summary>Weight of every coefficient.</summary>
        public IReadOnlyList<double> Weights => WeightValues;

        internal CountModelDesign Design { get; }
        internal double[] WeightValues { get; }

        /// <summary>Samples of the two compared levels; null for a contrast that does not compare two levels.</summary>
        internal IReadOnlyList<int>? ComparedSamples { get; }
    }

    /// <summary>Design matrix of a count model: a row for every sample, a column for every coefficient.</summary>
    public sealed class CountModelDesign
    {
        private const string InterceptName = "Intercept";
        // Smallest 1 − R² of a column on the preceding ones.
        private const double CollinearityTolerance = 1e-12;
        private readonly IReadOnlyList<CountModelVariable> _variables;

        private CountModelDesign(IReadOnlyList<string> names, double[][] rows, IReadOnlyList<CountModelVariable> variables)
        {
            if (rows.Length == 0 || names.Count == 0)
                throw new ArgumentException("A design needs samples and coefficients.");
            if (names.Distinct().Count() != names.Count)
                throw new ArgumentException("The names of the coefficients must be unique.");
            if (rows.Any(row => !row.All(double.IsFinite)))
                throw new ArgumentException("The values of a design must be finite.");
            if (!StatisticsHelper.TryCholesky(CrossProduct(rows, _ => 1), CollinearityTolerance, out _))
                throw new ArgumentException("The design does not have full rank: a coefficient is a combination of the others.");
            (CoefficientNames, Rows, _variables) = (names, rows, variables);
        }

        /// <summary>Names of the coefficients, in the order of the columns.</summary>
        public IReadOnlyList<string> CoefficientNames { get; }

        /// <summary>Number of samples.</summary>
        public int SampleCount => Rows.Length;

        internal double[][] Rows { get; }

        /// <summary>
        /// Additive design: an intercept and the coefficients of the variables, as the R formula <c>~ a + b</c>. For a design
        /// without variables use <see cref="InterceptOnly"/>.
        /// </summary>
        /// <exception cref="ArgumentException">Different numbers of samples, or variables that determine each other.</exception>
        public static CountModelDesign Create(params CountModelVariable[] variables)
        {
            ArgumentNullException.ThrowIfNull(variables);
            if (variables.Length == 0)
                throw new ArgumentException("At least one variable is needed.", nameof(variables));
            var columns = variables.SelectMany(v => v.Columns).ToList();
            int samples = columns[0].Length;
            if (columns.Any(c => c.Length != samples))
                throw new ArgumentException("Every variable must have a value for every sample.", nameof(variables));
            return new CountModelDesign(
                variables.SelectMany(v => v.CoefficientNames).Prepend(InterceptName).ToList(),
                Enumerable.Range(0, samples).Select(j => columns.Select(c => c[j]).Prepend(1).ToArray()).ToArray(),
                variables.ToList());
        }

        /// <summary>Design with one mean for all samples: the usual reduced model of a likelihood-ratio test.</summary>
        public static CountModelDesign InterceptOnly(int sampleCount) =>
            new([InterceptName], Enumerable.Range(0, sampleCount).Select(_ => new[] { 1.0 }).ToArray(), []);

        /// <summary>Any design matrix, for example with interactions (samples × coefficients).</summary>
        /// <exception cref="ArgumentException">Not one name per column, or a matrix without full column rank.</exception>
        public static CountModelDesign FromMatrix(IReadOnlyList<string> coefficientNames, double[,] matrix)
        {
            ArgumentNullException.ThrowIfNull(coefficientNames);
            ArgumentNullException.ThrowIfNull(matrix);
            if (coefficientNames.Count != matrix.GetLength(1))
                throw new ArgumentException("Every column needs a name.", nameof(coefficientNames));
            return new CountModelDesign(
                coefficientNames.ToList(),
                Enumerable.Range(0, matrix.GetLength(0))
                    .Select(j => Enumerable.Range(0, matrix.GetLength(1)).Select(i => matrix[j, i]).ToArray()).ToArray(),
                []);
        }

        /// <summary>Log fold change of one level of a factor over another, for any two levels.</summary>
        /// <exception cref="ArgumentException">Unknown factor or level, or the same level twice.</exception>
        public CountModelContrast Contrast(string factor, string numerator, string denominator)
        {
            CountModelVariable variable = _variables.FirstOrDefault(v => v.Name == factor && v.SampleLevels is not null)
                ?? throw new ArgumentException($"The design has no factor '{factor}'.", nameof(factor));
            foreach (string level in new[] { numerator, denominator })
            {
                if (!variable.Levels.Contains(level))
                    throw new ArgumentException($"Factor '{factor}' has no level '{level}'.");
            }

            if (numerator == denominator)
                throw new ArgumentException("A contrast compares two different levels.", nameof(denominator));

            var weights = new double[CoefficientNames.Count];
            void Add(string level, double weight)
            {
                if (level != variable.Levels[0]) weights[IndexOf($"{factor}_{level}_vs_{variable.Levels[0]}")] = weight;
            }

            Add(numerator, 1);
            Add(denominator, -1);
            var samples = Enumerable.Range(0, SampleCount)
                .Where(j => variable.SampleLevels![j] == numerator || variable.SampleLevels[j] == denominator).ToList();
            return new CountModelContrast(this, weights, samples);
        }

        /// <summary>A single coefficient.</summary>
        /// <exception cref="ArgumentException">Unknown coefficient.</exception>
        public CountModelContrast Contrast(string coefficient)
        {
            var weights = new double[CoefficientNames.Count];
            weights[IndexOf(coefficient)] = 1;
            return new CountModelContrast(this, weights, null);
        }

        /// <summary>Any linear combination of the coefficients.</summary>
        /// <exception cref="ArgumentException">Not one finite weight per coefficient, or only zeros.</exception>
        public CountModelContrast Contrast(IReadOnlyList<double> weights)
        {
            ArgumentNullException.ThrowIfNull(weights);
            if (weights.Count != CoefficientNames.Count || !weights.All(double.IsFinite) || weights.All(w => w == 0))
                throw new ArgumentException("A contrast needs a finite weight for every coefficient, not all of them 0.", nameof(weights));
            return new CountModelContrast(this, weights.ToArray(), null);
        }

        internal int IndexOf(string coefficient)
        {
            int index = CoefficientNames.ToList().IndexOf(coefficient);
            return index >= 0
                ? index
                : throw new ArgumentException($"The design has no coefficient '{coefficient}', only {string.Join(", ", CoefficientNames)}.");
        }

        /// <summary>Every column of <paramref name="other"/> is a combination of the columns of this design.</summary>
        internal bool Contains(CountModelDesign other)
        {
            const double RelativeResidual = 1e-8;
            double[,] gram = CrossProduct(Rows, _ => 1);
            return Enumerable.Range(0, other.CoefficientNames.Count).All(i =>
            {
                double[] column = other.Rows.Select(row => row[i]).ToArray();
                double[] fit = StatisticsHelper.SolveSymmetricPositiveDefinite(gram, TransposeMultiply(Rows, column));
                double residual = column.Select((x, j) => Math.Pow(x - Dot(Rows[j], fit), 2)).Sum();
                return Math.Sqrt(residual) <= RelativeResidual * Math.Sqrt(column.Sum(x => x * x));
            });
        }
    }

    /// <summary>What a test of a fold change against a threshold θ ≥ 0 shows when it is significant (β: true log2 fold change).</summary>
    public enum FoldChangeAlternative
    {
        /// <summary>β ≠ 0. The threshold is no part of the test; it is a filter on the estimated fold change, so the adjusted p-value does
        /// not control the rate of genes with a smaller true change.</summary>
        NotZero,

        /// <summary>|β| &gt; θ.</summary>
        GreaterAbsolute,

        /// <summary>|β| &lt; θ, for genes without a relevant change; θ must be positive.</summary>
        LessAbsolute,

        /// <summary>β &gt; θ.</summary>
        Greater,

        /// <summary>β &lt; −θ.</summary>
        Less,
    }

    /// <summary>Result of the likelihood-ratio test for one gene.</summary>
    /// <param name="GeneId">Gene identifier.</param>
    /// <param name="BaseMean">Mean of the normalised counts over all samples.</param>
    /// <param name="Dispersion">Dispersion α of both models.</param>
    /// <param name="Statistic">Twice the difference of the log-likelihoods of the full and the reduced model.</param>
    /// <param name="PValue">Upper tail of the χ² distribution; NaN for a gene without reads or with a count outlier.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value; NaN as in <see cref="CountDifferentialExpression"/>.</param>
    /// <param name="IsSignificant">The adjusted p-value is below the threshold.</param>
    public readonly record struct CountLikelihoodRatio(
        string GeneId,
        double BaseMean,
        double Dispersion,
        double Statistic,
        double PValue,
        double AdjustedPValue,
        bool IsSignificant);

    /// <summary>
    /// Fits the negative binomial model of DESeq2 with any design: size factors, dispersions shrunk towards their trend, coefficients
    /// and the treatment of count outliers. The tests are methods of the result.
    /// </summary>
    /// <param name="genes">Raw (not normalised) read counts per gene, in the order of the samples of the design.</param>
    /// <param name="design">Design matrix with fewer coefficients than samples.</param>
    /// <param name="handleOutliers">Detect count outliers by Cook's distance: in a group of samples (equal rows of the design) with
    /// seven or more replicates they are replaced and the gene is fitted again, with 3 to 6 the gene gets no p-value. Smaller groups,
    /// so also most designs with a continuous covariate, are not examined.</param>
    /// <exception cref="ArgumentException">Counts that do not match the design, no residual degree of freedom, invalid counts, or no
    /// gene with reads in every sample.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count above 2^53, where doubles stop being exact integers.</exception>
    public static CountModel FitCountModel(
        IEnumerable<(string GeneId, IReadOnlyList<double> Counts)> genes, CountModelDesign design, bool handleOutliers = true)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(design);
        var input = genes.ToList();
        if (input.Any(g => g.Counts.Count != design.SampleCount))
            throw new ArgumentException("Every gene must have a count for every sample of the design.", nameof(genes));
        if (design.SampleCount <= design.CoefficientNames.Count)
            throw new ArgumentException("The dispersion needs more samples than coefficients.", nameof(design));
        if (input.Any(g => g.Counts.Any(count => count > MaxCount)))
            throw new ArgumentOutOfRangeException(nameof(genes), "Counts above 2^53 are not supported.");
        return new CountModel(input, design, handleOutliers);
    }

    private static void RequireThreshold(double log2FoldChangeThreshold, FoldChangeAlternative alternative)
    {
        if (!Enum.IsDefined(alternative))
            throw new ArgumentOutOfRangeException(nameof(alternative), alternative, "Unknown alternative hypothesis.");
        if (alternative == FoldChangeAlternative.NotZero) return;
        if (!(log2FoldChangeThreshold >= 0) || double.IsInfinity(log2FoldChangeThreshold))
            throw new ArgumentOutOfRangeException(
                nameof(log2FoldChangeThreshold), log2FoldChangeThreshold, "A tested threshold must be finite and not negative.");
        if (alternative == FoldChangeAlternative.LessAbsolute && log2FoldChangeThreshold == 0)
            throw new ArgumentOutOfRangeException(
                nameof(log2FoldChangeThreshold), log2FoldChangeThreshold, "No fold change is smaller than 0 in absolute value.");
    }

    private static bool IsSignificant(
        double log2FoldChange, double adjustedPValue, double alpha, double log2FoldChangeThreshold, FoldChangeAlternative alternative) =>
        adjustedPValue < alpha && (alternative != FoldChangeAlternative.NotZero || Math.Abs(log2FoldChange) >= log2FoldChangeThreshold);

    /// <summary>Negative binomial model fitted to every gene. Created by <see cref="FitCountModel"/>.</summary>
    public sealed class CountModel
    {
        private readonly IReadOnlyList<string> _geneIds;
        private readonly List<CountFit> _fits;
        private readonly CountDesign? _matrix; // null without genes
        private readonly DispersionPrior? _prior;

        internal CountModel(
            List<(string GeneId, IReadOnlyList<double> Counts)> genes, CountModelDesign design, bool handleOutliers)
        {
            Design = design;
            _geneIds = genes.Select(g => g.GeneId).ToList();
            _fits = genes.Select(g => new CountFit(g.Counts.ToArray())).ToList();
            if (genes.Count == 0) return;

            var samples = Enumerable.Range(0, design.SampleCount)
                .Select(j => (IReadOnlyList<double>)genes.Select(g => g.Counts[j]).ToArray()).ToList();
            _matrix = new CountDesign(CalculateSizeFactors(samples).ToArray(), design.Rows);
            var expressed = _fits.Where(f => f.IsExpressed).ToList();
            foreach (CountFit fit in expressed) EstimateGeneDispersion(fit, _matrix);
            _prior = DispersionPrior.Estimate(expressed, _matrix);
            foreach (CountFit fit in expressed) FitGene(fit, _matrix, _prior);
            if (handleOutliers) HandleOutliers(expressed, _matrix, _prior);
        }

        /// <summary>The design of the model.</summary>
        public CountModelDesign Design { get; }

        /// <summary>
        /// Wald test of a contrast (Love et al., "Wald test", "Contrasts", "Composite null hypotheses"): the distance of <c>c'β</c> from the
        /// null hypothesis over <c>√(c'Σc)</c> against the standard normal distribution. A comparison of two levels that both have no reads
        /// gives the fold change 0.
        /// </summary>
        /// <param name="contrast">Contrast created by the design of this model.</param>
        /// <param name="alpha">Significance threshold of the adjusted p-value; also the target of the independent filtering.</param>
        /// <param name="log2FoldChangeThreshold">Threshold of the log2 fold change, used as <paramref name="alternative"/> says.</param>
        /// <param name="independentFiltering">Leave out genes with low mean counts from the multiple-testing correction where that
        /// increases the number of significant genes.</param>
        /// <param name="alternative">Alternative hypothesis: by default a fold change that is not 0, with the threshold as a filter on the
        /// estimates; the others test against the threshold (<c>altHypothesis</c> of <c>results()</c> in DESeq2).</param>
        /// <returns>One result per gene in the order of the input.</returns>
        /// <exception cref="ArgumentException">The contrast belongs to another design.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Unknown alternative, or one that needs another threshold.</exception>
        public IReadOnlyList<CountDifferentialExpression> WaldTest(
            CountModelContrast contrast, double alpha = 0.05, double log2FoldChangeThreshold = 0, bool independentFiltering = true,
            FoldChangeAlternative alternative = FoldChangeAlternative.NotZero)
        {
            ArgumentNullException.ThrowIfNull(contrast);
            RequireThreshold(log2FoldChangeThreshold, alternative);
            if (!ReferenceEquals(contrast.Design, Design))
                throw new ArgumentException("The contrast belongs to another design.", nameof(contrast));

            var tests = _fits.Select(fit => Test(fit, contrast, log2FoldChangeThreshold * Math.Log(2), alternative)).ToList();
            double[] pValues = tests.Select(t => t.PValue).ToArray();
            double[] adjusted = Adjust(pValues, alpha, independentFiltering);
            return tests.Select((test, i) =>
            {
                double log2FoldChange = test.Effect / Math.Log(2);
                return new CountDifferentialExpression(
                    _geneIds[i], _fits[i].BaseMean, log2FoldChange, test.StandardError / Math.Log(2), _fits[i].Dispersion,
                    pValues[i], adjusted[i], IsSignificant(log2FoldChange, adjusted[i], alpha, log2FoldChangeThreshold, alternative),
                    RegulationOf(log2FoldChange));
            }).ToList();
        }

        private static (double Effect, double StandardError, double PValue) Test(
            CountFit fit, CountModelContrast contrast, double threshold, FoldChangeAlternative alternative)
        {
            if (!fit.IsExpressed) return (double.NaN, double.NaN, double.NaN);
            if (fit.IsEmptied) return (0, 0, 1);

            double[] weights = contrast.WeightValues;
            double effect = contrast.ComparedSamples is { } samples && samples.All(j => fit.Counts[j] == 0)
                ? 0
                : Dot(weights, fit.Coefficients);
            double standardError = Math.Sqrt(Dot(weights, Multiply(fit.Covariance, weights)));
            return (effect, standardError, fit.HasOutlier ? double.NaN : WaldPValue(effect, standardError, threshold, alternative));
        }

        // Love et al., "Composite null hypotheses". A null hypothesis with two sides is replaced by the two at its limits ±θ.
        private static double WaldPValue(double effect, double standardError, double threshold, FoldChangeAlternative alternative)
        {
            double UpperTail(double distance) => StatisticsHelper.Erfc(distance / standardError / Math.Sqrt(2)) / 2;
            return alternative switch
            {
                FoldChangeAlternative.NotZero => 2 * UpperTail(Math.Abs(effect)),
                FoldChangeAlternative.GreaterAbsolute => 2 * UpperTail(Math.Max(Math.Abs(effect) - threshold, 0)),
                FoldChangeAlternative.LessAbsolute => UpperTail(threshold - Math.Abs(effect)), // the larger of the two one-sided tests
                FoldChangeAlternative.Greater => UpperTail(effect - threshold),
                _ => UpperTail(-threshold - effect),
            };
        }

        /// <summary>
        /// Likelihood-ratio test of all coefficients that a reduced design leaves out (manual page of <c>nbinomLRT</c> of DESeq2), for
        /// example of any difference between more than two groups. The reduced model has the dispersions of the full one; twice the
        /// difference of the log-likelihoods is compared with the χ² distribution on the difference of the numbers of coefficients.
        /// </summary>
        /// <param name="reducedDesign">Design whose columns are combinations of those of the full design.</param>
        /// <param name="alpha">Significance threshold of the adjusted p-value; also the target of the independent filtering.</param>
        /// <param name="independentFiltering">As in <see cref="WaldTest"/>.</param>
        /// <remarks>Both models are fitted by iteration. DESeq2 and PyDESeq2 take the mean of the normalised counts as the only
        /// coefficient of an intercept-only reduced model, which is the maximum of the likelihood only for equal size factors, so their
        /// statistic is a little larger there.</remarks>
        /// <exception cref="ArgumentException">The reduced design is not nested in the full one.</exception>
        public IReadOnlyList<CountLikelihoodRatio> LikelihoodRatioTest(
            CountModelDesign reducedDesign, double alpha = 0.05, bool independentFiltering = true)
        {
            ArgumentNullException.ThrowIfNull(reducedDesign);
            int degreesOfFreedom = Design.CoefficientNames.Count - reducedDesign.CoefficientNames.Count;
            if (reducedDesign.SampleCount != Design.SampleCount || degreesOfFreedom <= 0 || !Design.Contains(reducedDesign))
                throw new ArgumentException("The reduced design must be nested in the design of the model.", nameof(reducedDesign));
            if (_matrix is null) return [];

            var reduced = new CountDesign(_matrix.SizeFactors, reducedDesign.Rows);
            double[] ridge = UniformRidge(reduced);
            double[] statistics = _fits.Select(fit =>
            {
                if (!fit.IsExpressed) return double.NaN;
                if (fit.IsEmptied) return 0;
                double[] coefficients = FitCoefficients(fit.Counts, fit.Dispersion, reduced, ridge);
                double difference = LogLikelihoodOf(fit, _matrix, fit.Coefficients) - LogLikelihoodOf(fit, reduced, coefficients);
                return Math.Max(2 * difference, 0);
            }).ToArray();
            double[] pValues = statistics.Select((statistic, i) => double.IsNaN(statistic) || _fits[i].HasOutlier
                ? double.NaN
                : StatisticsHelper.RegularizedGammaQ(degreesOfFreedom / 2.0, statistic / 2)).ToArray();
            double[] adjusted = Adjust(pValues, alpha, independentFiltering);
            return _fits.Select((fit, i) => new CountLikelihoodRatio(
                _geneIds[i], fit.BaseMean, fit.Dispersion, statistics[i], pValues[i], adjusted[i], adjusted[i] < alpha)).ToList();
        }

        private static double LogLikelihoodOf(CountFit fit, CountDesign design, double[] coefficients) => LogLikelihood(
            fit.Counts, j => design.SizeFactors[j] * Math.Exp(design.Predict(j, coefficients)), fit.Dispersion);

        /// <summary>
        /// Shrinks the fold changes of one coefficient towards 0, strongly where the counts carry little information.
        /// </summary>
        /// <param name="coefficient">Name of the coefficient.</param>
        /// <param name="prior">Normal prior of Love et al. (2014) or Cauchy prior of Zhu et al. (2019).</param>
        /// <returns>The scale of the prior, estimated from all genes, and the mode and deviation of the posterior distributions.
        /// </returns>
        /// <exception cref="ArgumentException">Unknown coefficient or prior.</exception>
        public FoldChangeShrinkage ShrinkFoldChanges(string coefficient, FoldChangePrior prior = FoldChangePrior.Cauchy)
        {
            int index = Design.IndexOf(coefficient);
            if (prior is not (FoldChangePrior.Normal or FoldChangePrior.Cauchy))
                throw new ArgumentException("A prior is needed to shrink fold changes.", nameof(prior));
            if (_matrix is null) return new FoldChangeShrinkage(double.NaN, []);

            var (scale, posteriors) = prior == FoldChangePrior.Normal
                ? ShrinkWithNormalPrior(_fits, _matrix, _prior!, index)
                : ShrinkWithCauchyPrior(_fits, _matrix, index);
            double[] falseSignRates = posteriors.Select(FalseSignRate).ToArray();
            double[] sValues = SValues(falseSignRates);
            return new FoldChangeShrinkage(scale / Math.Log(2), posteriors.Select((posterior, i) => new ShrunkenFoldChange(
                _geneIds[i], posterior.Mode / Math.Log(2), posterior.Deviation / Math.Log(2), falseSignRates[i], sValues[i])).ToList());
        }

        private double[] Adjust(double[] pValues, double alpha, bool independentFiltering) => independentFiltering && _fits.Count > 0
            ? AdjustWithIndependentFiltering(_fits, pValues, alpha)
            : StatisticsHelper.BenjaminiHochbergAdjust(pValues, ignoreNaN: true);
    }
}
