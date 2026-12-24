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
        private readonly Func<(CountModelDesign Design, int Index)> _asCoefficient;
        private readonly IReadOnlyList<int>? _comparedSamples; // of the two compared levels

        internal CountModelContrast(
            CountModelDesign design, double[] weights, Func<(CountModelDesign, int)> asCoefficient, IReadOnlyList<int>? comparedSamples = null)
        {
            (Design, WeightValues, _asCoefficient, _comparedSamples) = (design, weights, asCoefficient, comparedSamples);
        }

        /// <summary>Weight of every coefficient.</summary>
        public IReadOnlyList<double> Weights => WeightValues;

        internal CountModelDesign Design { get; }
        internal double[] WeightValues { get; }

        /// <summary>The contrast compares two levels of a factor that both have no reads: the fold change is 0.</summary>
        internal bool ComparesEmptyLevels(double[] counts) => _comparedSamples is { } samples && samples.All(j => counts[j] == 0);

        /// <summary>The contrast was given by the name of a coefficient.</summary>
        internal bool IsCoefficient { get; init; }

        /// <summary>Design of the same model in which the contrast is the coefficient with the given index.</summary>
        internal (CountModelDesign Design, int Index) AsCoefficient() => _asCoefficient();
    }

    /// <summary>Design matrix of a count model: a row for every sample, a column for every coefficient.</summary>
    public sealed class CountModelDesign
    {
        private const string InterceptName = "Intercept";
        private readonly IReadOnlyList<CountModelVariable> _variables;

        private CountModelDesign(IReadOnlyList<string> names, double[][] rows, IReadOnlyList<CountModelVariable> variables)
        {
            if (rows.Length == 0 || names.Count == 0)
                throw new ArgumentException("A design needs samples and coefficients.");
            if (names.Distinct().Count() != names.Count)
                throw new ArgumentException("The names of the coefficients must be unique.");
            if (rows.Any(row => !row.All(double.IsFinite)))
                throw new ArgumentException("The values of a design must be finite.");
            if (!HasFullRank(rows))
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
            return new CountModelContrast(this, weights, WithReference, samples);

            (CountModelDesign, int) WithReference()
            {
                if (denominator == variable.Levels[0]) return (this, IndexOf($"{factor}_{numerator}_vs_{denominator}"));
                CountModelDesign design = Create(_variables.Select(v =>
                    v == variable ? CountModelVariable.Factor(factor, variable.SampleLevels!, denominator) : v).ToArray());
                return (design, design.IndexOf($"{factor}_{numerator}_vs_{denominator}"));
            }
        }

        /// <summary>A single coefficient.</summary>
        /// <exception cref="ArgumentException">Unknown coefficient.</exception>
        public CountModelContrast Contrast(string coefficient)
        {
            var weights = new double[CoefficientNames.Count];
            int index = IndexOf(coefficient);
            weights[index] = 1;
            return new CountModelContrast(this, weights, () => (this, index)) { IsCoefficient = true };
        }

        /// <summary>Any linear combination of the coefficients.</summary>
        /// <exception cref="ArgumentException">Not one finite weight per coefficient, or only zeros.</exception>
        public CountModelContrast Contrast(IReadOnlyList<double> weights)
        {
            ArgumentNullException.ThrowIfNull(weights);
            if (weights.Count != CoefficientNames.Count || !weights.All(double.IsFinite) || weights.All(w => w == 0))
                throw new ArgumentException("A contrast needs a finite weight for every coefficient, not all of them 0.", nameof(weights));
            double[] values = weights.ToArray();
            return new CountModelContrast(this, values, () => WithContrast(values));
        }

        // The contrast γ = Σ w_i·β_i takes the place of the coefficient k with the largest weight: β_k = (γ − Σ' w_i·β_i)/w_k.
        private (CountModelDesign Design, int Index) WithContrast(double[] weights)
        {
            int index = Enumerable.Range(0, weights.Length).MaxBy(i => Math.Abs(weights[i]));
            var names = CoefficientNames.ToArray();
            names[index] = "contrast of all coefficients";
            double[][] rows = Rows.Select(row => row
                .Select((x, i) => i == index ? x / weights[index] : x - row[index] * weights[i] / weights[index]).ToArray()).ToArray();
            return (new CountModelDesign(names, rows, []), index);
        }

        /// <summary>
        /// Parametrisation in which the normal prior shrinks a contrast. A coefficient chosen by its name keeps this design. For other
        /// contrasts every level of a factor has a coefficient, also the reference (Love et al., "Expanded design matrices"), so that the
        /// result does not depend on the reference; the matrix has no full rank and needs the prior.
        /// </summary>
        /// <returns>The matrix; for every column the contrasts of this design whose variance is that of its prior (none for the
        /// intercept, which has no prior); the weights of the contrast.</returns>
        /// <exception cref="ArgumentException">A design without variables does not tell which columns belong to one factor.</exception>
        internal (double[][] Rows, IReadOnlyList<IReadOnlyList<double[]>> Comparisons, double[] Weights) ForNormalPrior(CountModelContrast contrast)
        {
            int size = CoefficientNames.Count;
            double[] weights = contrast.WeightValues;
            if (contrast.IsCoefficient)
            {
                return (Rows, Enumerable.Range(0, size)
                    .Select(i => (IReadOnlyList<double[]>)(Rows.All(row => row[i] == 1) ? [] : [Difference(i, null)])).ToList(), weights);
            }

            if (_variables.Count == 0)
            {
                throw new ArgumentException(
                    "For a design matrix the normal prior shrinks only single coefficients; use the Cauchy prior or a design of variables.",
                    nameof(contrast));
            }

            var columns = new List<double[]> { Rows.Select(_ => 1.0).ToArray() };
            var comparisons = new List<IReadOnlyList<double[]>> { Array.Empty<double[]>() };
            var expandedWeights = new List<double> { weights[0] };
            int next = 1;
            foreach (CountModelVariable variable in _variables)
            {
                int[] own = Enumerable.Range(next, variable.Columns.Count).ToArray();
                next += own.Length;
                if (variable.SampleLevels is not { } levels)
                {
                    columns.AddRange(variable.Columns);
                    comparisons.AddRange(own.Select(i => (IReadOnlyList<double[]>)[Difference(i, null)]));
                    expandedWeights.AddRange(own.Select(i => weights[i]));
                    continue;
                }

                // The coefficients here are differences from the reference, and the intercept contains its coefficient.
                List<double[]> pairs = own.Select(i => Difference(i, null))
                    .Concat(own.SelectMany(i => own.Where(k => k < i).Select(k => Difference(i, k)))).ToList();
                foreach (string level in variable.Levels)
                {
                    columns.Add(levels.Select(l => l == level ? 1.0 : 0.0).ToArray());
                    comparisons.Add(pairs);
                }

                expandedWeights.Add(weights[0] - own.Sum(i => weights[i]));
                expandedWeights.AddRange(own.Select(i => weights[i]));
            }

            return (Enumerable.Range(0, SampleCount).Select(j => columns.Select(c => c[j]).ToArray()).ToArray(), comparisons,
                expandedWeights.ToArray());

            double[] Difference(int plus, int? minus)
            {
                var difference = new double[size];
                difference[plus] = 1;
                if (minus is { } index) difference[index] = -1;
                return difference;
            }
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
    /// <param name="normalization">Factors that make the samples comparable; <see cref="CountNormalization.MedianOfRatios"/> by
    /// default.</param>
    /// <param name="observationWeights">Weight of every count in the likelihood, one list per gene with a value for every sample, for
    /// example the probability that a zero of a single-cell experiment is no dropout (Van den Berge et al. 2018). Only the ratios of the
    /// weights of a gene matter: they are divided by the largest one. By default all are 1.</param>
    /// <remarks>
    /// The weights multiply the log-likelihood of the counts and the matrix W of the fit. The mean of the normalised counts, on which
    /// the dispersion trend and the independent filtering depend, is Σ w·k/s over the number of samples. Size factors, residual degrees
    /// of freedom and the detection of outliers do not use the weights, except that a sample of weight 0.01 or less is no replicate.
    /// A gene has no result (NaN) when its counts of positive weight do not determine all coefficients.
    /// </remarks>
    /// <exception cref="ArgumentException">Counts, factors or weights that do not match the design, no residual degree of freedom,
    /// invalid counts or weights, or no gene with reads in every sample (use <see cref="CountNormalization.PositiveCounts"/>
    /// then).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count above 2^53, where doubles stop being exact integers.</exception>
    public static CountModel FitCountModel(
        IEnumerable<(string GeneId, IReadOnlyList<double> Counts)> genes, CountModelDesign design, bool handleOutliers = true,
        CountNormalization? normalization = null, IReadOnlyList<IReadOnlyList<double>>? observationWeights = null)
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
        foreach (double count in input.SelectMany(g => g.Counts)) RequireNonNegativeFinite(count, nameof(genes));
        IReadOnlyList<double[]> factors = (normalization ?? CountNormalization.MedianOfRatios)
            .FactorsOf(input.Select(g => g.Counts).ToList(), design.SampleCount);
        return new CountModel(input, design, factors, ScaleWeights(observationWeights, input.Count, design.SampleCount), handleOutliers);
    }

    // Weights with the maximum 1 in every gene; a gene without any stays at 0.
    private static IReadOnlyList<double[]> ScaleWeights(IReadOnlyList<IReadOnlyList<double>>? weights, int geneCount, int sampleCount)
    {
        if (weights is null)
        {
            double[] ones = Enumerable.Repeat(1.0, sampleCount).ToArray();
            return Enumerable.Repeat(ones, geneCount).ToList();
        }

        if (weights.Count != geneCount || weights.Any(row => row.Count != sampleCount))
            throw new ArgumentException("Every count needs a weight.", nameof(weights));
        if (weights.Any(row => row.Any(w => !(w >= 0) || double.IsInfinity(w))))
            throw new ArgumentException("Weights must be finite and not negative.", nameof(weights));
        return weights.Select(row =>
        {
            double largest = row.Max();
            return row.Select(w => largest > 0 ? w / largest : 0).ToArray();
        }).ToList();
    }

    private static void RequireThreshold(double log2FoldChangeThreshold, FoldChangeAlternative alternative)
    {
        if (!Enum.IsDefined(alternative))
            throw new ArgumentOutOfRangeException(nameof(alternative), alternative, "Unknown alternative hypothesis.");
        if (double.IsNaN(log2FoldChangeThreshold))
            throw new ArgumentOutOfRangeException(nameof(log2FoldChangeThreshold), log2FoldChangeThreshold, "The threshold must be a number.");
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
            List<(string GeneId, IReadOnlyList<double> Counts)> genes, CountModelDesign design, IReadOnlyList<double[]> sizeFactors,
            IReadOnlyList<double[]> weights, bool handleOutliers)
        {
            Design = design;
            _geneIds = genes.Select(g => g.GeneId).ToList();
            _fits = genes.Select((g, i) => new CountFit(
                g.Counts.ToArray(), sizeFactors[i], weights[i], DeterminesCoefficients(design, weights[i]))).ToList();
            if (genes.Count == 0) return;

            _matrix = new CountDesign(design.Rows);
            foreach (CountFit fit in _fits) fit.BaseMean = fit.WeightedNormalizedCounts().Average();
            var expressed = _fits.Where(f => f.IsEstimable).ToList();
            foreach (CountFit fit in expressed) EstimateGeneDispersion(fit, _matrix);
            _prior = DispersionPrior.Estimate(expressed, _matrix);
            foreach (CountFit fit in expressed) FitGene(fit, _matrix, _prior);
            if (handleOutliers) HandleOutliers(expressed, _matrix, _prior);
        }

        // The weights of the fit are proportional to those of the counts: a column that only counts of nearly no weight determine would
        // not be separable from the ridge.
        private static bool DeterminesCoefficients(CountModelDesign design, double[] weights) =>
            weights.All(w => w == 1) || HasFullRank(design.Rows.Select((row, j) => row.Select(x => weights[j] * x).ToArray()).ToArray());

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
        /// <exception cref="ArgumentOutOfRangeException">Unknown alternative, one that needs another threshold, or a threshold of NaN.</exception>
        public IReadOnlyList<CountDifferentialExpression> WaldTest(
            CountModelContrast contrast, double alpha = 0.05, double log2FoldChangeThreshold = 0, bool independentFiltering = true,
            FoldChangeAlternative alternative = FoldChangeAlternative.NotZero)
        {
            RequireOwn(contrast);
            RequireThreshold(log2FoldChangeThreshold, alternative);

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
            if (!fit.IsEstimable) return (double.NaN, double.NaN, double.NaN);
            if (fit.IsEmptied) return (0, 0, 1);

            double[] weights = contrast.WeightValues;
            double effect = contrast.ComparesEmptyLevels(fit.Counts) ? 0 : Dot(weights, fit.Coefficients);
            double standardError = Math.Sqrt(Dot(weights, Multiply(fit.Covariance, weights)));
            return (effect, standardError, fit.HasOutlier ? double.NaN : WaldPValue(effect, standardError, threshold, alternative));
        }

        // Love et al., "Composite null hypotheses". A null hypothesis with two sides is replaced by the two at its limits ±θ.
        private static double WaldPValue(double effect, double standardError, double threshold, FoldChangeAlternative alternative)
        {
            double UpperTail(double distance) => StatisticsHelper.NormalUpperTail(distance / standardError);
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

            var reduced = new CountDesign(reducedDesign.Rows);
            double[] ridge = UniformRidge(reduced);
            double[] statistics = _fits.Select(fit =>
            {
                if (!fit.IsEstimable) return double.NaN;
                if (fit.IsEmptied) return 0;
                double[] coefficients = FitCoefficients(fit, fit.Dispersion, reduced, ridge);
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

        private static double LogLikelihoodOf(CountFit fit, CountDesign design, double[] coefficients) =>
            LogLikelihood(fit, design.Means(fit, coefficients), fit.Dispersion);

        /// <summary>
        /// Shrinks the fold changes of one coefficient towards 0, strongly where the counts carry little information.
        /// </summary>
        /// <param name="coefficient">Name of the coefficient.</param>
        /// <param name="prior">Normal prior of Love et al. (2014) or Cauchy prior of Zhu et al. (2019).</param>
        /// <returns>The scale of the prior, estimated from all genes, and the mode and deviation of the posterior distributions.
        /// </returns>
        /// <exception cref="ArgumentException">Unknown coefficient or prior.</exception>
        public FoldChangeShrinkage ShrinkFoldChanges(string coefficient, FoldChangePrior prior = FoldChangePrior.Cauchy) =>
            ShrinkFoldChanges(Design.Contrast(coefficient), prior);

        /// <summary>
        /// Shrinks the fold changes of a contrast towards 0, strongly where the counts carry little information.
        /// </summary>
        /// <param name="contrast">Contrast created by the design of this model.</param>
        /// <param name="prior">Normal prior of Love et al. (2014) or Cauchy prior of Zhu et al. (2019).</param>
        /// <remarks>
        /// The Cauchy prior needs a design in which the contrast is a coefficient. For two levels of a factor the denominator becomes the
        /// reference; for given weights the contrast replaces the coefficient with the largest one.
        /// The normal prior acts on every level of a factor, with the average variance of all comparisons of its levels (<c>lfcShrink</c> of
        /// DESeq2 with <c>contrast</c>), so the result does not depend on the reference. For a coefficient chosen by its name it acts on
        /// the coefficients of the design instead (<c>coef</c>).
        /// </remarks>
        /// <returns>The scale of the prior of the contrast, estimated from all genes, and the mode and deviation of the posterior
        /// distributions.</returns>
        /// <exception cref="ArgumentException">Contrast of another design, unknown prior, or the normal prior for a contrast that is no
        /// coefficient of a design given as a matrix.</exception>
        public FoldChangeShrinkage ShrinkFoldChanges(CountModelContrast contrast, FoldChangePrior prior = FoldChangePrior.Cauchy)
        {
            RequireOwn(contrast);
            if (prior is not (FoldChangePrior.Normal or FoldChangePrior.Cauchy))
                throw new ArgumentException("A prior is needed to shrink fold changes.", nameof(prior));
            if (_matrix is null) return new FoldChangeShrinkage(double.NaN, []);

            var (scale, posteriors) = prior == FoldChangePrior.Normal
                ? ShrinkWithNormalPrior(_fits, _prior!, contrast)
                : ShrinkWithCauchyPrior(_fits, _matrix, contrast);
            double[] falseSignRates = posteriors.Select(FalseSignRate).ToArray();
            double[] sValues = SValues(falseSignRates);
            return new FoldChangeShrinkage(scale / Math.Log(2), posteriors.Select((posterior, i) => new ShrunkenFoldChange(
                _geneIds[i], posterior.Mode / Math.Log(2), posterior.Deviation / Math.Log(2), falseSignRates[i], sValues[i])).ToList());
        }

        private void RequireOwn(CountModelContrast contrast)
        {
            ArgumentNullException.ThrowIfNull(contrast);
            if (!ReferenceEquals(contrast.Design, Design))
                throw new ArgumentException("The contrast belongs to another design.", nameof(contrast));
        }

        private double[] Adjust(double[] pValues, double alpha, bool independentFiltering) => independentFiltering && _fits.Count > 0
            ? AdjustWithIndependentFiltering(_fits, pValues, alpha)
            : StatisticsHelper.BenjaminiHochbergAdjust(pValues, ignoreNaN: true);
    }
}
