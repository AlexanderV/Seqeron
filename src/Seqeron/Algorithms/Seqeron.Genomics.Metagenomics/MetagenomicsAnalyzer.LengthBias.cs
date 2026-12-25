namespace Seqeron.Genomics.Metagenomics;

// GOseq (Young, Wakefield, Smyth & Oshlack 2010, Genome Biology 11:R14): pathway over-representation when the chance
// that a gene is selected depends on its length (or another bias). Port of the Bioconductor package goseq 1.54.0
// (R/nullp.R, R/makespline.R, R/goseq.R) and of the mgcv 1.9-1 routines it calls: the cubic regression spline basis
// (src/mgcv.c crspl/getFS/MonoCon, R/smooth.r), the UBRE smoothing-parameter search of
// gam(y ~ s(x, k = 6, bs = "cr"), family = binomial()) (R/mgcv.r initial.sp, R/gam.fit3.r newton) and the constrained
// penalised least squares of pcls.
public static partial class MetagenomicsAnalyzer
{
    #region Length-biased pathway enrichment (GOseq)

    /// <summary>Null distribution of <see cref="FindPathwayEnrichmentLengthBiased"/> (goseq <c>method</c>).</summary>
    public enum LengthBiasMethod
    {
        /// <summary>Wallenius noncentral hypergeometric distribution whose odds are the ratio of the mean weight
        /// inside and outside the pathway (goseq default).</summary>
        Wallenius,

        /// <summary>Random gene sets drawn without replacement with probability proportional to the weight.</summary>
        Sampling,

        /// <summary>Hypergeometric distribution, ignoring the bias (goseq <c>"Hypergeometric"</c>).</summary>
        Hypergeometric
    }

    /// <summary>Options of <see cref="FindPathwayEnrichmentLengthBiased"/>.</summary>
    public sealed record LengthBiasOptions
    {
        /// <summary>Null distribution (default <see cref="LengthBiasMethod.Wallenius"/>).</summary>
        public LengthBiasMethod Method { get; init; } = LengthBiasMethod.Wallenius;

        /// <summary>Random gene sets of <see cref="LengthBiasMethod.Sampling"/> (goseq <c>repcnt</c>).</summary>
        public int Replicates { get; init; } = 2000;

        /// <summary>Seed of <see cref="LengthBiasMethod.Sampling"/> (the draws are not those of R's generator).</summary>
        public int Seed { get; init; } = 1;

        /// <summary>Keep genes that belong to no pathway in the null population (goseq
        /// <c>use_genes_without_cat</c>, default false).</summary>
        public bool UseGenesWithoutCategory { get; init; }

        /// <summary>Adjustment of the over-representation p-values over all reported pathways (goseq vignette:
        /// <c>p.adjust(over_represented_pvalue, method = "BH")</c>).</summary>
        public PAdjustMethod PAdjustMethod { get; init; } = PAdjustMethod.BenjaminiHochberg;
    }

    /// <summary>One gene of the probability weighting function (a row of goseq's <c>pwf</c> data frame).</summary>
    /// <param name="Gene">Gene id.</param>
    /// <param name="Selected">The gene is in the selected (e.g. differentially abundant) set.</param>
    /// <param name="Bias">Gene length or other bias value; NaN when unknown.</param>
    /// <param name="Weight">Fitted probability weight; NaN when the bias is unknown.</param>
    public readonly record struct ProbabilityWeight(string Gene, bool Selected, double Bias, double Weight);

    /// <summary>
    /// The probability weighting function of GOseq (<c>goseq::nullp</c>): the probability that a gene is selected as a
    /// monotone function of its length, fitted by a cubic regression spline with 6 knots under monotonicity
    /// constraints, with the smoothing parameter of the unconstrained binomial GAM (UBRE).
    /// </summary>
    /// <param name="selectedGenes">Selected genes; ids that are not keys of <paramref name="geneLengths"/> are ignored.</param>
    /// <param name="geneLengths">Every assayed gene with its length (or other bias value); NaN when unknown.</param>
    /// <returns>One entry per gene, in the enumeration order of <paramref name="geneLengths"/> (the order decides
    /// ties of equal length in the trend test, as in R).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A length is infinite or negative, or the known lengths have too few
    /// distinct values for 6 knots (mgcv: "insufficient unique values to support 6 knots").</exception>
    public static IReadOnlyList<ProbabilityWeight> FitProbabilityWeightingFunction(
        IEnumerable<string> selectedGenes,
        IReadOnlyDictionary<string, double> geneLengths)
    {
        ArgumentNullException.ThrowIfNull(selectedGenes);
        ArgumentNullException.ThrowIfNull(geneLengths);
        var selected = new HashSet<string>(selectedGenes, StringComparer.Ordinal);
        var genes = geneLengths.Select(g => g.Key).ToArray();
        var bias = geneLengths.Select(g => g.Value).ToArray();
        if (bias.Any(b => double.IsInfinity(b) || b < 0))
            throw new ArgumentException("Gene lengths must be non-negative, or NaN when unknown.", nameof(geneLengths));

        var known = Enumerable.Range(0, genes.Length).Where(i => !double.IsNaN(bias[i])).ToArray();
        var fitted = MonotoneSplineFit(
            known.Select(i => bias[i]).ToArray(),
            known.Select(i => selected.Contains(genes[i]) ? 1.0 : 0.0).ToArray());

        var weights = Enumerable.Repeat(double.NaN, genes.Length).ToArray();
        for (int k = 0; k < known.Length; k++)
            weights[known[k]] = fitted[k];
        return genes.Select((g, i) => new ProbabilityWeight(g, selected.Contains(g), bias[i], weights[i])).ToList();
    }

    /// <summary>
    /// Pathway over-representation corrected for length (or other selection) bias: GOseq (Young et al. 2010),
    /// as <c>goseq::goseq(nullp(genes, bias.data = lengths), gene2cat = …)</c>. Genes without a known length get the
    /// weight of the median-length gene. With <see cref="LengthBiasMethod.Wallenius"/> the count of selected genes of a
    /// pathway follows Wallenius' noncentral hypergeometric distribution with odds
    /// w̄_in·(N − M) / (Σw − M·w̄_in), the ratio of the mean weights inside and outside the pathway.
    /// </summary>
    /// <param name="selectedGenes">The genes of interest; ids that are not keys of <paramref name="geneLengths"/> are ignored.</param>
    /// <param name="pathwayDatabase">Maps pathway id → its member genes.</param>
    /// <param name="geneLengths">The assayed gene universe with each gene's length (or other bias value); NaN when unknown.</param>
    /// <param name="options">Method and conventions; null for the goseq defaults.</param>
    /// <returns>One entry per pathway with at least one universe gene, ascending by over-representation p-value:
    /// <see cref="PathwayEnrichment.PValue"/> is goseq's <c>over_represented_pvalue</c> P(X ≥ x),
    /// <see cref="PathwayEnrichment.UnderRepresentedPValue"/> P(X ≤ x); <see cref="PathwayEnrichment.QValue"/> is not
    /// computed (NaN).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">See <see cref="FitProbabilityWeightingFunction"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is undefined or the replicate count is not positive.</exception>
    public static IReadOnlyList<PathwayEnrichment> FindPathwayEnrichmentLengthBiased(
        IEnumerable<string> selectedGenes,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>> pathwayDatabase,
        IReadOnlyDictionary<string, double> geneLengths,
        LengthBiasOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(selectedGenes);
        ArgumentNullException.ThrowIfNull(pathwayDatabase);
        ArgumentNullException.ThrowIfNull(geneLengths);
        options ??= new LengthBiasOptions();
        if (!Enum.IsDefined(options.Method))
            throw new ArgumentOutOfRangeException(nameof(options), options.Method, "Unknown method.");
        if (options.Method == LengthBiasMethod.Sampling && options.Replicates < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.Replicates, "Replicates must be positive.");

        var selected = new HashSet<string>(selectedGenes, StringComparer.Ordinal);
        var pwf = options.Method == LengthBiasMethod.Hypergeometric
            ? geneLengths.Select(g => new ProbabilityWeight(g.Key, selected.Contains(g.Key), g.Value, 1.0)).ToList()
            : FillMissingWeights(FitProbabilityWeightingFunction(selected, geneLengths));

        var universe = new HashSet<string>(pwf.Select(g => g.Gene), StringComparer.Ordinal);
        var categories = pathwayDatabase
            .Select(p => (Id: p.Key, Members: new HashSet<string>(p.Value.Where(universe.Contains), StringComparer.Ordinal)))
            .Where(c => c.Members.Count > 0)
            .ToList();
        if (!options.UseGenesWithoutCategory)
        {
            var annotated = new HashSet<string>(categories.SelectMany(c => c.Members), StringComparer.Ordinal);
            pwf = pwf.Where(g => annotated.Contains(g.Gene)).ToList();
        }

        int total = pwf.Count;
        var index = new Dictionary<string, int>(total, StringComparer.Ordinal);
        for (int i = 0; i < total; i++)
            index[pwf[i].Gene] = i;
        var weights = pwf.Select(g => g.Weight).ToArray();
        double weightSum = weights.Sum();
        int selectedCount = pwf.Count(g => g.Selected);

        var members = categories.Select(c => c.Members.Select(m => index[m]).ToArray()).ToList();
        var counts = members.Select(m => m.Count(i => pwf[i].Selected)).ToList();

        (double[] Over, double[] Under)? sampled = options.Method == LengthBiasMethod.Sampling
            ? SampleCategoryCounts(weights, selectedCount, members, counts, options.Replicates, options.Seed)
            : null;

        var results = new List<PathwayEnrichment>(categories.Count);
        for (int c = 0; c < categories.Count; c++)
        {
            int size = members[c].Length, x = counts[c];
            double over, under;
            if (sampled is { } s)
            {
                (over, under) = (s.Over[c], s.Under[c]);
            }
            else
            {
                double odds = 1.0;
                if (options.Method == LengthBiasMethod.Wallenius && size != total)
                {
                    double mean = members[c].Sum(i => weights[i]) / size;
                    odds = mean * (total - size) / (weightSum - size * mean);
                }
                if (options.Method == LengthBiasMethod.Hypergeometric)
                {
                    over = HypergeometricUpperTail(x, total, size, selectedCount);
                    under = 1.0 - HypergeometricUpperTail(x + 1, total, size, selectedCount);
                    // The complement loses a small lower tail; use the mirrored upper tail there.
                    if (under < 0.5)
                        under = HypergeometricUpperTail(selectedCount - x, total, total - size, selectedCount);
                }
                else
                {
                    var pmf = StatisticsHelper.WalleniusHypergeometricProbabilities(size, total - size, selectedCount, odds);
                    int smallest = Math.Max(0, selectedCount - (total - size));
                    over = 0.0;
                    for (int i = pmf.Length - 1; i >= x - smallest; i--) over += pmf[i];
                    under = 0.0;
                    for (int i = 0; i <= x - smallest; i++) under += pmf[i];
                    (over, under) = (Math.Min(over, 1.0), Math.Min(under, 1.0));
                }
            }
            results.Add(new PathwayEnrichment(categories[c].Id, x, size, selectedCount, total, over)
            {
                UnderRepresentedPValue = under
            });
        }

        var adjusted = StatisticsHelper.AdjustPValues(results.Select(r => r.PValue).ToList(), options.PAdjustMethod);
        for (int i = 0; i < results.Count; i++)
            results[i] = results[i] with { AdjustedPValue = adjusted[i] };
        return results.OrderBy(r => r.PValue).ToList();
    }

    // goseq: "give the genes with unknown length the weight used by the median gene".
    private static List<ProbabilityWeight> FillMissingWeights(IReadOnlyList<ProbabilityWeight> pwf)
    {
        var known = pwf.Where(g => !double.IsNaN(g.Bias)).Select(g => g.Bias).OrderBy(b => b).ToList();
        double median = known[(known.Count + 1) / 2 - 1];
        double medianWeight = pwf.First(g => g.Bias == median).Weight;
        return pwf.Select(g => double.IsNaN(g.Weight) ? g with { Weight = medianWeight } : g).ToList();
    }

    // goseq method "Sampling": weighted sampling without replacement as order(runif(n)^(1/w), decreasing = TRUE)[1:k].
    private static (double[] Over, double[] Under) SampleCategoryCounts(
        double[] weights, int selectedCount, List<int[]> members, List<int> counts, int replicates, int seed)
    {
        var random = new Random(seed);
        var keys = new double[weights.Length];
        var order = new int[weights.Length];
        var drawn = new bool[weights.Length];
        var atLeast = new int[members.Count];
        var atMost = new int[members.Count];
        for (int r = 0; r < replicates; r++)
        {
            for (int i = 0; i < weights.Length; i++)
            {
                keys[i] = -Math.Log(1.0 - random.NextDouble()) / weights[i]; // smallest key = largest u^(1/w)
                order[i] = i;
            }
            Array.Sort((double[])keys.Clone(), order);
            Array.Clear(drawn);
            for (int i = 0; i < selectedCount; i++) drawn[order[i]] = true;
            for (int c = 0; c < members.Count; c++)
            {
                int count = 0;
                foreach (int i in members[c])
                    if (drawn[i]) count++;
                if (count >= counts[c]) atLeast[c]++;
                if (count <= counts[c]) atMost[c]++;
            }
        }
        return (atLeast.Select(k => (k + 1.0) / (replicates + 1.0)).ToArray(),
                atMost.Select(k => (k + 1.0) / (replicates + 1.0)).ToArray());
    }

    #endregion

    #region Monotone spline (goseq makespline over mgcv)

    private const int SplineKnots = 6;

    // goseq makespline(x, y): the fitted monotone spline at every x.
    private static double[] MonotoneSplineFit(double[] x, double[] y)
    {
        int n = x.Length;
        if (n == 0)
            throw new ArgumentException("No gene has a known length.");

        var ascending = Enumerable.Range(0, n).OrderBy(i => x[i]).ToArray(); // stable, as R order()
        int size = (int)Math.Ceiling(n / 10.0);
        double low = 0, high = 0;
        for (int k = 0; k < size; k++) low += y[ascending[k]];
        for (int k = Math.Max(n - size - 1, 0); k < n; k++) high += y[ascending[k]]; // size + 1 genes, as goseq
        bool increasing = high > low;

        // A decreasing trend is fitted as an increasing one after reflecting about "infinity".
        var values = increasing ? (double[])x.Clone() : x.Select(v => 1e10 - v).ToArray();
        var fitX = increasing ? values.Prepend(0.0).ToArray() : values; // forces the increasing fit through (0, 0)
        var fitY = increasing ? y.Prepend(0.0).ToArray() : y;

        var distinct = fitX.Distinct().OrderBy(v => v).ToArray();
        if (distinct.Length < SplineKnots)
            throw new ArgumentException(
                $"The gene lengths have insufficient distinct values to support {SplineKnots} knots.");

        // A constant response has a constant fit (all 0 is then raised to the floor below, as in goseq).
        if (y.All(v => v == y[0]))
            return Enumerable.Repeat(Math.Max(y[0], 1e-3), n).ToArray();

        var basis = new CubicRegressionSpline(distinct);
        var design = basis.Design(fitX);
        var penalty = basis.ScaledPenalty(design);
        double smoothing = UbreSmoothingParameter(design, penalty, fitY);
        var coefficients = MonotoneLeastSquares(design, penalty, smoothing, fitY, basis.MonotoneConstraints(), basis.Knots);

        var atX = increasing ? design.Skip(1).ToArray() : design;
        var fitted = atX.Select(row => Dot(row, coefficients)).ToArray();
        double minimum = fitted.Min();
        if (minimum < 1e-3)
            for (int i = 0; i < fitted.Length; i++) fitted[i] = fitted[i] - minimum + 1e-3;
        return fitted;
    }

    private static double Dot(double[] a, double[] b)
    {
        double sum = 0;
        for (int i = 0; i < a.Length; i++) sum += a[i] * b[i];
        return sum;
    }

    // mgcv "cr" smooth (Wood 2006 §4.1.2): knots at quantiles of the distinct x, coefficients = values at the knots.
    private sealed class CubicRegressionSpline
    {
        public double[] Knots { get; }
        private readonly double[][] _secondDerivative; // F: row j maps knot values to f''(knot j)

        public CubicRegressionSpline(double[] distinctSorted)
        {
            int k = SplineKnots;
            Knots = new double[k];
            for (int j = 0; j < k; j++) // R quantile type 7 at seq(0, 1, length = k)
            {
                double p = j == k - 1 ? 1.0 : j * (1.0 / (k - 1));
                double position = (distinctSorted.Length - 1) * p;
                int lo = (int)Math.Floor(position), hi = (int)Math.Ceiling(position);
                double h = position - lo;
                Knots[j] = h > 0 && distinctSorted[hi] != distinctSorted[lo]
                    ? (1 - h) * distinctSorted[lo] + h * distinctSorted[hi]
                    : distinctSorted[lo];
            }

            // B (tridiagonal, (k-2)×(k-2)) F = D, with natural end conditions.
            var gap = Gaps();
            var b = new double[k - 2, k - 2];
            var d = new double[k - 2, k];
            for (int i = 0; i < k - 2; i++)
            {
                d[i, i] = 1 / gap[i];
                d[i, i + 2] = 1 / gap[i + 1];
                d[i, i + 1] = -d[i, i] - d[i, i + 2];
                b[i, i] = (gap[i] + gap[i + 1]) / 3;
                if (i > 0) b[i, i - 1] = b[i - 1, i] = gap[i] / 6;
            }
            _secondDerivative = new double[k][];
            for (int j = 0; j < k; j++) _secondDerivative[j] = new double[k];
            for (int column = 0; column < k; column++)
            {
                var rhs = new double[k - 2];
                for (int i = 0; i < k - 2; i++) rhs[i] = d[i, column];
                var solved = StatisticsHelper.SolveSymmetricPositiveDefinite(b, rhs);
                for (int i = 0; i < k - 2; i++) _secondDerivative[i + 1][column] = solved[i];
            }
        }

        private double[] Gaps() => Enumerable.Range(0, Knots.Length - 1).Select(i => Knots[i + 1] - Knots[i]).ToArray();

        public double[][] Design(double[] x) => x.Select(Row).ToArray(); // x always lies within the knot range

        private double[] Row(double x)
        {
            int k = Knots.Length;
            int j = 0;
            while (j < k - 2 && x > Knots[j + 1]) j++;
            double h = Knots[j + 1] - Knots[j];
            double am = Knots[j + 1] - x, ap = x - Knots[j];
            double cm = am * (am * am / h - h) / 6, cp = ap * (ap * ap / h - h) / 6;
            var row = new double[k];
            for (int c = 0; c < k; c++)
                row[c] = cm * _secondDerivative[j][c] + cp * _secondDerivative[j + 1][c];
            row[j] += am / h;
            row[j + 1] += ap / h;
            return row;
        }

        // S = D'B⁻¹D, divided by ‖S‖₁ / ‖X‖∞² (smoothCon scale.penalty).
        public double[,] ScaledPenalty(double[][] design)
        {
            int k = Knots.Length;
            var gap = Gaps();
            var s = new double[k, k];
            for (int i = 0; i < k - 2; i++)
            {
                double first = 1 / gap[i], last = 1 / gap[i + 1];
                for (int c = 0; c < k; c++)
                {
                    double f = _secondDerivative[i + 1][c];
                    s[i, c] += first * f;
                    s[i + 1, c] -= (first + last) * f;
                    s[i + 2, c] += last * f;
                }
            }
            var symmetric = new double[k, k];
            for (int i = 0; i < k; i++)
                for (int j = 0; j < k; j++)
                    symmetric[i, j] = (s[i, j] + s[j, i]) / 2;

            double xNorm = design.Max(row => row.Sum(Math.Abs));
            double sNorm = Enumerable.Range(0, k).Max(j => Enumerable.Range(0, k).Sum(i => Math.Abs(symmetric[i, j])));
            double scale = sNorm / (xNorm * xNorm);
            for (int i = 0; i < k; i++)
                for (int j = 0; j < k; j++)
                    symmetric[i, j] /= scale;
            return symmetric;
        }

        // Rows a of the constraints a'p ≥ 0: mgcv mono.con(knots, up = TRUE) (Fritsch-Carlson sufficient conditions,
        // MonoCon / getD) and goseq's added p₀ ≥ 0.
        public List<double[]> MonotoneConstraints()
        {
            int k = Knots.Length;
            var gap = Gaps();

            // getD: T·slopes = D·values (natural end conditions).
            var t = new double[k, k];
            var d = new double[k, k];
            for (int i = 0; i < k; i++) t[i, i] = 2;
            for (int i = 1; i < k - 1; i++)
            {
                t[i, i - 1] = gap[i] / (gap[i] + gap[i - 1]);
                t[i, i + 1] = 1 - t[i, i - 1];
                d[i, i - 1] = -3 * t[i, i - 1] / gap[i - 1];
                d[i, i + 1] = 3 * t[i, i + 1] / gap[i];
                d[i, i] = -(d[i, i + 1] + d[i, i - 1]);
            }
            t[0, 1] = 1;
            d[0, 0] = -3 / gap[0];
            d[0, 1] = -d[0, 0];
            t[k - 1, k - 2] = 1;
            d[k - 1, k - 2] = -3 / gap[k - 2];
            d[k - 1, k - 1] = -d[k - 1, k - 2];
            var slope = new double[k][];
            for (int i = 0; i < k; i++) slope[i] = new double[k];
            for (int column = 0; column < k; column++)
            {
                var rhs = new double[k];
                for (int i = 0; i < k; i++) rhs[i] = d[i, column];
                var solved = StatisticsHelper.SolveLinearSystem((double[,])t.Clone(), rhs);
                for (int i = 0; i < k; i++) slope[i][column] = solved[i];
            }

            var rows = new List<double[]>(4 * (k - 1) + 1);
            for (int i = 0; i < k - 1; i++)
            {
                double[] left = new double[k], right = new double[k], step = new double[k], positive = new double[k];
                step[i] = -1;
                step[i + 1] = 1;
                for (int j = 0; j < k; j++)
                {
                    double delta = 3 * step[j] / gap[i]; // 3·(p[i+1] − p[i])/h
                    left[j] = delta - slope[i][j];       // slope i ≤ 3Δ/h
                    right[j] = delta - slope[i + 1][j];  // slope i+1 ≤ 3Δ/h
                    positive[j] = slope[i][j];           // slope i ≥ 0
                }
                rows.Add(left);
                rows.Add(right);
                rows.Add(step);
                rows.Add(positive);
            }
            var first = new double[k];
            first[0] = 1;
            rows.Add(first);
            return rows;
        }
    }

    // One penalised binomial (logit) fit and the UBRE score D/n − 1 + 2·tr(A)/n with its exact derivatives in log λ.
    private readonly record struct UbreEvaluation(double Score, double Gradient, double Hessian, double ScaleEstimate);

    private static UbreEvaluation EvaluateUbre(double[][] x, double[,] penalty, double[] y, double logLambda)
    {
        int n = x.Length, p = penalty.GetLength(0);
        double lambda = Math.Exp(logLambda);
        var beta = new double[p];
        var mu = new double[n];
        var w = new double[n];

        double PenalisedDeviance(double[] b)
        {
            double sum = 0;
            for (int i = 0; i < n; i++)
            {
                double eta = Dot(x[i], b);
                // −2·log P(y | η) for y ∈ {0, 1}, without overflow.
                double z = y[i] > 0.5 ? -eta : eta;
                sum += 2 * (Math.Max(z, 0) + Math.Log(1 + Math.Exp(-Math.Abs(z))));
            }
            for (int i = 0; i < p; i++)
                for (int j = 0; j < p; j++)
                    sum += lambda * b[i] * penalty[i, j] * b[j];
            return sum;
        }

        void SetWeights()
        {
            for (int i = 0; i < n; i++)
            {
                mu[i] = StatisticsHelper.LogitInverse(Dot(x[i], beta));
                w[i] = Math.Max(mu[i] * (1 - mu[i]), 1e-15);
            }
        }

        double[,] Cross(double[] weights)
        {
            var c = new double[p, p];
            for (int i = 0; i < n; i++)
                for (int a = 0; a < p; a++)
                    for (int b = 0; b <= a; b++)
                        c[a, b] += weights[i] * x[i][a] * x[i][b];
            for (int a = 0; a < p; a++)
                for (int b = a + 1; b < p; b++)
                    c[a, b] = c[b, a];
            return c;
        }

        double[,] Penalised(double[,] cross)
        {
            var h = (double[,])cross.Clone();
            for (int a = 0; a < p; a++)
                for (int b = 0; b < p; b++)
                    h[a, b] += lambda * penalty[a, b];
            return h;
        }

        // Penalised iteratively re-weighted least squares (Newton with step halving).
        double objective = PenalisedDeviance(beta);
        for (int iteration = 0; iteration < 100; iteration++)
        {
            SetWeights();
            var score = new double[p];
            for (int i = 0; i < n; i++)
                for (int a = 0; a < p; a++)
                    score[a] += x[i][a] * (y[i] - mu[i]);
            for (int a = 0; a < p; a++)
                for (int b = 0; b < p; b++)
                    score[a] -= lambda * penalty[a, b] * beta[b];
            var step = StatisticsHelper.SolveSymmetricPositiveDefinite(Penalised(Cross(w)), score);
            double fraction = 1;
            double[] candidate;
            double value;
            do
            {
                candidate = beta.Select((b, a) => b + fraction * step[a]).ToArray();
                value = PenalisedDeviance(candidate);
                fraction /= 2;
            }
            while (!(value <= objective * (1 + 1e-14)) && fraction > 1e-6);
            if (!(value <= objective * (1 + 1e-14)))
                break;
            bool converged = Math.Abs(objective - value) <= 1e-13 * (Math.Abs(value) + 0.1)
                             && step.Max(Math.Abs) <= 1e-7 * (beta.Max(Math.Abs) + 1);
            beta = candidate;
            objective = value;
            if (converged)
                break;
        }
        SetWeights();

        var k0 = Cross(w);
        var hessian = Penalised(k0);
        double[] Solve(double[] rhs) => StatisticsHelper.SolveSymmetricPositiveDefinite(hessian, rhs);
        double[] Times(double[,] m, double[] v) =>
            Enumerable.Range(0, p).Select(a => Enumerable.Range(0, p).Sum(b => m[a, b] * v[b])).ToArray();
        double[,] SolveColumns(double[,] m)
        {
            var result = new double[p, p];
            for (int c = 0; c < p; c++)
            {
                var column = Solve(Enumerable.Range(0, p).Select(a => m[a, c]).ToArray());
                for (int a = 0; a < p; a++) result[a, c] = column[a];
            }
            return result;
        }
        double Trace(double[,] m) => Enumerable.Range(0, p).Sum(a => m[a, a]);
        double TraceOfProduct(double[,] a, double[,] b) =>
            Enumerable.Range(0, p).Sum(i => Enumerable.Range(0, p).Sum(j => a[i, j] * b[j, i]));

        // Implicit differentiation of X'(y − μ) = λSβ with respect to ρ = log λ.
        var lambdaSBeta = Times(penalty, beta).Select(v => lambda * v).ToArray();
        var beta1 = Solve(lambdaSBeta.Select(v => -v).ToArray());
        var eta1 = x.Select(row => Dot(row, beta1)).ToArray();
        var w1 = Enumerable.Range(0, n).Select(i => w[i] * (1 - 2 * mu[i]) * eta1[i]).ToArray();
        var k1 = Cross(w1);
        var h1 = Penalised(k1); // K' + λS
        var lambdaSBeta1 = Times(penalty, beta1).Select(v => lambda * v).ToArray();
        var rhs2 = Times(h1, beta1).Select((v, a) => -(v + lambdaSBeta[a] + lambdaSBeta1[a])).ToArray();
        var beta2 = Solve(rhs2);
        var eta2 = x.Select(row => Dot(row, beta2)).ToArray();
        var w2 = Enumerable.Range(0, n)
            .Select(i => w[i] * ((1 - 2 * mu[i]) * (1 - 2 * mu[i]) - 2 * w[i]) * eta1[i] * eta1[i]
                         + w[i] * (1 - 2 * mu[i]) * eta2[i])
            .ToArray();
        var k2 = Cross(w2);
        var h2 = Penalised(k2); // K'' + λS

        double deviance = 0, deviance1 = 0, deviance2 = 0, pearson = 0, skew = 0;
        for (int i = 0; i < n; i++)
        {
            double z = y[i] > 0.5 ? -Dot(x[i], beta) : Dot(x[i], beta);
            deviance += 2 * (Math.Max(z, 0) + Math.Log(1 + Math.Exp(-Math.Abs(z))));
            double residual = y[i] - mu[i];
            deviance1 -= 2 * residual * eta1[i];
            deviance2 += 2 * w[i] * eta1[i] * eta1[i] - 2 * residual * eta2[i];
            pearson += residual * residual / w[i];
            skew += (1 - 2 * mu[i]) * residual / w[i];
        }

        var a0 = SolveColumns(k0);
        var a1 = SolveColumns(k1);
        var b1 = SolveColumns(h1);
        double trace = Trace(a0);
        double trace1 = Trace(a1) - TraceOfProduct(b1, a0);
        var b1b1 = new double[p, p];
        for (int i = 0; i < p; i++)
            for (int j = 0; j < p; j++)
                for (int m = 0; m < p; m++)
                    b1b1[i, j] += b1[i, m] * b1[m, j];
        double trace2 = Trace(SolveColumns(k2)) - 2 * TraceOfProduct(b1, a1) - TraceOfProduct(SolveColumns(h2), a0)
                        + 2 * TraceOfProduct(b1b1, a0);

        // Fletcher (2012) scale estimate: mgcv's convergence scale of the outer iteration.
        double scaleEstimate = pearson / (n - trace) / (1 + Math.Max(-0.9, skew / n));

        return new UbreEvaluation(
            deviance / n - 1 + 2 * trace / n,
            (deviance1 + 2 * trace1) / n,
            (deviance2 + 2 * trace2) / n,
            scaleEstimate);
    }

    // mgcv: smoothing parameter of gam(y ~ s(x, k = 6, bs = "cr"), family = binomial()).
    private static double UbreSmoothingParameter(double[][] design, double[,] penalty, double[] y)
    {
        int k = penalty.GetLength(0);

        // Sum-to-zero constraint absorbed with the Householder QR of the column sums (smoothCon absorb.cons);
        // the model matrix is [1, XZ] and the penalty Z'SZ.
        var v = new double[k];
        foreach (var row in design)
            for (int j = 0; j < k; j++) v[j] += row[j];
        double norm = Math.Sqrt(Dot(v, v));
        if (v[0] < 0) norm = -norm;
        for (int j = 0; j < k; j++) v[j] /= norm;
        v[0] += 1;
        var z = new double[k, k - 1];
        for (int i = 0; i < k; i++)
            for (int c = 1; c < k; c++)
                z[i, c - 1] = (i == c ? 1 : 0) - v[i] * v[c] / v[0];

        var x = design.Select(row =>
        {
            var r = new double[k];
            r[0] = 1;
            for (int c = 0; c < k - 1; c++)
                for (int i = 0; i < k; i++) r[c + 1] += row[i] * z[i, c];
            return r;
        }).ToArray();
        var s = new double[k, k];
        for (int a = 0; a < k - 1; a++)
            for (int b = 0; b < k - 1; b++)
                for (int i = 0; i < k; i++)
                    for (int j = 0; j < k; j++)
                        s[a + 1, b + 1] += z[i, a] * penalty[i, j] * z[j, b];

        return Math.Exp(NewtonUbre(x, s, y, Math.Log(InitialSmoothingParameter(x, s))));
    }

    // mgcv initial.spg → initial.sp: binomial starting weights mu = 0.75 / 0.25, so every weight is 0.1875.
    private static double InitialSmoothingParameter(double[][] x, double[,] s)
    {
        int p = s.GetLength(0);
        var diagonalXx = new double[p];
        foreach (var row in x)
            for (int j = 0; j < p; j++) diagonalXx[j] += 0.1875 * row[j] * row[j];

        double largest = 0;
        foreach (double value in s) largest = Math.Max(largest, Math.Abs(value));
        double threshold = Math.Pow(Math.Pow(2, -52), 0.8) * largest;
        var penalised = new bool[p];
        for (int j = 1; j < p; j++)
        {
            double rowMean = 0;
            for (int i = 1; i < p; i++) rowMean += Math.Abs(s[j, i]);
            penalised[j] = rowMean / (p - 1) > threshold && Math.Abs(s[j, j]) > threshold;
        }
        var columns = Enumerable.Range(0, p).Where(j => penalised[j]).ToArray();
        double sp = columns.Average(j => diagonalXx[j]) / columns.Average(j => s[j, j]);

        var use = columns.Where(j => sp * s[j, j] > 0 && diagonalXx[j] > 0).ToArray();
        var penaltyDiagonal = use.Select(j => sp * s[j, j]).ToArray();
        double Balance() => use.Select((j, i) => diagonalXx[j] / (diagonalXx[j] + penaltyDiagonal[i])).Average();
        void Rescale(double factor)
        {
            sp *= factor;
            for (int i = 0; i < penaltyDiagonal.Length; i++) penaltyDiagonal[i] *= factor;
        }
        while (Balance() > 0.4) Rescale(10);
        while (Balance() < 0.4) Rescale(0.1);
        return sp;
    }

    // mgcv newton() (gam.fit3.r) for one smoothing parameter, with its default controls.
    private static double NewtonUbre(double[][] x, double[,] s, double[] y, double initial)
    {
        const double tolerance = 1e-6, maxStep = 5, maxSteepest = 2, quadraticError = 0.8;
        const int maxHalvings = 30;
        UbreEvaluation Evaluate(double r) => EvaluateUbre(x, s, y, r);

        double rho = initial;
        var current = Evaluate(rho);
        double score = current.Score, oldScore = score, gradient = current.Gradient, hessian = current.Hessian;
        double scoreScale = current.ScaleEstimate + Math.Abs(score);

        for (int iteration = 1; iteration <= 200; iteration++)
        {
            double d = hessian;
            bool indefinite = d < -scoreScale * Math.Sqrt(Math.Pow(2, -52));
            bool positive = d >= 0;
            d = Math.Abs(d);
            double newton = d > 0 ? -gradient / d : 0;
            double steepest = gradient != 0 ? -gradient / Math.Abs(gradient) : 0;
            if (Math.Abs(newton) > maxStep) newton = maxStep * Math.Sign(newton);
            bool steepestUnused = true;

            double Predicted(double step) => gradient * step + 0.5 * step * hessian * step;
            double Error(double predicted, double change) =>
                Math.Abs(predicted - change) / (Math.Max(Math.Abs(predicted), Math.Abs(change)) + scoreScale * tolerance);

            double rho1 = rho + newton;
            var b = Evaluate(rho1);
            double score1 = b.Score;
            double change = score1 - score;
            double qError = Error(Predicted(newton), change);
            int halvings = 0;

            void Accept(double newRho, UbreEvaluation evaluation)
            {
                oldScore = score;
                rho = newRho;
                score = evaluation.Score;
                gradient = evaluation.Gradient;
                hessian = evaluation.Hessian;
            }

            if (double.IsFinite(score1) && change < 0 && positive && qError < quadraticError)
            {
                Accept(rho1, b);
            }
            else if (!double.IsFinite(score1) || score1 >= score || qError >= quadraticError)
            {
                double step = newton, score2 = double.NaN;
                while ((!double.IsFinite(score1) || score1 >= score || qError >= quadraticError) && halvings < maxHalvings)
                {
                    if (halvings == 3 && iteration < 10)
                    {
                        step = steepest * Math.Min(Math.Abs(step), maxSteepest);
                        steepestUnused = false;
                    }
                    else
                    {
                        step /= 2;
                    }
                    rho1 = rho + step;
                    var trial = Evaluate(rho1);
                    score1 = trial.Score;
                    change = score1 - score;
                    qError = halvings > 4 ? quadraticError / 2 : Error(Predicted(step), change);
                    if (double.IsFinite(score1) && change < 0 && qError < quadraticError)
                    {
                        b = trial;
                        if (positive || !steepestUnused)
                            Accept(rho1, trial);
                        else
                            score2 = score1;
                        score1 = score - Math.Abs(score) - 1;
                    }
                    if (!double.IsFinite(score1) || score1 >= score || qError >= quadraticError) halvings++;
                }
                if (!positive && steepestUnused && halvings < maxHalvings) score1 = score2;
            }

            if (!positive && steepestUnused)
            {
                double step = steepest * 2, score2 = double.NaN, rho2 = rho1;
                int trials = 0;
                bool searching = true;
                while (searching)
                {
                    trials++;
                    step /= 2;
                    double rho3 = rho + step;
                    double score3 = Evaluate(rho3).Score;
                    double error = Error(Predicted(step), score3 - score);
                    if (!double.IsFinite(score2) || (double.IsFinite(score3) && score3 <= score2 && error < quadraticError))
                    {
                        score2 = score3;
                        rho2 = rho3;
                    }
                    searching = trials < 40
                                && !(double.IsFinite(score2) && double.IsFinite(score3) && score2 < score && score3 > score2);
                }
                if (double.IsFinite(score2) && score2 < score1) rho1 = rho2;
                b = Evaluate(rho1);
                Accept(rho1, b);
            }

            bool converged = !indefinite;
            scoreScale = Math.Abs(b.ScaleEstimate) + Math.Abs(score);
            if (Math.Abs(gradient) > scoreScale * tolerance * 5) converged = false;
            if (Math.Abs(oldScore - score) > scoreScale * tolerance) converged = false;
            if (halvings == maxHalvings) converged = true;
            if (converged) break;
        }
        return rho;
    }

    // mgcv pcls: minimise ‖y − Xp‖² + λ p'Sp subject to a'p ≥ 0 (primal active-set method). The problem is strictly
    // convex, so the solution does not depend on the feasible start (a strictly increasing function).
    private static double[] MonotoneLeastSquares(
        double[][] x, double[,] penalty, double lambda, double[] y, List<double[]> constraints, double[] knots)
    {
        int p = knots.Length;
        var h = new double[p, p];
        var g = new double[p];
        for (int i = 0; i < x.Length; i++)
            for (int a = 0; a < p; a++)
            {
                g[a] += x[i][a] * y[i];
                for (int b = 0; b < p; b++) h[a, b] += x[i][a] * x[i][b];
            }
        for (int a = 0; a < p; a++)
            for (int b = 0; b < p; b++)
                h[a, b] += lambda * penalty[a, b];

        var rows = constraints.Select(c => { double s = Math.Sqrt(Dot(c, c)); return c.Select(v => v / s).ToArray(); }).ToList();
        var current = knots.Select(t => 1 + (t - knots[0]) / (knots[^1] - knots[0])).ToArray();
        var working = new List<int>();

        for (int iteration = 0; iteration < 500; iteration++)
        {
            // Orthonormal basis of the working rows (q) and of their null space (z); rows = qᵀ r.
            var q = new List<double[]>();
            var r = new List<double[]>();
            foreach (int index in working)
            {
                var vector = (double[])rows[index].Clone();
                var coefficients = new double[working.Count];
                for (int pass = 0; pass < 2; pass++)
                    for (int m = 0; m < q.Count; m++)
                    {
                        double projection = Dot(q[m], vector);
                        coefficients[m] += projection;
                        for (int a = 0; a < p; a++) vector[a] -= projection * q[m][a];
                    }
                double length = Math.Sqrt(Dot(vector, vector));
                coefficients[q.Count] = length;
                q.Add(vector.Select(v => v / length).ToArray());
                r.Add(coefficients);
            }
            var z = new List<double[]>();
            for (int e = 0; e < p && z.Count < p - q.Count; e++)
            {
                var vector = new double[p];
                vector[e] = 1;
                for (int pass = 0; pass < 2; pass++)
                    foreach (var basis in q.Concat(z))
                    {
                        double projection = Dot(basis, vector);
                        for (int a = 0; a < p; a++) vector[a] -= projection * basis[a];
                    }
                double length = Math.Sqrt(Dot(vector, vector));
                if (length > 1e-6) z.Add(vector.Select(v => v / length).ToArray());
            }

            var target = new double[p];
            if (z.Count > 0)
            {
                var reduced = new double[z.Count, z.Count];
                var rhs = new double[z.Count];
                for (int i = 0; i < z.Count; i++)
                {
                    rhs[i] = Dot(z[i], g);
                    var hz = Enumerable.Range(0, p).Select(a => Enumerable.Range(0, p).Sum(b => h[a, b] * z[i][b])).ToArray();
                    for (int j = 0; j < z.Count; j++) reduced[i, j] = Dot(hz, z[j]);
                }
                var u = StatisticsHelper.SolveSymmetricPositiveDefinite(reduced, rhs);
                for (int i = 0; i < z.Count; i++)
                    for (int a = 0; a < p; a++) target[a] += u[i] * z[i][a];
            }

            var direction = target.Select((v, a) => v - current[a]).ToArray();
            double fraction = 1;
            int blocking = -1;
            double directionScale = 1e-12 * (1 + Math.Sqrt(Dot(direction, direction)));
            for (int c = 0; c < rows.Count; c++)
            {
                if (working.Contains(c)) continue;
                double slope = Dot(rows[c], direction);
                if (slope >= -directionScale) continue;
                double ratio = Math.Max(Dot(rows[c], current), 0) / -slope;
                if (ratio < fraction)
                {
                    fraction = ratio;
                    blocking = c;
                }
            }
            if (blocking >= 0)
            {
                current = current.Select((v, a) => v + fraction * direction[a]).ToArray();
                working.Add(blocking);
                continue;
            }

            current = target;
            // Multipliers μ of the working rows: gradient = Σ μ_i row_i.
            var gradient = Enumerable.Range(0, p).Select(a => Enumerable.Range(0, p).Sum(b => h[a, b] * current[b]) - g[a]).ToArray();
            var multipliers = new double[working.Count];
            for (int i = working.Count - 1; i >= 0; i--)
            {
                double sum = Dot(q[i], gradient);
                for (int j = i + 1; j < working.Count; j++) sum -= r[j][i] * multipliers[j];
                multipliers[i] = sum / r[i][i];
            }
            double tolerance = -1e-9 * (1 + Math.Sqrt(Dot(g, g)));
            int drop = -1;
            for (int i = 0; i < working.Count; i++)
            {
                if (multipliers[i] >= tolerance) continue;
                // Late iterations take the lowest constraint index (Bland), which cannot cycle.
                if (drop < 0 || (iteration < 250 ? multipliers[i] < multipliers[drop] : working[i] < working[drop]))
                    drop = i;
            }
            if (drop < 0) break;
            working.RemoveAt(drop);
        }
        return current;
    }

    #endregion
}
