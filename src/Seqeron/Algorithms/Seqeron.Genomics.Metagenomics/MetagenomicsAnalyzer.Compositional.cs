namespace Seqeron.Genomics.Metagenomics;

// Normalisation and compositional-data methods for differential abundance. ALDEx2 (Fernandes et al. 2013, PLoS ONE
// 8:e67019; 2014, Microbiome 2:15) is a port of the Bioconductor package ALDEx2 1.34.0 (R/clr_function.r,
// iqlr_features.r, clr_ttest.r, stats.fast.R, clr_effect.r, aldex-scaleSim.R, rdirichlet.r); the CZM zero replacement
// of its "lvha" denominator is zCompositions::cmultRepl(method = "CZM").
public static partial class MetagenomicsAnalyzer
{
    #region Normalisation and compositional differential abundance

    /// <summary>Per-sample normalisation of abundances.</summary>
    public enum AbundanceTransform
    {
        /// <summary>The abundances as supplied.</summary>
        None,

        /// <summary>Total-sum scaling: each abundance divided by the sample's total (relative abundance).</summary>
        TotalSumScaling,

        /// <summary>Centred log-ratio (Aitchison 1986) in base 2: log2(x) − mean(log2 x) over all taxa of the study,
        /// after adding the pseudocount to every abundance.</summary>
        CentredLogRatio
    }

    /// <summary>Options of <see cref="AnalyzeDifferentialAbundance(IEnumerable{IReadOnlyDictionary{string, double}}, IEnumerable{IReadOnlyDictionary{string, double}}, DifferentialAbundanceOptions)"/>.</summary>
    public sealed record DifferentialAbundanceOptions
    {
        /// <summary>Normalisation applied to every sample before testing (default none).</summary>
        public AbundanceTransform Transform { get; init; } = AbundanceTransform.None;

        /// <summary>Added to every abundance before the centred log-ratio (default 0.5, the prior of ALDEx2).</summary>
        public double Pseudocount { get; init; } = 0.5;

        /// <summary>Alternative of the Welch test about condition 1 relative to condition 2.</summary>
        public TestAlternative Alternative { get; init; } = TestAlternative.TwoSided;

        /// <summary>A significant taxon has a p-value below this and an absolute log2 difference above 1.</summary>
        public double PValueThreshold { get; init; } = 0.05;

        /// <summary>Judge significance on the Benjamini-Hochberg adjusted p-value.</summary>
        public bool UseAdjustedPValue { get; init; }
    }

    /// <summary>
    /// Normalises every profile over the union of all taxa (ordinal names, in order of first appearance; a taxon absent from a profile is 0): total-sum
    /// scaling, or the base-2 centred log-ratio (<c>skbio.stats.composition.clr</c>/ln 2 of x + pseudocount).
    /// </summary>
    /// <returns>One dictionary per profile holding every taxon of the study.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="profiles"/> or a profile is null.</exception>
    /// <exception cref="ArgumentException">A sample total is 0 (total-sum scaling), or an abundance plus pseudocount is
    /// 0 (centred log-ratio).</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance or the pseudocount is negative or not finite, or the
    /// transform is undefined.</exception>
    public static IReadOnlyList<IReadOnlyDictionary<string, double>> TransformAbundances(
        IEnumerable<IReadOnlyDictionary<string, double>> profiles,
        AbundanceTransform transform,
        double pseudocount = 0.5)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        var list = profiles.ToList();
        var (taxa, values) = TransformProfiles(list, transform, pseudocount);
        return Enumerable.Range(0, list.Count)
            .Select(s => (IReadOnlyDictionary<string, double>)Enumerable.Range(0, taxa.Count)
                .ToDictionary(t => taxa[t], t => values[t][s], StringComparer.Ordinal))
            .ToList();
    }

    // The aligned taxa and, per taxon, its normalised abundance in every profile.
    private static (List<string> Taxa, List<double[]> Values) TransformProfiles(
        IReadOnlyList<IReadOnlyDictionary<string, double>> profiles, AbundanceTransform transform, double pseudocount)
    {
        if (!Enum.IsDefined(transform))
            throw new ArgumentOutOfRangeException(nameof(transform), transform, "Unknown transform.");
        if (!(pseudocount >= 0) || !double.IsFinite(pseudocount))
            throw new ArgumentOutOfRangeException(nameof(pseudocount), pseudocount, "The pseudocount must be finite and non-negative.");

        var (taxa, values) = AlignProfiles(profiles);
        int samples = values.Count == 0 ? 0 : profiles.Count;
        for (int s = 0; s < samples; s++)
        {
            if (transform == AbundanceTransform.TotalSumScaling)
            {
                double total = values.Sum(v => v[s]);
                if (!(total > 0))
                    throw new ArgumentException($"Sample {s} has no abundance to scale.", nameof(profiles));
                foreach (var v in values) v[s] /= total;
            }
            else if (transform == AbundanceTransform.CentredLogRatio)
            {
                foreach (var v in values)
                {
                    if (!(v[s] + pseudocount > 0))
                        throw new ArgumentException("The centred log-ratio needs a positive pseudocount for zeros.", nameof(pseudocount));
                    v[s] = Math.Log2(v[s] + pseudocount);
                }
                double mean = values.Average(v => v[s]);
                foreach (var v in values) v[s] -= mean;
            }
        }

        return (taxa, values);
    }

    /// <summary>
    /// <see cref="AnalyzeDifferentialAbundance(IEnumerable{IReadOnlyDictionary{string, double}}, IEnumerable{IReadOnlyDictionary{string, double}}, TestAlternative, double, bool)"/>
    /// after normalising every sample (<see cref="TransformAbundances"/>). With total-sum scaling the effect is
    /// log2(mean2/mean1) of the relative abundances; with the centred log-ratio it is mean(clr2) − mean(clr1), a log2
    /// fold change of the ratio to the sample's geometric mean.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument or a sample is null.</exception>
    /// <exception cref="ArgumentException">See <see cref="TransformAbundances"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance or option is invalid.</exception>
    public static IReadOnlyList<DifferentialTaxon> AnalyzeDifferentialAbundance(
        IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
        IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
        DifferentialAbundanceOptions options)
    {
        ArgumentNullException.ThrowIfNull(condition1Samples);
        ArgumentNullException.ThrowIfNull(condition2Samples);
        ArgumentNullException.ThrowIfNull(options);
        if (!Enum.IsDefined(options.Alternative))
            throw new ArgumentOutOfRangeException(nameof(options), options.Alternative, "Unknown alternative.");
        var c1 = condition1Samples.ToList();
        var c2 = condition2Samples.ToList();
        if (c1.Count == 0 || c2.Count == 0)
            return Array.Empty<DifferentialTaxon>();

        if (options.Transform != AbundanceTransform.CentredLogRatio)
        {
            var scaled = TransformAbundances(c1.Concat(c2), options.Transform, options.Pseudocount);
            return AnalyzeDifferentialAbundance(scaled.Take(c1.Count), scaled.Skip(c1.Count), options.Alternative,
                options.PValueThreshold, options.UseAdjustedPValue);
        }

        // Log-ratios are signed: their difference of means is the effect.
        var (taxa, values) = TransformProfiles(c1.Concat(c2).ToList(), options.Transform, options.Pseudocount);
        return TestTaxa(taxa, values, c1.Count,
            (values1, values2) => StatisticsHelper.RMean(values2) - StatisticsHelper.RMean(values1),
            options.Alternative, options.PValueThreshold, options.UseAdjustedPValue);
    }

    /// <summary>Features whose geometric mean is the denominator of ALDEx2's log-ratio (<c>denom</c>).</summary>
    public enum Aldex2Denominator
    {
        /// <summary>All features: the centred log-ratio (default).</summary>
        All,

        /// <summary>Features whose clr variance lies inside the interquartile range in every condition and overall.</summary>
        InterQuartileLogRatio,

        /// <summary>Per condition, all features except those absent from the whole condition but present elsewhere.</summary>
        Zero,

        /// <summary>Features of low clr variance (lowest quartile) and high relative abundance (top quartile) in every
        /// condition.</summary>
        LowVarianceHighAbundance,

        /// <summary>The median instead of the mean of log2 over all features.</summary>
        Median
    }

    /// <summary>Options of <see cref="AnalyzeDifferentialAbundanceAldex2"/>.</summary>
    public sealed record Aldex2Options
    {
        /// <summary>Monte-Carlo Dirichlet instances per sample (ALDEx2 <c>mc.samples</c>, default 128).</summary>
        public int MonteCarloSamples { get; init; } = 128;

        /// <summary>Seed of the Monte-Carlo draws.</summary>
        public int Seed { get; init; } = 1;

        /// <summary>Denominator of the log-ratio.</summary>
        public Aldex2Denominator Denominator { get; init; } = Aldex2Denominator.All;

        /// <summary>User-defined denominator taxa (ALDEx2 <c>denom</c> = feature indices); overrides
        /// <see cref="Denominator"/> when given.</summary>
        public IReadOnlyCollection<string>? DenominatorTaxa { get; init; }

        /// <summary>Paired design: sample i of condition 1 pairs with sample i of condition 2.</summary>
        public bool Paired { get; init; }

        /// <summary>Standard deviation of the scale uncertainty of ALDEx2's default scale model (<c>gamma</c>); null
        /// for none. When set, the log-ratio is taken to the geometric mean of all features plus the scale noise, and the
        /// denominator options are not used (as ALDEx2).</summary>
        public double? Gamma { get; init; }

        /// <summary>Own scale model (ALDEx2 <c>gamma</c> matrix): for every sample (condition 1 first) one positive scale
        /// W per Monte-Carlo instance; the log-ratio is then log2(p) + log2(W). Excludes <see cref="Gamma"/>; the
        /// denominator options are not used.</summary>
        public IReadOnlyList<IReadOnlyList<double>>? ScaleSamples { get; init; }
    }

    /// <summary>One taxon of an ALDEx2 analysis (columns of <c>aldex.effect</c> and <c>aldex.ttest</c>). Differences are
    /// condition 2 − condition 1, in log2 of the ratio to the denominator.</summary>
    public readonly record struct Aldex2Taxon(
        string Taxon,
        double MedianClr,
        double MedianClrCondition1,
        double MedianClrCondition2,
        double DifferenceBetween,
        double DifferenceWithin,
        double Effect,
        double EffectLow,
        double EffectHigh,
        double Overlap,
        double WelchPValue,
        double WelchAdjustedPValue,
        double WilcoxonPValue,
        double WilcoxonAdjustedPValue);

    /// <summary>
    /// ALDEx2 differential abundance of two conditions from read counts: <c>mc</c> instances of each sample's
    /// composition are drawn from Dirichlet(counts + 0.5), each is transformed to log-ratios (centred log-ratio by
    /// default), and per instance the Welch t-test and the Wilcoxon rank-sum (or their paired forms) are run. Reported
    /// are the expected p-values and expected Benjamini-Hochberg p-values over the instances (<c>we.ep</c>,
    /// <c>we.eBH</c>, <c>wi.ep</c>, <c>wi.eBH</c>) and the effect sizes of <c>aldex.effect</c>. The result is a Monte-Carlo
    /// estimate, reproducible for a seed and statistically equal to the R package's.
    /// </summary>
    /// <param name="condition1Samples">Integer read counts per taxon of each sample of condition 1 (at least 2).</param>
    /// <param name="condition2Samples">The samples of condition 2 (at least 2).</param>
    /// <param name="options">Monte-Carlo, denominator and design options; null for the ALDEx2 defaults.</param>
    /// <returns>One entry per taxon with a read in some sample, in order of first appearance.</returns>
    /// <exception cref="ArgumentNullException">A condition or a sample is null.</exception>
    /// <exception cref="ArgumentException">Fewer than 2 samples in a condition, unequal numbers in a paired design, a
    /// count that is not an integer, fewer than 2 taxa, an unknown or empty denominator, or a denominator selection
    /// that leaves 5 or fewer features (IQLR / LVHA, as ALDEx2).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count or option is out of range.</exception>
    public static IReadOnlyList<Aldex2Taxon> AnalyzeDifferentialAbundanceAldex2(
        IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
        IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
        Aldex2Options? options = null)
    {
        options ??= new Aldex2Options();
        var data = PrepareAldex2(condition1Samples, condition2Samples, options);
        var random = new Random(options.Seed);
        int mc = options.MonteCarloSamples, features = data.Taxa.Count, samples = data.Counts[0].Length;

        // Dirichlet instances: proportions[sample][instance][feature].
        var proportions = new double[samples][][];
        for (int s = 0; s < samples; s++)
        {
            proportions[s] = new double[mc][];
            for (int m = 0; m < mc; m++)
            {
                var p = new double[features];
                double total = 0;
                for (int f = 0; f < features; f++)
                {
                    // A shape-0.5 deviate can underflow to 0; its logarithm must stay finite.
                    p[f] = Math.Max(StatisticsHelper.NextGamma(random, data.Counts[f][s] + Aldex2Prior), double.Epsilon);
                    total += p[f];
                }
                for (int f = 0; f < features; f++) p[f] = Math.Max(p[f] / total, double.Epsilon);
                proportions[s][m] = p;
            }
        }

        double[][][] logRatios;
        if (options.ScaleSamples is { } scales)
            logRatios = GivenScaleLogRatios(proportions, scales);
        else if (options.Gamma is { } gamma)
            logRatios = ScaleSimulatedLogRatios(proportions, data.First, gamma, random);
        else
            logRatios = LogRatios(proportions, data);
        return SummariseAldex2(data.Taxa, logRatios, data.First, options.Paired, random);
    }

    private const double Aldex2Prior = 0.5;
    private const int Aldex2MaxEffectDraws = 10000;

    // Features (rows with a non-zero total), their counts over the samples of condition 1 then condition 2, and the
    // denominator features of each sample.
    private sealed record Aldex2Data(List<string> Taxa, List<double[]> Counts, int First, int[][] Denominator, bool Median);

    private static Aldex2Data PrepareAldex2(
        IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
        IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
        Aldex2Options options)
    {
        ArgumentNullException.ThrowIfNull(condition1Samples);
        ArgumentNullException.ThrowIfNull(condition2Samples);
        var c1 = condition1Samples.ToList();
        var c2 = condition2Samples.ToList();
        if (c1.Count < 2 || c2.Count < 2)
            throw new ArgumentException("Each condition needs at least two samples.");
        if (options.Paired && c1.Count != c2.Count)
            throw new ArgumentException("A paired design needs equally many samples in both conditions.");
        if (options.MonteCarloSamples < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MonteCarloSamples, "Monte-Carlo samples must be positive.");
        if (!Enum.IsDefined(options.Denominator))
            throw new ArgumentOutOfRangeException(nameof(options), options.Denominator, "Unknown denominator.");
        if (options.Gamma is { } g && (!(g >= 0) || !double.IsFinite(g)))
            throw new ArgumentOutOfRangeException(nameof(options), g, "Gamma must be finite and non-negative.");

        var (allTaxa, allCounts) = AlignProfiles(c1.Concat(c2).ToList());
        var taxa = new List<string>();
        var counts = new List<double[]>();
        for (int f = 0; f < allTaxa.Count; f++)
        {
            if (allCounts[f].Any(v => v != Math.Floor(v)))
                throw new ArgumentException($"ALDEx2 needs integer read counts; '{allTaxa[f]}' has a fraction.");
            if (allCounts[f].Sum() > 0)
            {
                taxa.Add(allTaxa[f]);
                counts.Add(allCounts[f]);
            }
        }
        if (taxa.Count < 2)
            throw new ArgumentException("ALDEx2 needs at least two taxa with reads.");

        int samples = c1.Count + c2.Count;
        if (options.ScaleSamples is { } scales)
        {
            if (options.Gamma is not null)
                throw new ArgumentException("Give either gamma or scale samples.");
            if (scales.Count != samples || scales.Any(w => w is null || w.Count != options.MonteCarloSamples))
                throw new ArgumentException("Scale samples need one value per sample and Monte-Carlo instance.");
            if (scales.Any(w => w.Any(v => !(v > 0) || !double.IsFinite(v))))
                throw new ArgumentOutOfRangeException(nameof(options), "Scale samples must be finite and positive.");
        }

        // ALDEx2 ignores denom when a scale model (gamma) is used.
        var (denominator, median) = options.Gamma is null && options.ScaleSamples is null
            ? Aldex2DenominatorFeatures(taxa, counts, c1.Count, options)
            : (Enumerable.Repeat(Enumerable.Range(0, taxa.Count).ToArray(), samples).ToArray(), false);
        if (denominator.Length != samples || denominator.Any(d => d.Length == 0))
            throw new ArgumentException("The denominator holds no feature.");
        return new Aldex2Data(taxa, counts, c1.Count, denominator, median);
    }

    // aldex.set.mode on the counts (before the prior is added).
    private static (int[][] PerSample, bool Median) Aldex2DenominatorFeatures(
        List<string> taxa, List<double[]> counts, int first, Aldex2Options options)
    {
        int samples = counts[0].Length, features = taxa.Count;
        var conditions = new[] { Enumerable.Range(0, first).ToArray(), Enumerable.Range(first, samples - first).ToArray() };
        int[][] Same(int[] set) => Enumerable.Repeat(set, samples).ToArray();
        var all = Enumerable.Range(0, features).ToArray();

        if (options.DenominatorTaxa is { } chosen)
        {
            var index = taxa.Select((t, i) => (t, i)).ToDictionary(p => p.t, p => p.i, StringComparer.Ordinal);
            var set = chosen.Distinct(StringComparer.Ordinal).Select(t => index.TryGetValue(t, out int i)
                ? i
                : throw new ArgumentException($"Denominator taxon '{t}' has no reads in the study.")).ToArray();
            return (Same(set), false);
        }

        switch (options.Denominator)
        {
            case Aldex2Denominator.InterQuartileLogRatio:
                return (Same(InterQuartileFeatures(counts, conditions)), false);
            case Aldex2Denominator.LowVarianceHighAbundance:
                return (Same(LowVarianceHighAbundanceFeatures(counts, conditions)), false);
            case Aldex2Denominator.Zero:
                var perCondition = conditions.Select(group => all.Where(f =>
                    !(group.Sum(s => counts[f][s]) == 0 && counts[f].Sum() > 0)).ToArray()).ToArray();
                return (Enumerable.Range(0, samples).Select(s => perCondition[s < first ? 0 : 1]).ToArray(), false);
            default:
                return (Same(all), options.Denominator == Aldex2Denominator.Median);
        }
    }

    // clr[feature][sample] = log2(x) − mean over features, per sample.
    private static double[][] ClrBySample(IReadOnlyList<double[]> values)
    {
        int features = values.Count, samples = values[0].Length;
        var clr = values.Select(v => v.Select(Math.Log2).ToArray()).ToArray();
        for (int s = 0; s < samples; s++)
        {
            double mean = clr.Average(v => v[s]);
            for (int f = 0; f < features; f++) clr[f][s] -= mean;
        }
        return clr;
    }

    private static double SampleVariance(IReadOnlyList<double> values)
    {
        double n = values.Count;
        return StatisticsHelper.PopulationVariance(values) * n / (n - 1);
    }

    // iqlr.features: variance of the clr strictly inside the quartiles, in each condition and over all samples.
    private static int[] InterQuartileFeatures(List<double[]> counts, int[][] conditions)
    {
        bool hasZero = counts.Any(c => c.Contains(0));
        var clr = ClrBySample(hasZero ? counts.Select(c => c.Select(v => v + Aldex2Prior).ToArray()).ToList() : counts);
        IEnumerable<int> invariant = Enumerable.Range(0, counts.Count);
        foreach (var group in conditions.Append(Enumerable.Range(0, counts[0].Length).ToArray()))
        {
            var variance = clr.Select(row => SampleVariance(group.Select(s => row[s]).ToArray())).ToArray();
            double low = StatisticsHelper.SampleQuantileType7(variance, 0.25);
            double high = StatisticsHelper.SampleQuantileType7(variance, 0.75);
            invariant = invariant.Where(f => variance[f] < high && variance[f] > low).ToList();
        }
        return RequireMoreThanFive(invariant.ToArray());
    }

    // house.features: low clr variance and high mean clr in every condition; zeros replaced by CZM first.
    private static int[] LowVarianceHighAbundanceFeatures(List<double[]> counts, int[][] conditions)
    {
        var (kept, values) = counts.Any(c => c.Contains(0))
            ? CountZeroMultiplicative(counts)
            : (Enumerable.Range(0, counts.Count).ToArray(), counts);
        var clr = ClrBySample(values);
        IEnumerable<int> invariant = Enumerable.Range(0, values.Count);
        foreach (var group in conditions)
        {
            var variance = clr.Select(row => SampleVariance(group.Select(s => row[s]).ToArray())).ToArray();
            var abundance = clr.Select(row => group.Sum(s => row[s] / group.Length)).ToArray();
            double lowVariance = StatisticsHelper.SampleQuantileType7(variance, 0.25);
            double highAbundance = StatisticsHelper.SampleQuantileType7(abundance, 0.75);
            invariant = invariant.Where(f => variance[f] < lowVariance && abundance[f] > highAbundance).ToList();
        }
        return RequireMoreThanFive(invariant.Select(f => kept[f]).ToArray());
    }

    private static int[] RequireMoreThanFive(int[] features) => features.Length > 5
        ? features
        : throw new ArgumentException("Five or fewer features are eligible for the denominator.");

    // zCompositions::cmultRepl(t(counts), method = "CZM") (frac 0.65, threshold 0.5, adjust = TRUE): features with more
    // than 80 % zeros are dropped, each remaining zero becomes 0.65·0.5/(sample total), or 0.65 of the feature's smallest
    // observed proportion when that is smaller, and the other proportions of the sample are scaled to keep the sum 1.
    private static (int[] Kept, List<double[]> Proportions) CountZeroMultiplicative(List<double[]> counts)
    {
        const double fraction = 0.65, threshold = 0.5, maxZeroShare = 0.8;
        int samples = counts[0].Length;
        var kept = Enumerable.Range(0, counts.Count)
            .Where(f => counts[f].Count(v => v == 0) <= maxZeroShare * samples)
            .ToArray();
        var totals = Enumerable.Range(0, samples).Select(s => kept.Sum(f => counts[f][s])).ToArray();
        if (totals.Any(t => t == 0))
            throw new ArgumentException("A sample has no reads in the features eligible for zero replacement.");
        var proportions = kept.Select(f => counts[f].Select((v, s) => v / totals[s]).ToArray()).ToList();
        var minimum = proportions.Select(row => row.Where(v => v > 0).DefaultIfEmpty(0).Min()).ToArray();
        for (int s = 0; s < samples; s++)
        {
            double replaced = 0;
            var zero = new bool[kept.Length];
            for (int f = 0; f < kept.Length; f++)
            {
                if (proportions[f][s] != 0) continue;
                zero[f] = true;
                double value = fraction * threshold / totals[s];
                if (value > minimum[f]) value = fraction * minimum[f];
                proportions[f][s] = value;
                replaced += value;
            }
            for (int f = 0; f < kept.Length; f++)
                if (!zero[f]) proportions[f][s] *= 1 - replaced;
        }
        return (kept, proportions);
    }

    // log2(p) − mean (or median) of log2(p) over the sample's denominator features: [feature][sample][instance].
    private static double[][][] LogRatios(double[][][] proportions, Aldex2Data data)
    {
        int samples = proportions.Length, mc = proportions[0].Length, features = data.Taxa.Count;
        var result = NewCube(features, samples, mc);
        for (int s = 0; s < samples; s++)
        {
            var denominator = data.Denominator[s];
            for (int m = 0; m < mc; m++)
            {
                var logs = proportions[s][m].Select(Math.Log2).ToArray();
                var chosen = denominator.Select(f => logs[f]).ToArray();
                double centre = data.Median ? StatisticsHelper.Median(chosen) : chosen.Average();
                for (int f = 0; f < features; f++) result[f][s][m] = logs[f] - centre;
            }
        }
        return result;
    }

    // default.scale.model: log2 W(s, m) = log2 geometric mean of the instance + (condition 2) · N(0, gamma²)_m / ln 2.
    private static double[][][] ScaleSimulatedLogRatios(double[][][] proportions, int first, double gamma, Random random)
    {
        int samples = proportions.Length, mc = proportions[0].Length, features = proportions[0][0].Length;
        var noise = Enumerable.Range(0, mc).Select(_ => gamma * StatisticsHelper.NextStandardNormal(random)).ToArray();
        var result = NewCube(features, samples, mc);
        for (int s = 0; s < samples; s++)
        {
            for (int m = 0; m < mc; m++)
            {
                var logs = proportions[s][m].Select(Math.Log2).ToArray();
                double scale = logs.Average() + (s < first ? 0 : noise[m] / Math.Log(2));
                for (int f = 0; f < features; f++) result[f][s][m] = logs[f] - scale;
            }
        }
        return result;
    }

    // aldex.clr with a gamma matrix: log2(p) + log2(W).
    private static double[][][] GivenScaleLogRatios(double[][][] proportions, IReadOnlyList<IReadOnlyList<double>> scales)
    {
        int samples = proportions.Length, mc = proportions[0].Length, features = proportions[0][0].Length;
        var result = NewCube(features, samples, mc);
        for (int s = 0; s < samples; s++)
            for (int m = 0; m < mc; m++)
                for (int f = 0; f < features; f++)
                    result[f][s][m] = Math.Log2(proportions[s][m][f]) + Math.Log2(scales[s][m]);
        return result;
    }

    private static double[][][] NewCube(int features, int samples, int instances) => Enumerable.Range(0, features)
        .Select(_ => Enumerable.Range(0, samples).Select(_ => new double[instances]).ToArray())
        .ToArray();

    // aldex.ttest and aldex.effect on log-ratios [feature][sample][instance]; the first `first` samples are condition 1.
    private static IReadOnlyList<Aldex2Taxon> SummariseAldex2(
        IReadOnlyList<string> taxa, double[][][] values, int first, bool paired, Random random)
    {
        var tests = Aldex2Tests(values, first, paired);
        return taxa.Select((taxon, f) =>
        {
            var condition1 = values[f].Take(first).SelectMany(v => v).ToArray();
            var condition2 = values[f].Skip(first).SelectMany(v => v).ToArray();
            double median = StatisticsHelper.Median([.. condition1, .. condition2]);
            var effect = paired
                ? PairedEffect(values[f], first)
                : UnpairedEffect(condition1, condition2, random);
            return new Aldex2Taxon(taxon, median,
                StatisticsHelper.Median(condition1), StatisticsHelper.Median(condition2),
                effect.Between, effect.Within, effect.Effect, effect.Low, effect.High, effect.Overlap,
                tests.Welch[f], tests.WelchAdjusted[f], tests.Wilcoxon[f], tests.WilcoxonAdjusted[f]);
        }).ToList();
    }

    private readonly record struct Aldex2Effect(
        double Between, double Within, double Effect, double Low, double High, double Overlap);

    // Differences between random draws of the two conditions against the differences within them.
    private static Aldex2Effect UnpairedEffect(double[] condition1, double[] condition2, Random random)
    {
        double[] Draw(double[] values, int count) // sample(values, count) without replacement
        {
            var pool = (double[])values.Clone();
            for (int i = 0; i < count; i++)
            {
                int j = random.Next(i, pool.Length);
                (pool[i], pool[j]) = (pool[j], pool[i]);
            }
            return pool[..count];
        }

        double[] Within(double[] values)
        {
            int count = Math.Min(values.Length, Aldex2MaxEffectDraws);
            var a = Draw(values, count);
            var b = Draw(values, count);
            return a.Select((v, i) => Math.Abs(v - b[i])).ToArray();
        }

        var within1 = Within(condition1);
        var within2 = Within(condition2);
        int size = Math.Min(Math.Min(condition1.Length, condition2.Length), Aldex2MaxEffectDraws);
        var draw1 = Draw(condition1, size);
        var draw2 = Draw(condition2, size);
        var between = draw2.Select((v, i) => v - draw1[i]).ToArray();
        var largest = Enumerable.Range(0, size).Select(i => Math.Max(within1[i], within2[i])).ToArray();
        var effect = between.Select((b, i) =>
        {
            double ratio = b / largest[i];
            return double.IsNaN(ratio) ? 0 : ratio;
        }).ToArray();

        return new Aldex2Effect(
            StatisticsHelper.Median(between), StatisticsHelper.Median(largest), StatisticsHelper.Median(effect),
            QuantileOfRatios(effect, 0.025), QuantileOfRatios(effect, 0.975), Aldex2Overlap(effect));
    }

    private static Aldex2Effect PairedEffect(double[][] samples, int first)
    {
        var difference = Enumerable.Range(0, first)
            .SelectMany(i => samples[first + i].Select((v, m) => v - samples[i][m]))
            .ToArray();
        double between = StatisticsHelper.Median(difference);
        double within = 1.428 * StatisticsHelper.Median(difference.Select(d => Math.Abs(d - between)).ToArray());
        double effect = between / within;
        return new Aldex2Effect(between, within, double.IsNaN(effect) ? 0 : effect,
            StatisticsHelper.SampleQuantileType7(difference, 0.025) / within,
            StatisticsHelper.SampleQuantileType7(difference, 0.975) / within,
            Aldex2Overlap(difference));
    }

    // A within-condition difference of 0 gives an infinite ratio: order statistics still apply.
    private static double QuantileOfRatios(double[] values, double probability)
    {
        var sorted = (double[])values.Clone();
        Array.Sort(sorted);
        double index = (sorted.Length - 1) * probability;
        int low = (int)Math.Floor(index), high = (int)Math.Ceiling(index);
        double h = index - low;
        return h == 0 || sorted[high] == sorted[low] ? sorted[low] : (1 - h) * sorted[low] + h * sorted[high];
    }

    // min(aitchison.mean(c(negative, positive) + 0.5)): the smaller expected proportion of either sign.
    private static double Aldex2Overlap(double[] values)
    {
        double negative = Math.Round(values.Count(v => v < 0) + 0.5) + 0.5;
        double positive = Math.Round(values.Count(v => v > 0) + 0.5) + 0.5;
        double a = StatisticsHelper.Digamma(negative), b = StatisticsHelper.Digamma(positive);
        return 1.0 / (1.0 + Math.Exp(Math.Abs(a - b)));
    }

    private static (double[] Welch, double[] WelchAdjusted, double[] Wilcoxon, double[] WilcoxonAdjusted) Aldex2Tests(
        double[][][] values, int first, bool paired)
    {
        int features = values.Length, mc = values[0][0].Length;
        var welch = new double[features][]; // [feature] = { greater, less, greater adjusted, less adjusted }
        var wilcoxon = new double[features][];
        for (int f = 0; f < features; f++)
        {
            welch[f] = new double[4];
            wilcoxon[f] = new double[4];
        }

        // Exact rank-sum distribution of untied groups (both below 50 values), computed once.
        int second = values[0].Length - first;
        var exactTails = !paired && first < 50 && second < 50
            ? StatisticsHelper.MannWhitneyUpperTailProbabilities(first, second)
            : null;
        var welchUpper = new double[features];
        var wilcoxonUpper = new double[features];
        var x = new double[features][];
        var y = new double[features][];
        for (int f = 0; f < features; f++)
        {
            x[f] = new double[first];
            y[f] = new double[values[f].Length - first];
        }

        for (int m = 0; m < mc; m++)
        {
            for (int f = 0; f < features; f++)
            {
                for (int s = 0; s < first; s++) x[f][s] = values[f][s][m];
                for (int s = 0; s < y[f].Length; s++) y[f][s] = values[f][first + s][m];
            }

            // wilcox.fast: ties in any feature of the instance switch every feature to stats::wilcox.test.
            bool anyTies = paired && Enumerable.Range(0, features)
                .Any(f => x[f].Select((v, i) => v - y[f][i]).Distinct().Count() < first);
            for (int f = 0; f < features; f++)
                (welchUpper[f], wilcoxonUpper[f]) = paired
                    ? PairedUpperTails(x[f], y[f], anyTies)
                    : UnpairedUpperTails(x[f], y[f], exactTails);
            Accumulate(welchUpper, welch);
            Accumulate(wilcoxonUpper, wilcoxon);
        }

        double[] Expected(double[][] sums, int offset) =>
            sums.Select(s => Math.Min(s[offset], s[offset + 1]) / mc).ToArray();
        return (Expected(welch, 0), Expected(welch, 2), Expected(wilcoxon, 0), Expected(wilcoxon, 2));

        // Two-sided p from both one-sided ones: min(2p, 1), min(2(1 − p), 1), and p.adjust of each over the features.
        static void Accumulate(double[] upper, double[][] sums)
        {
            var greater = upper.Select(p => Math.Min(2 * p, 1)).ToArray();
            var less = upper.Select(p => Math.Min(2 * (1 - p), 1)).ToArray();
            var greaterAdjusted = StatisticsHelper.BenjaminiHochbergAdjust(greater);
            var lessAdjusted = StatisticsHelper.BenjaminiHochbergAdjust(less);
            for (int f = 0; f < upper.Length; f++)
            {
                sums[f][0] += greater[f];
                sums[f][1] += less[f];
                sums[f][2] += greaterAdjusted[f];
                sums[f][3] += lessAdjusted[f];
            }
        }
    }

    // t.fast / wilcox.fast: one-sided p of "condition 1 greater"; the rank test exact for untied groups below 50.
    private static (double Welch, double Wilcoxon) UnpairedUpperTails(double[] x, double[] y, double[]? exactTails)
    {
        double welch = StatisticsHelper.WelchTTestPValueOrLimit(x, y, TestAlternative.Greater);
        if (exactTails is not null)
        {
            var pooled = new double[x.Length + y.Length];
            x.CopyTo(pooled, 0);
            y.CopyTo(pooled, x.Length);
            Array.Sort(pooled);
            bool tied = false;
            for (int i = 1; i < pooled.Length && !tied; i++)
                tied = pooled[i] == pooled[i - 1];
            if (!tied)
            {
                int u = 0; // pairs with the value of condition 1 above that of condition 2
                foreach (double a in x)
                    foreach (double b in y)
                        if (a > b) u++;
                return (welch, exactTails[u]);
            }
        }

        double wilcoxon = StatisticsHelper.MannWhitneyUTest(x, y, TestAlternative.Greater,
            StatisticsHelper.RankTestMethod.Asymptotic, useContinuityCorrection: false).PValue;
        return (welch, wilcoxon);
    }

    // Paired t-test and signed-rank test, one-sided p of "condition 1 greater". Without ties in the instance, wilcox.fast
    // ranks a zero difference with the others as not positive (psignrank(V − 1, n)); wilcox.test drops zeros and uses
    // the normal approximation when there is a zero or a tie.
    private static (double Welch, double Wilcoxon) PairedUpperTails(double[] x, double[] y, bool anyTies)
    {
        int n = x.Length;
        var difference = x.Select((v, i) => v - y[i]).ToArray();
        double mean = difference.Average();
        double error = Math.Sqrt(SampleVariance(difference) / n);
        double welch;
        if (error > 0) welch = StatisticsHelper.StudentTCdf(-mean / error, n - 1);
        else if (mean == 0) welch = 0.5;
        else welch = mean > 0 ? 0 : 1;

        if (!anyTies)
            difference = difference.Select(d => d == 0 ? -double.Epsilon : d).ToArray(); // the smallest magnitude, negative
        bool exact = n < 50 && (!anyTies
            || (difference.All(d => d != 0) && difference.Select(Math.Abs).Distinct().Count() == n));
        double wilcoxon = StatisticsHelper.WilcoxonSignedRankTest(difference, new double[n], TestAlternative.Greater,
            exact ? StatisticsHelper.RankTestMethod.Exact : StatisticsHelper.RankTestMethod.Asymptotic).PValue;
        return (welch, wilcoxon);
    }

    #endregion
}
