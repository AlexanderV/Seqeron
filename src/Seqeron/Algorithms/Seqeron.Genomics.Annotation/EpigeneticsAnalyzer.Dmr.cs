using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    #region DMR options

    /// <summary>
    /// Multiple-testing adjustment of the per-window p-values (methylKit <c>calculateDiffMeth(adjust = ...)</c>).
    /// </summary>
    public enum DmrQValueMethod
    {
        /// <summary>SLIM (Wang, Tuominen &amp; Tsai 2011) — the methylKit default.</summary>
        Slim,

        /// <summary>Benjamini–Hochberg FDR (methylKit <c>"BH"</c> / <c>"fdr"</c>).</summary>
        BenjaminiHochberg,

        /// <summary>Holm (R <c>p.adjust "holm"</c>).</summary>
        Holm,

        /// <summary>Hochberg (R <c>p.adjust "hochberg"</c>).</summary>
        Hochberg,

        /// <summary>Hommel (R <c>p.adjust "hommel"</c>).</summary>
        Hommel,

        /// <summary>Bonferroni (R <c>p.adjust "bonferroni"</c>).</summary>
        Bonferroni,

        /// <summary>Benjamini–Yekutieli (R <c>p.adjust "BY"</c>).</summary>
        BenjaminiYekutieli,

        /// <summary>No adjustment (q = p; methylKit <c>"none"</c>).</summary>
        None,

        /// <summary>Storey q-values (methylKit <c>"qvalue"</c>, Bioconductor <c>qvalue</c>); fails when π0 ≤ 0.</summary>
        StoreyQValue
    }

    /// <summary>Which differentially methylated windows are returned (methylKit <c>getMethylDiff(type = ...)</c>).</summary>
    public enum DmrDirection
    {
        /// <summary>Hyper- and hypo-methylated (<c>"all"</c>).</summary>
        All,
        /// <summary>Treatment higher than control (<c>"hyper"</c>).</summary>
        Hyper,
        /// <summary>Treatment lower than control (<c>"hypo"</c>).</summary>
        Hypo
    }

    /// <summary>Test used when there is exactly one sample per group (methylKit <c>test</c>).</summary>
    public enum DmrPairTest
    {
        /// <summary>Two-sided Fisher's exact test (<c>"fast.fisher"</c>, the default).</summary>
        FisherExact,
        /// <summary>Fisher mid-p (<c>"midPval"</c>).</summary>
        MidP
    }

    /// <summary>Overdispersion correction of the replicate logistic regression (methylKit <c>overdispersion</c>).</summary>
    public enum DmrOverdispersion
    {
        /// <summary>No correction (φ = 1, the methylKit default).</summary>
        None,
        /// <summary>McCullagh &amp; Nelder: φ = max(1, Σ Pearson residual² / (n − parameters)).</summary>
        MN,
        /// <summary>φ shrunk towards a prior estimated from all windows (limma <c>squeezeVar</c>), then max(1, φ).</summary>
        ShrinkMN
    }

    /// <summary>Reference distribution of the replicate likelihood-ratio test (methylKit <c>test</c>).</summary>
    public enum DmrDispersionTest
    {
        /// <summary>F test when φ &gt; 1, χ² otherwise (the methylKit default).</summary>
        F,
        /// <summary>Always χ²(1) on deviance/φ.</summary>
        ChiSquared
    }

    /// <summary>Definition of the group methylation level in <c>meth.diff</c> with replicates (methylKit <c>effect</c>).</summary>
    public enum DmrEffect
    {
        /// <summary>Σ C / Σ coverage of the group (<c>"wmean"</c>, the default).</summary>
        WeightedMean,
        /// <summary>Mean of the per-sample fractions.</summary>
        Mean,
        /// <summary>Mean of the fitted fractions of the regression.</summary>
        Predicted
    }

    /// <summary>
    /// Options of the methylKit DMR pipeline; every default is methylKit's (<see cref="MinCpGCount"/> = <c>cov.bases</c> = 0;
    /// the former repository default 3, "a single site is not a region", is now an explicit option value).
    /// </summary>
    public sealed record DmrOptions
    {
        /// <summary>
        /// Cytosine context to analyse (methylKit <c>methRead(context = "CpG"/"CHG"/"CHH")</c>): only sites whose
        /// <see cref="MethylationSite.Type"/> equals it enter the pipeline, the others are dropped before de-duplication,
        /// strand pooling and tiling. <c>null</c> (default) = every site (<c>context = "none"</c>).
        /// </summary>
        public MethylationType? Context { get; init; }

        /// <summary>
        /// <c>filterByCoverage(lo.count)</c> per sample before tiling: sites with coverage below this are dropped
        /// (see <see cref="FilterByCoverage"/>); <c>null</c> = off.
        /// </summary>
        public double? MinCoverage { get; init; }

        /// <summary><c>filterByCoverage(lo.perc)</c> in [0, 100]; overrides <see cref="MinCoverage"/>; <c>null</c> = off.</summary>
        public double? LowCoveragePercentile { get; init; }

        /// <summary><c>filterByCoverage(hi.count)</c>: sites with coverage at or above this are dropped (exclusive); <c>null</c> = off.</summary>
        public double? HighCoverage { get; init; }

        /// <summary><c>filterByCoverage(hi.perc)</c> in [0, 100] (PCR-duplicate filter, e.g. 99.9); overrides <see cref="HighCoverage"/>; <c>null</c> = off.</summary>
        public double? HighCoveragePercentile { get; init; }

        /// <summary><c>normalizeCoverage(method)</c> across all samples, after the coverage filter and before tiling (<see cref="NormalizeCoverage"/>); default none.</summary>
        public CoverageNormalization CoverageNormalization { get; init; } = CoverageNormalization.None;

        /// <summary>Tiling window width in bp (<c>win.size</c>).</summary>
        public int WindowSize { get; init; } = DefaultWindowSize;

        /// <summary>Distance between window starts (<c>step.size</c>); <c>null</c> = <see cref="WindowSize"/> (non-overlapping).</summary>
        public int? StepSize { get; init; }

        /// <summary>Minimum covered cytosines per sample and window (<c>cov.bases</c>).</summary>
        public int MinCpGCount { get; init; } = DefaultMinCpGCount;

        /// <summary>Minimum |meth.diff| as a fraction, strict (<c>difference</c>/100).</summary>
        public double MinDifference { get; init; } = DefaultMinDifference;

        /// <summary>q-value cutoff, strict (<c>qvalue</c>).</summary>
        public double MaxQValue { get; init; } = DefaultMaxQValue;

        /// <summary>Multiple-testing adjustment (<c>adjust</c>).</summary>
        public DmrQValueMethod QValueMethod { get; init; } = DmrQValueMethod.Slim;

        /// <summary>Hyper/hypo filter (<c>type</c>).</summary>
        public DmrDirection Direction { get; init; } = DmrDirection.All;

        /// <summary>Pool the two strands of every CpG of each sample before tiling (<c>unite(destrand = TRUE)</c>, see <see cref="MergeStrands(IEnumerable{MethylationSite},bool,double?)"/>).</summary>
        public bool Destrand { get; init; }

        /// <summary>Test for one sample per group.</summary>
        public DmrPairTest PairTest { get; init; } = DmrPairTest.FisherExact;

        /// <summary>Replicates: overdispersion correction.</summary>
        public DmrOverdispersion Overdispersion { get; init; } = DmrOverdispersion.None;

        /// <summary>Replicates: reference distribution.</summary>
        public DmrDispersionTest DispersionTest { get; init; } = DmrDispersionTest.F;

        /// <summary>Replicates: definition of <c>meth.diff</c>.</summary>
        public DmrEffect Effect { get; init; } = DmrEffect.WeightedMean;

        /// <summary>
        /// Replicates: minimum samples per group that must cover a window (<c>unite(min.per.group)</c>); <c>null</c> = every
        /// sample.
        /// </summary>
        public int? MinSamplesPerGroup { get; init; }

        /// <summary>
        /// Replicates: numeric covariates, one row per sample (control samples first, then treatment samples), the same number
        /// of columns in every row (<c>covariates</c>; code factors as indicator columns).
        /// </summary>
        public IReadOnlyList<IReadOnlyList<double>>? Covariates { get; init; }
    }

    #endregion

    #region Differentially Methylated Regions

    // methylKit default tiling window size in bp (tileMethylCounts win.size=1000).
    // Akalin et al. (2012) Genome Biology 13:R87; tileMethylCounts man page.
    private const int DefaultWindowSize = 1000;

    // methylKit default %methylation-difference cutoff = 25% = 0.25 as a fraction.
    // getMethylDiff difference=25; Akalin et al. (2012). The repository expresses
    // methylation as a fraction in [0,1], so 25 percentage points == 0.25.
    private const double DefaultMinDifference = 0.25;

    // Minimum number of covered cytosines per sample and window: methylKit tileMethylCounts `cov.bases`, default 0 (a tile
    // exists only where a site is covered, so 0 and 1 select the same windows). Callers that want "a region needs several
    // adjacent sites" (Akalin et al. 2012) pass minCpGCount explicitly (audit R3-A7.4; the former default was 3, unsourced).
    private const int DefaultMinCpGCount = 0;

    // methylKit getMethylDiff default q-value cutoff (qvalue = 0.01).
    private const double DefaultMaxQValue = 0.01;

    // methylKit estimateShrinkageMN: the prior is estimated from at most this many windows.
    private const int ShrinkageSampleSize = 100000;

    /// <summary>
    /// Identifies differentially methylated regions (DMRs) between two single-sample methylation profiles
    /// with the methylKit pipeline (Akalin et al. 2012): <c>tileMethylCounts</c> → <c>unite</c> →
    /// <c>calculateDiffMeth</c> (Fisher's exact test, SLIM q-values) → <c>getMethylDiff</c>, with methylKit's
    /// defaults (q-value &lt; 0.01, |difference| &gt; 25 %). See the full overload for the exact rules.
    /// </summary>
    /// <param name="sample1">Control sample methylation sites (per-site level + coverage).</param>
    /// <param name="sample2">Treatment sample methylation sites.</param>
    /// <param name="windowSize">Tiling window width in bp (win.size = step.size). Default 1000.</param>
    /// <param name="minDifference">Minimum absolute window methylation difference, fraction in [0,1], strict. Default 0.25.</param>
    /// <param name="minCpGCount">Minimum covered cytosines per sample in a window (methylKit <c>cov.bases</c>, default 0).</param>
    /// <returns>DMRs ordered by window position.</returns>
    /// <exception cref="ArgumentNullException">A sample enumerable is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize = DefaultWindowSize,
        double minDifference = DefaultMinDifference,
        int minCpGCount = DefaultMinCpGCount)
        => FindDMRs(sample1, sample2, windowSize, minDifference, minCpGCount, DefaultMaxQValue, DmrQValueMethod.Slim);

    /// <summary>
    /// Identifies differentially methylated regions (DMRs) between two single-sample methylation profiles with the
    /// methylKit pipeline (Akalin et al. 2012, Genome Biology 13:R87), reproduced rule by rule:
    /// <list type="number">
    /// <item><description><b>Tiling</b> (<c>tileMethylCounts</c>, win.size = step.size = <paramref name="windowSize"/>): fixed,
    /// non-overlapping genomic windows anchored at coordinate 0 — position p belongs to window ⌊p / windowSize⌋. Per sample
    /// the window's methylated reads C, unmethylated reads T and number of covered cytosines are summed over its sites
    /// (C = round(level · coverage); a site with coverage 0 is not covered). A window is kept for a sample when it has at
    /// least <paramref name="minCpGCount"/> covered cytosines (<c>cov.bases</c>).</description></item>
    /// <item><description><b>Unite</b>: only windows kept in <em>both</em> samples are tested; a window missing in one sample
    /// is not tested (no zero-fill).</description></item>
    /// <item><description><b>Test</b> (<c>calculateDiffMeth</c>, one sample per group): two-sided Fisher's exact test on the pooled
    /// 2×2 table [[C₁,T₁],[C₂,T₂]]; the window difference is <c>meth.diff</c> = C₂/(C₂+T₂) − C₁/(C₁+T₁) (treatment −
    /// control, coverage-weighted, as a fraction); q-values are computed over <em>all</em> tested windows
    /// (<paramref name="qValueMethod"/>).</description></item>
    /// <item><description><b>Select</b> (<c>getMethylDiff</c>): q-value &lt; <paramref name="maxQValue"/> and |meth.diff| &gt;
    /// <paramref name="minDifference"/> (both strict); hyper-methylated when meth.diff &gt; 0, hypo-methylated when &lt; 0.</description></item>
    /// </list>
    /// Replicate groups use <see cref="FindDMRsWithReplicates"/>; overlapping windows, destranding and the hyper/hypo filter
    /// use <see cref="FindDMRs(IEnumerable{MethylationSite},IEnumerable{MethylationSite},DmrOptions)"/>.
    /// </summary>
    /// <param name="sample1">Control sample methylation sites (per-site level + coverage; one record per position, the last wins).</param>
    /// <param name="sample2">Treatment sample methylation sites.</param>
    /// <param name="windowSize">Tiling window width in bp (&gt; 0).</param>
    /// <param name="minDifference">Minimum absolute window methylation difference, fraction in [0,1] (methylKit <c>difference</c>/100), strict.</param>
    /// <param name="minCpGCount">Minimum covered cytosines per sample in a window (≥ 0; methylKit <c>cov.bases</c>, default 0).</param>
    /// <param name="maxQValue">q-value cutoff in (0,1] (methylKit <c>qvalue</c>, strict <c>&lt;</c>).</param>
    /// <param name="qValueMethod">Adjustment of the Fisher p-values (methylKit <c>adjust</c>; default SLIM).</param>
    /// <returns>
    /// DMRs ordered by window position; <see cref="DifferentiallyMethylatedRegion.Start"/>/<see cref="DifferentiallyMethylatedRegion.End"/>
    /// are the first/last covered cytosine of the window.
    /// </returns>
    /// <exception cref="ArgumentNullException">A sample enumerable is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize,
        double minDifference,
        int minCpGCount,
        double maxQValue,
        DmrQValueMethod qValueMethod = DmrQValueMethod.Slim)
        => FindDMRs(sample1, sample2, new DmrOptions
        {
            WindowSize = windowSize,
            MinDifference = minDifference,
            MinCpGCount = minCpGCount,
            MaxQValue = maxQValue,
            QValueMethod = qValueMethod
        });

    /// <summary>
    /// One sample per group with every methylKit option of this regime (<see cref="DmrOptions"/>): overlapping windows
    /// (<c>step.size</c>: window k covers [k·step, k·step + win − 1], per sample the last window is
    /// ⌊(max position + 1 − (win − step))/step⌋, as <c>tileMethylCounts</c>), destranding, p-value adjustment, mid-p, and the
    /// hyper/hypo filter.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Covariates are supplied (two samples leave no residual degree of freedom).</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option or a site is out of range.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        DmrOptions options)
    {
        ArgumentNullException.ThrowIfNull(sample1);
        ArgumentNullException.ThrowIfNull(sample2);
        ArgumentNullException.ThrowIfNull(options);
        return PrepareDmrCall(new[] { sample1.ToList(), sample2.ToList() }, 1, options);
    }

    /// <summary>
    /// The methylKit replicate regime (<c>tileMethylCounts</c> per sample → <c>unite(min.per.group)</c> →
    /// <c>calculateDiffMeth</c> → <c>getMethylDiff</c>). With more than two samples in total each window is tested by
    /// logistic regression of the per-sample counts (C, coverage) on the group indicator (plus
    /// <see cref="DmrOptions.Covariates"/>): the likelihood-ratio statistic (deviance of the model without the group minus the
    /// full model) divided by the dispersion φ (<see cref="DmrOptions.Overdispersion"/>) is referred to F(1, n − p) when
    /// φ &gt; 1 and <see cref="DmrOptions.DispersionTest"/> is F, else to χ²(1); <c>meth.diff</c> is the treatment minus control
    /// group level (<see cref="DmrOptions.Effect"/>). With exactly one sample per group the pairwise test of
    /// <see cref="FindDMRs(IEnumerable{MethylationSite},IEnumerable{MethylationSite},DmrOptions)"/> is used, as methylKit does.
    /// </summary>
    /// <param name="controlSamples">One site list per control sample (≥ 1).</param>
    /// <param name="treatmentSamples">One site list per treatment sample (≥ 1).</param>
    /// <param name="options">Pipeline options; <c>null</c> = methylKit defaults.</param>
    /// <returns>DMRs ordered by window position; start/end/CpG count over the samples that cover the window.</returns>
    /// <exception cref="ArgumentNullException">A sample list or one of its samples is null.</exception>
    /// <exception cref="ArgumentException">A group is empty, the covariate table has the wrong shape or there are too many covariates.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option or a site is out of range.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRsWithReplicates(
        IReadOnlyList<IEnumerable<MethylationSite>> controlSamples,
        IReadOnlyList<IEnumerable<MethylationSite>> treatmentSamples,
        DmrOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(controlSamples);
        ArgumentNullException.ThrowIfNull(treatmentSamples);
        if (controlSamples.Count == 0 || treatmentSamples.Count == 0)
            throw new ArgumentException("Each group needs at least one sample.",
                controlSamples.Count == 0 ? nameof(controlSamples) : nameof(treatmentSamples));

        var samples = controlSamples.Concat(treatmentSamples)
            .Select(s => s?.ToList() ?? throw new ArgumentException("A sample is null."))
            .ToArray();
        return PrepareDmrCall(samples, controlSamples.Count, options ?? new DmrOptions());
    }

    // Eager validation; samples are ordered control first.
    private static IEnumerable<DifferentiallyMethylatedRegion> PrepareDmrCall(
        List<MethylationSite>[] samples, int controlCount, DmrOptions options)
    {
        int step = options.StepSize ?? options.WindowSize;
        Require(options.WindowSize >= 1, "Window size must be positive.");
        Require(step >= 1, "Step size must be positive.");
        Require(options.MinCpGCount >= 0, "Minimum CpG count must not be negative.");
        Require(options.MinDifference >= 0.0 && options.MinDifference <= 1.0, "Minimum difference must be in [0, 1].");
        Require(options.MaxQValue > 0.0 && options.MaxQValue <= 1.0, "q-value cutoff must be in (0, 1].");
        Require(options.Context is not { } context || Enum.IsDefined(context), "Unknown context.");
        Require(Enum.IsDefined(options.QValueMethod) && Enum.IsDefined(options.Direction) && Enum.IsDefined(options.PairTest)
            && Enum.IsDefined(options.Overdispersion) && Enum.IsDefined(options.DispersionTest) && Enum.IsDefined(options.Effect),
            "Unknown option value.");
        Require(Enum.IsDefined(options.CoverageNormalization), "Unknown coverage normalisation.");
        Require((options.MinCoverage is not { } lc || double.IsFinite(lc)) && (options.HighCoverage is not { } hc || double.IsFinite(hc)),
            "Coverage cut-offs must be finite.");
        Require((options.LowCoveragePercentile is not { } lp || (lp >= 0.0 && lp <= 100.0))
            && (options.HighCoveragePercentile is not { } hp || (hp >= 0.0 && hp <= 100.0)),
            "Coverage percentiles must lie in [0, 100].");
        int smallestGroup = Math.Min(controlCount, samples.Length - controlCount);
        Require(options.MinSamplesPerGroup is not { } minimum || (minimum >= 1 && minimum <= smallestGroup),
            "Minimum samples per group must be between 1 and the size of the smallest group.");

        var covariates = ReadCovariates(options.Covariates, samples.Length);
        foreach (var sample in samples)
            ValidateProfileSites(sample);

        return FindDMRsIterator(samples, controlCount, covariates, step, options);

        static void Require(bool condition, string message, [System.Runtime.CompilerServices.CallerArgumentExpression(nameof(condition))] string? rule = null)
        {
            if (!condition)
                throw new ArgumentOutOfRangeException(rule, message);
        }
    }

    private static double[][] ReadCovariates(IReadOnlyList<IReadOnlyList<double>>? covariates, int sampleCount)
    {
        if (covariates is null)
            return Enumerable.Range(0, sampleCount).Select(_ => Array.Empty<double>()).ToArray();

        if (covariates.Count != sampleCount || covariates.Any(row => row is null))
            throw new ArgumentException("Covariates need one row per sample (controls first, then treatments).", nameof(covariates));
        int columns = covariates[0].Count;
        var rows = covariates.Select(row => row.ToArray()).ToArray();
        if (rows.Any(row => row.Length != columns || row.Any(v => !double.IsFinite(v))))
            throw new ArgumentException("Every covariate row needs the same number of finite values.", nameof(covariates));
        // methylKit .checksCalculateDiffMeth: ncol(covariates) + 2 >= number of samples is refused.
        if (columns > 0 && columns + 2 >= sampleCount)
            throw new ArgumentException("Too many covariates/too few replicates.", nameof(covariates));
        return rows;
    }

    // Per-sample, per-window pooled counts (methylKit regionCounts: sum of numCs, numTs and the number of covered bases).
    private sealed class TileCounts
    {
        public long Methylated;
        public long Unmethylated;
        public readonly List<int> Positions = new();
        public int Covered => Positions.Count;
        public long Coverage => Methylated + Unmethylated;
        public double Fraction => (double)Methylated / Coverage;
    }

    private static SortedDictionary<long, TileCounts> TileSample(
        IReadOnlyCollection<MethylationSite> sites, int windowSize, int step, int minCovered)
    {
        var tiles = new SortedDictionary<long, TileCounts>();
        var covered = sites.Where(s => s.Coverage > 0).ToList(); // methylKit input contains covered bases only
        if (covered.Count == 0)
            return tiles;

        // tileMethylCounts: numTiles = floor((max.length − (win.size − step.size))/step.size) + 1 (at least 1), per sample.
        long maxLength = covered.Max(s => (long)s.Position) + 1;
        long lastTile = Math.Max(1, IntegerMath.FloorDivide(maxLength - ((long)windowSize - step), step) + 1) - 1;

        foreach (var site in covered)
        {
            long position = site.Position;
            long first = -IntegerMath.FloorDivide((long)windowSize - 1 - position, step); // ceil((p − win + 1)/step)
            if (position >= 0)
                first = Math.Max(0, first);
            long last = Math.Min(IntegerMath.FloorDivide(position, step), lastTile);
            long methylated = MethylatedReads(site);
            for (long tile = first; tile <= last; tile++)
            {
                if (!tiles.TryGetValue(tile, out var counts))
                    tiles[tile] = counts = new TileCounts();
                counts.Methylated += methylated;
                counts.Unmethylated += site.Coverage - methylated;
                counts.Positions.Add(site.Position);
            }
        }

        foreach (var key in tiles.Where(t => t.Value.Covered < minCovered).Select(t => t.Key).ToList())
            tiles.Remove(key); // regionCounts: sum.dt[covered >= cov.bases]

        return tiles;
    }

    // One united window: the counts of the samples that cover it (control samples first).
    private sealed record TestedWindow(TileCounts[] Counts, int[] Samples);

    private static IEnumerable<DifferentiallyMethylatedRegion> FindDMRsIterator(
        List<MethylationSite>[] samples,
        int controlCount,
        double[][] covariates,
        int step,
        DmrOptions options)
    {
        // methRead (context, one record per position, the last wins) -> filterByCoverage (per sample) -> normalizeCoverage (across samples).
        var prepared = samples.Select(sample =>
        {
            var byPosition = new Dictionary<int, MethylationSite>();
            foreach (var s in sample)
                if (options.Context is not { } context || s.Type == context)
                    byPosition[s.Position] = s;
            return ApplyCoverageFilter(byPosition.Values.ToList(), options.MinCoverage, options.LowCoveragePercentile,
                options.HighCoverage, options.HighCoveragePercentile);
        }).ToList();
        prepared = ApplyCoverageNormalization(prepared, options.CoverageNormalization);

        var tiles = prepared.Select(sample =>
        {
            IReadOnlyCollection<MethylationSite> sites = sample;
            if (options.Destrand)
                sites = MergeStrands(sites);
            return TileSample(sites, options.WindowSize, step, options.MinCpGCount);
        }).ToArray();

        // unite(): a window needs min.per.group samples (default: all) of each group.
        int neededControl = options.MinSamplesPerGroup ?? controlCount;
        int neededTreatment = options.MinSamplesPerGroup ?? samples.Length - controlCount;
        var windows = new List<TestedWindow>();
        foreach (long key in tiles.SelectMany(t => t.Keys).Distinct().OrderBy(k => k))
        {
            var present = Enumerable.Range(0, samples.Length).Where(i => tiles[i].ContainsKey(key)).ToArray();
            int controls = present.Count(i => i < controlCount);
            if (controls >= neededControl && present.Length - controls >= neededTreatment)
                windows.Add(new TestedWindow(present.Select(i => tiles[i][key]).ToArray(), present));
        }

        if (windows.Count == 0)
            yield break;

        var (pValues, differences) = samples.Length == 2
            ? TestPairs(windows, options.PairTest)
            : TestReplicates(windows, controlCount, covariates, options);
        double[] qValues = AdjustDmrPValues(pValues, options.QValueMethod);

        for (int i = 0; i < windows.Count; i++)
        {
            double difference = differences[i];

            // getMethylDiff: qvalue < cutoff & |meth.diff| > difference ("hyper": > difference, "hypo": < −difference).
            bool passes = options.Direction switch
            {
                DmrDirection.Hyper => difference > options.MinDifference,
                DmrDirection.Hypo => difference < -options.MinDifference,
                _ => Math.Abs(difference) > options.MinDifference
            };
            if (!(qValues[i] < options.MaxQValue) || !passes)
                continue;

            var covered = new HashSet<int>(windows[i].Counts.SelectMany(c => c.Positions));

            yield return new DifferentiallyMethylatedRegion(
                Start: covered.Min(),
                End: covered.Max(),
                MeanDifference: difference,
                PValue: pValues[i],
                CpGCount: covered.Count,
                // hyper = treatment higher than control; hypo = lower (Akalin et al. 2012).
                Annotation: difference > 0 ? "Hypermethylated" : "Hypomethylated",
                QValue: qValues[i]);
        }
    }

    private static double[] AdjustDmrPValues(double[] pValues, DmrQValueMethod method) => method switch
    {
        DmrQValueMethod.Slim => StatisticsHelper.SlimQValues(pValues),
        DmrQValueMethod.StoreyQValue => StatisticsHelper.StoreyQValues(pValues),
        DmrQValueMethod.BenjaminiHochberg => StatisticsHelper.BenjaminiHochbergAdjust(pValues),
        DmrQValueMethod.Holm => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.Holm),
        DmrQValueMethod.Hochberg => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.Hochberg),
        DmrQValueMethod.Hommel => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.Hommel),
        DmrQValueMethod.Bonferroni => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.Bonferroni),
        DmrQValueMethod.BenjaminiYekutieli => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.BenjaminiYekutieli),
        _ => StatisticsHelper.AdjustPValues(pValues, PAdjustMethod.None)
    };

    // One sample per group: meth.diff = C2/(C2+T2) − C1/(C1+T1) of the pooled window counts.
    private static (double[] PValues, double[] Differences) TestPairs(List<TestedWindow> windows, DmrPairTest test)
    {
        var p = new double[windows.Count];
        var difference = new double[windows.Count];
        for (int i = 0; i < windows.Count; i++)
        {
            var t1 = windows[i].Counts[0];
            var t2 = windows[i].Counts[1];
            p[i] = test == DmrPairTest.MidP
                ? StatisticsHelper.FisherMidPValue(t1.Methylated, t1.Unmethylated, t2.Methylated, t2.Unmethylated)
                : StatisticsHelper.FisherExactTwoSidedPValue(t1.Methylated, t1.Unmethylated, t2.Methylated, t2.Unmethylated);
            difference[i] = t2.Fraction - t1.Fraction;
        }
        return (p, difference);
    }

    // methylKit logReg: binomial GLM per window, likelihood-ratio test of the group term with dispersion φ.
    private static (double[] PValues, double[] Differences) TestReplicates(
        List<TestedWindow> windows, int controlCount, double[][] covariates, DmrOptions options)
    {
        int covariateCount = covariates[0].Length;
        var p = new double[windows.Count];
        var difference = new double[windows.Count];
        var phi = new double[windows.Count];
        var deviance = new double[windows.Count];
        var testDf = new int[windows.Count];
        var residualDf = new int[windows.Count]; // n − number of coefficients (methylKit length(obj$coef))

        for (int w = 0; w < windows.Count; w++)
        {
            var window = windows[w];
            int n = window.Samples.Length;
            var full = new double[n, 2 + covariateCount];
            var reduced = new double[n, 1 + covariateCount];
            var proportions = new double[n];
            var trials = new double[n];
            for (int i = 0; i < n; i++)
            {
                int sample = window.Samples[i];
                full[i, 0] = reduced[i, 0] = 1;
                full[i, 1] = sample < controlCount ? 0 : 1;
                for (int c = 0; c < covariateCount; c++)
                    full[i, 2 + c] = reduced[i, 1 + c] = covariates[sample][c];
                proportions[i] = window.Counts[i].Fraction;
                trials[i] = window.Counts[i].Coverage;
            }

            var fit = StatisticsHelper.FitBinomialLogitIrls(full, proportions, trials);
            residualDf[w] = n - (2 + covariateCount);
            if (covariateCount > 0)
            {
                var without = StatisticsHelper.FitBinomialLogitIrls(reduced, proportions, trials);
                deviance[w] = without.Deviance - fit.Deviance;
                testDf[w] = without.ResidualDegreesOfFreedom - fit.ResidualDegreesOfFreedom;
            }
            else
            {
                deviance[w] = fit.NullDeviance - fit.Deviance;
                testDf[w] = fit.Rank - 1;
            }

            // Pearson X² / (n − parameters).
            double pearson = 0;
            for (int i = 0; i < n; i++)
            {
                double mu = fit.FittedValues[i], size = trials[i];
                double residual = (window.Counts[i].Methylated - size * mu) / Math.Sqrt(mu * (size - size * mu));
                pearson += residual * residual;
            }
            phi[w] = pearson / residualDf[w];

            difference[w] = GroupLevel(window, controlCount, fit.FittedValues, options.Effect, treatment: true)
                          - GroupLevel(window, controlCount, fit.FittedValues, options.Effect, treatment: false);
        }

        StatisticsHelper.VariancePrior prior = default;
        if (options.Overdispersion == DmrOverdispersion.ShrinkMN)
        {
            int used = Math.Min(windows.Count, ShrinkageSampleSize);
            prior = StatisticsHelper.EstimateVariancePrior(
                phi.Take(used).ToArray(), residualDf.Take(used).Select(d => (double)d).ToArray());
        }

        for (int w = 0; w < windows.Count; w++)
        {
            double dispersion = options.Overdispersion switch
            {
                DmrOverdispersion.MN => phi[w],
                DmrOverdispersion.ShrinkMN => ShrunkDispersion(phi[w], residualDf[w], prior),
                _ => 1.0
            };
            if (dispersion <= 1)
                dispersion = 1;

            double statistic = deviance[w] / dispersion;
            double value;
            if (double.IsNaN(statistic) || double.IsNaN(dispersion))
                value = 1; // methylKit: "Replacing NaN with 1."
            else if (options.DispersionTest == DmrDispersionTest.F && dispersion > 1)
                value = FUpperTail(statistic, testDf[w], residualDf[w]);
            else
                value = statistic <= 0 ? 1 : StatisticsHelper.RegularizedGammaQ(0.5, statistic / 2); // χ²(1)
            p[w] = double.IsNaN(value) ? 1 : value;
        }

        return (p, difference);
    }

    private static double ShrunkDispersion(double phi, int df, StatisticsHelper.VariancePrior prior)
    {
        if (double.IsPositiveInfinity(prior.DegreesOfFreedom))
            return prior.Variance;
        if (prior.DegreesOfFreedom == 0)
            return phi;
        double weighted = df == 0 ? 0 : df * phi;
        return (weighted + prior.DegreesOfFreedom * prior.Variance) / (df + prior.DegreesOfFreedom);
    }

    // R pf(f, df1, df2, lower.tail = FALSE) = I_{df2/(df2 + df1 f)}(df2/2, df1/2).
    private static double FUpperTail(double f, int df1, int df2)
    {
        if (df1 <= 0 || df2 <= 0)
            return double.NaN;
        if (f <= 0)
            return 1;
        return double.IsPositiveInfinity(f)
            ? 0
            : StatisticsHelper.RegularizedIncompleteBeta(df2 / (df2 + df1 * f), df2 / 2.0, df1 / 2.0);
    }

    // Group methylation level of methylKit effect = "wmean" / "mean" / "predicted".
    private static double GroupLevel(
        TestedWindow window, int controlCount, double[] fitted, DmrEffect effect, bool treatment)
    {
        var members = Enumerable.Range(0, window.Samples.Length)
            .Where(i => (window.Samples[i] >= controlCount) == treatment)
            .ToList();
        return effect switch
        {
            DmrEffect.Mean => members.Average(i => window.Counts[i].Fraction),
            DmrEffect.Predicted => members.Average(i => fitted[i]),
            _ => (double)members.Sum(i => window.Counts[i].Methylated) / members.Sum(i => window.Counts[i].Coverage)
        };
    }

    #endregion
}
