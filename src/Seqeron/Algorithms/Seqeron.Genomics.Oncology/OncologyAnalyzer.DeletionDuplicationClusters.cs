using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Simple deletions / duplications, rigma and pyrgo (gGnome del, dup), ONCO-SV-001

    // Sources: Hadi et al. (2020) Cell 183:197–210, methods text in bioRxiv 836296v2; github.com/mskilab-org/gGnome @dc85a56 (GPL-3),
    // functions del() and dup() with their defaults; github.com/mskilab-org/fishHook @c9c8587 (GPL-2), the regression that they call
    // (Imielinski et al. 2017). Nothing of them is copied, the rules are restated here.

    /// <summary>fishHook fits its model on at most this many windows.</summary>
    private const int MaxFittedWindows = 100_000;

    /// <summary>Settings of <see cref="ClassifyDeletions"/> and <see cref="ClassifyDuplications"/>; the defaults are those of gGnome.</summary>
    public sealed record JunctionClusterOptions
    {
        /// <summary>Windows with a false discovery rate below this are enriched.</summary>
        public double MaxFalseDiscoveryRate { get; init; } = 0.5;

        /// <summary>Window size; the windows are placed twice, the second time shifted by half a window. Also the distance that isolates a simple event.</summary>
        public int WindowBp { get; init; } = 1_000_000;

        /// <summary>A deletion joins segments of at most this copy number, in units of the ploidy (rounded up). Not used for duplications.</summary>
        public double MaxSegmentCopyRatio { get; init; } = 2;

        /// <summary>Highest junction copy number, in units of the ploidy (rounded up).</summary>
        public double MaxJunctionCopyRatio { get; init; } = 1;

        /// <summary>Junctions that must overlap at one base to seed a cluster.</summary>
        public int MinDepth { get; init; } = 2;

        /// <summary>Shortest junction considered for clusters.</summary>
        public long MinSpanBp { get; init; } = 10_000;

        /// <summary>Longest junction considered for clusters.</summary>
        public long MaxSpanBp { get; init; } = 10_000_000;

        /// <summary>
        /// Duplications up to this span do not count as "other" junctions of the deletion model, and the reverse.
        /// </summary>
        public long MaxIgnoredOtherSpanBp { get; init; } = 10_000;

        /// <summary>
        /// Chromosome lengths of the reference. Null: the end of the last segment. A chromosome reaches at least to its last segment and breakend.
        /// </summary>
        public IReadOnlyDictionary<string, long>? ChromosomeLengths { get; init; }

        /// <summary>Seed of the uniform numbers that make the discrete p-values continuous (fishHook always uses 42).</summary>
        public int Seed { get; init; } = 42;
    }

    /// <summary>A cluster of overlapping junctions of one kind: a rigma (deletions) or a pyrgo (duplications).</summary>
    /// <param name="Chromosome">Chromosome, without a "chr" prefix.</param>
    /// <param name="Start">First base.</param>
    /// <param name="End">Last base.</param>
    /// <param name="Junctions">Input indices, ascending.</param>
    /// <param name="Depth">Highest number of junctions over one base.</param>
    /// <param name="MinCopyNumber">Lowest copy number of a segment in the cluster; null without a segment.</param>
    /// <param name="MaxCopyNumber">Highest copy number of a segment in the cluster; null without a segment.</param>
    public sealed record JunctionCluster(
        string Chromosome, long Start, long End, IReadOnlyList<int> Junctions, int Depth, int? MinCopyNumber, int? MaxCopyNumber);

    /// <summary>A genome window that holds more junctions than the Poisson model expects.</summary>
    /// <param name="Chromosome">Chromosome, without a "chr" prefix.</param>
    /// <param name="Start">First base.</param>
    /// <param name="End">Last base; may lie behind the end of the chromosome.</param>
    /// <param name="Count">Junctions whose span overlaps the window.</param>
    /// <param name="ExpectedCount">Fitted mean.</param>
    /// <param name="PValue">Randomised p-value, two significant digits as in fishHook.</param>
    /// <param name="FalseDiscoveryRate">Benjamini–Hochberg value over all windows, two significant digits.</param>
    public readonly record struct EnrichedWindow(
        string Chromosome, long Start, long End, int Count, double ExpectedCount, double PValue, double FalseDiscoveryRate);

    /// <summary>Result of <see cref="ClassifyDeletions"/> and <see cref="ClassifyDuplications"/>.</summary>
    /// <param name="SimpleEvents">Input indices of the isolated low-copy deletions or duplications.</param>
    /// <param name="Clusters">Rigma or pyrgo, deepest first.</param>
    /// <param name="EnrichedWindows">Windows below the false discovery rate.</param>
    public sealed record JunctionClusterCalls(
        IReadOnlyList<int> SimpleEvents, IReadOnlyList<JunctionCluster> Clusters, IReadOnlyList<EnrichedWindow> EnrichedWindows);

    /// <summary>
    /// Finds simple deletions and <b>rigma</b> ("rifts", clusters of overlapping low-copy deletions) with the method of gGnome
    /// <c>del()</c> (Hadi et al. 2020). Clusters are overlapping deletions of 10 kb – 10 Mb, outside other rearrangements, in a region with
    /// a 1 Mb window that holds more deletions than expected: Poisson regression of the count on the density of the other junctions,
    /// false discovery rate &lt; 0.5. Simple deletions have no breakend in such a window (with two or more deletions) or
    /// within 1 Mb of another kind of junction.
    /// </summary>
    /// <remarks>
    /// The p-values are randomised (uniform between P(X &gt; n) and P(X ≥ n)), so borderline windows depend on
    /// <see cref="JunctionClusterOptions.Seed"/>; a fixed seed gives a reproducible result. With an allowed false discovery rate of 0.5 a
    /// call is a candidate, not a confirmed event.
    /// </remarks>
    /// <param name="segments">Integer copy-number segments of the genome, without overlaps.</param>
    /// <param name="rearrangements">All junctions of the tumour, each with <see cref="SomaticRearrangement.JunctionCopyNumber"/>.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <exception cref="ArgumentNullException">a list is null.</exception>
    /// <exception cref="ArgumentException">
    /// a segment or junction is invalid, segments overlap, or a junction has no finite copy number ≥ 0.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">an option is out of range.</exception>
    public static JunctionClusterCalls ClassifyDeletions(
        IReadOnlyList<TotalCopyNumberSegment> segments, IReadOnlyList<SomaticRearrangement> rearrangements, JunctionClusterOptions? options = null)
        => ClassifyJunctionClusters(segments, rearrangements, options, FragmentJoinType.DeletionLike);

    /// <summary>
    /// Finds simple tandem duplications and <b>pyrgo</b> ("towers", clusters of overlapping low-copy duplications) with the method of gGnome
    /// <c>dup()</c>. As <see cref="ClassifyDeletions"/>, with duplication-like junctions and without the limit on the segment copy number.
    /// </summary>
    /// <inheritdoc cref="ClassifyDeletions"/>
    public static JunctionClusterCalls ClassifyDuplications(
        IReadOnlyList<TotalCopyNumberSegment> segments, IReadOnlyList<SomaticRearrangement> rearrangements, JunctionClusterOptions? options = null)
        => ClassifyJunctionClusters(segments, rearrangements, options, FragmentJoinType.DuplicationLike);

    private static JunctionClusterCalls ClassifyJunctionClusters(
        IReadOnlyList<TotalCopyNumberSegment> segments,
        IReadOnlyList<SomaticRearrangement> rearrangements,
        JunctionClusterOptions? options,
        FragmentJoinType kind)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new JunctionClusterOptions();
        ValidateJunctionClusterOptions(options);
        var junctions = NormalizeCopyNumberedRearrangements(rearrangements);
        var profile = GroupCopyNumberSegments(segments);
        if (segments.Count == 0)
        {
            return new JunctionClusterCalls(Array.Empty<int>(), Array.Empty<JunctionCluster>(), Array.Empty<EnrichedWindow>());
        }

        double ploidy = Math.Ceiling(WidthWeightedPloidy(segments));
        var lowCopy = junctions.Where(IsLowCopyOfKind).ToArray();
        var others = junctions.Where(j => !j.IsIntrachromosomal || JoinType(j) != kind
            && (JoinType(j) is FragmentJoinType.HeadToHeadInversion or FragmentJoinType.TailToTailInversion || SpanOf(j) > options.MaxIgnoredOtherSpanBp)).ToArray();
        var clusterable = lowCopy
            .Where(j => SpanOf(j) >= options.MinSpanBp && SpanOf(j) <= options.MaxSpanBp
                        && !others.Any(o => ShadowOverlaps(o, j.Sv.Chromosome1, j.Sv.Position1, j.Sv.Position2)))
            .ToArray();

        var enriched = FindEnrichedWindows(clusterable, others, ChromosomeExtents(junctions, profile, options), options);
        var clusters = SeedJunctionClusters(clusterable, profile, options)
            .Where(c => enriched.Any(w => SameChromosome(w.Chromosome, c.Chromosome) && w.Start <= c.End && c.Start <= w.End))
            .OrderByDescending(c => c.Depth).ToList();
        var crowded = enriched.Where(w => w.Count > 1).ToArray();
        var simple = lowCopy.Where(j => !Breakends(j).Any(IsNearOthersOrCrowded)).Select(j => j.Index).ToList();
        return new JunctionClusterCalls(simple, clusters, enriched);

        bool IsLowCopyOfKind(IndexedRearrangement junction)
            => junction.IsIntrachromosomal && JoinType(junction) == kind
               && junction.Sv.JunctionCopyNumber <= options.MaxJunctionCopyRatio * ploidy
               && (kind != FragmentJoinType.DeletionLike || Breakends(junction).All(b =>
                   SegmentIndexAt(profile, b.Chromosome, b.Position, b.Strand) is { } index
                   && profile[b.Chromosome][index].TotalCopyNumber <= options.MaxSegmentCopyRatio * ploidy));

        bool IsNearOthersOrCrowded(Breakend end)
            => crowded.Any(w => SameChromosome(w.Chromosome, end.Chromosome) && w.Start <= end.Position && end.Position <= w.End)
               || others.Any(o => ShadowOverlaps(o, end.Chromosome, end.Position - options.WindowBp, end.Position + options.WindowBp));
    }

    private static void ValidateJunctionClusterOptions(JunctionClusterOptions options)
    {
        if (!(options.MaxFalseDiscoveryRate >= 0) || !(options.MaxSegmentCopyRatio >= 0) || !(options.MaxJunctionCopyRatio >= 0)
            || options.WindowBp < 2 || options.MinDepth < 1 || options.MinSpanBp < 0 || options.MaxSpanBp < options.MinSpanBp || options.MaxIgnoredOtherSpanBp < 0
            || options.ChromosomeLengths?.Values.Any(length => length <= 0) == true)
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), "Ratios, rates and spans must be ≥ 0, MinDepth ≥ 1, WindowBp ≥ 2, MaxSpanBp ≥ MinSpanBp and lengths positive.");
        }
    }

    /// <summary>Chromosome lengths in genome order.</summary>
    private static List<(string Chromosome, long Length)> ChromosomeExtents(
        IndexedRearrangement[] junctions, Dictionary<string, TotalCopyNumberSegment[]> profile, JunctionClusterOptions options)
        => (options.ChromosomeLengths ?? new Dictionary<string, long>()).Select(c => (Name: NormalizeChromosomeName(c.Key), Length: c.Value))
            .Concat(profile.Select(p => (Name: p.Key, Length: p.Value[^1].End)))
            .Concat(junctions.SelectMany(Breakends).Select(b => (Name: b.Chromosome, Length: b.Position)))
            .GroupBy(c => c.Name, StringComparer.OrdinalIgnoreCase)
            .Select(g => (Chromosome: g.Key, Length: g.Max(c => c.Length)))
            .OrderBy(c => ChromosomeSortKey(c.Chromosome)).ThenBy(c => c.Chromosome, StringComparer.OrdinalIgnoreCase).ToList();

    /// <summary>Junctions within one window of a base covered <see cref="JunctionClusterOptions.MinDepth"/> times, merged when their windows touch.</summary>
    private static IEnumerable<JunctionCluster> SeedJunctionClusters(
        IndexedRearrangement[] junctions, Dictionary<string, TotalCopyNumberSegment[]> profile, JunctionClusterOptions options)
    {
        foreach (var chromosome in junctions.GroupBy(j => j.Sv.Chromosome1, StringComparer.OrdinalIgnoreCase)
                     .OrderBy(g => ChromosomeSortKey(g.Key)).ThenBy(g => g.Key, StringComparer.OrdinalIgnoreCase))
        {
            var seeds = CoverageRuns(chromosome.Select(j => (j.Sv.Position1, j.Sv.Position2))).Where(r => r.Depth >= options.MinDepth).ToArray();
            var spans = new List<(long Start, long End)>();
            foreach (var sv in chromosome.Select(j => j.Sv)
                         .Where(s => seeds.Any(r => s.Position1 - options.WindowBp <= r.End && r.Start <= s.Position2 + options.WindowBp))
                         .OrderBy(s => s.Position1))
            {
                if (spans.Count > 0 && sv.Position1 - spans[^1].End <= (2L * options.WindowBp) + 1)
                {
                    spans[^1] = (spans[^1].Start, Math.Max(spans[^1].End, sv.Position2));
                }
                else
                {
                    spans.Add((sv.Position1, sv.Position2));
                }
            }

            foreach (var (start, end) in spans)
            {
                var copies = profile.TryGetValue(chromosome.Key, out var ordered)
                    ? ordered.Where(s => s.Start <= end && start <= s.End).Select(s => (int?)s.TotalCopyNumber).ToArray()
                    : Array.Empty<int?>();
                yield return new JunctionCluster(
                    chromosome.Key, start, end,
                    chromosome.Where(j => j.Sv.Position1 <= end && start <= j.Sv.Position2).Select(j => j.Index).ToArray(),
                    seeds.Where(r => r.Start <= end && start <= r.End).Max(r => r.Depth), copies.Min(), copies.Max());
            }
        }
    }

    /// <summary>Runs of constant depth &gt; 0 of a set of closed intervals, in order.</summary>
    private static List<(long Start, long End, int Depth)> CoverageRuns(IEnumerable<(long Start, long End)> intervals)
    {
        var steps = new SortedDictionary<long, int>();
        foreach (var (start, end) in intervals)
        {
            steps[start] = steps.GetValueOrDefault(start) + 1;
            steps[end + 1] = steps.GetValueOrDefault(end + 1) - 1;
        }

        var runs = new List<(long Start, long End, int Depth)>();
        int depth = 0;
        long previous = 0;
        foreach (var (position, change) in steps)
        {
            if (depth > 0)
            {
                runs.Add((previous, position - 1, depth));
            }

            depth += change;
            previous = position;
        }

        return runs;
    }

    /// <summary>
    /// The fishHook model: Poisson regression of the junctions per window on the mean of ln(1 + depth of the other junctions), with the
    /// window width as exposure; randomised upper-tail p-values; Benjamini–Hochberg.
    /// </summary>
    private static List<EnrichedWindow> FindEnrichedWindows(
        IndexedRearrangement[] junctions, IndexedRearrangement[] others, List<(string Chromosome, long Length)> genome, JunctionClusterOptions options)
    {
        // The order decides which window gets which random number: as in the program, chromosomes with other junctions by name, then the rest.
        var withOthers = others.SelectMany(Breakends).Select(b => b.Chromosome).ToHashSet(StringComparer.OrdinalIgnoreCase);
        var ordered = genome.Where(c => withOthers.Contains(c.Chromosome)).OrderBy(c => c.Chromosome, StringComparer.OrdinalIgnoreCase)
            .Concat(genome.Where(c => !withOthers.Contains(c.Chromosome))).ToList();
        var windows = CountJunctionsPerWindow(junctions, others, ordered, options.WindowBp);
        if (windows.Select(w => w.Count).Distinct().Count() < 2)
        {
            return new List<EnrichedWindow>();
        }

        var random = new RDefaultRandom(options.Seed);
        var fitted = windows.Where(w => !double.IsNaN(w.Covariate)).ToArray();
        if (windows.Count >= MaxFittedWindows)
        {
            fitted = random.SampleWithoutReplacement(fitted.Length, Math.Min(fitted.Length, MaxFittedWindows)).Select(i => fitted[i]).ToArray();
        }

        var design = new double[fitted.Length, 2];
        for (int i = 0; i < fitted.Length; i++)
        {
            design[i, 0] = 1;
            design[i, 1] = fitted[i].Covariate;
        }

        double[] beta = StatisticsHelper.FitPoissonLogIrls(
            design, fitted.Select(w => (double)w.Count).ToArray(), fitted.Select(w => Math.Log(w.Width)).ToArray()).Coefficients;

        // A constant covariate leaves the model; then every window has an expected count.
        var expected = windows.Select(w => Math.Exp(beta[0] + Math.Log(w.Width) + (double.IsNaN(beta[1]) ? 0 : beta[1] * w.Covariate))).ToArray();
        var pValues = windows.Select((w, i) => StatisticsHelper.RSignif(RandomizedPoissonUpperTail(w.Count, expected[i], random), 2)).ToArray();
        double[] rates = StatisticsHelper.BenjaminiHochbergAdjust(pValues);
        return windows.Select((w, i) => new EnrichedWindow(
                w.Chromosome, w.Start, w.End, w.Count, expected[i], pValues[i], StatisticsHelper.RSignif(rates[i], 2)))
            .Where(w => w.FalseDiscoveryRate < options.MaxFalseDiscoveryRate).ToList();
    }

    private readonly record struct JunctionWindow(string Chromosome, long Start, long End, int Count, double Covariate)
    {
        public double Width => End - Start + 1;
    }

    /// <summary>All windows from base 1, then all windows shifted by half a window. The covariate is NaN behind the end of the chromosome.</summary>
    private static List<JunctionWindow> CountJunctionsPerWindow(
        IndexedRearrangement[] junctions, IndexedRearrangement[] others, List<(string Chromosome, long Length)> genome, int windowBp)
    {
        var windows = new List<JunctionWindow>();
        foreach (long shift in new[] { 0L, windowBp / 2 })
        {
            foreach (var (chromosome, length) in genome)
            {
                var spans = junctions.Where(j => SameChromosome(j.Sv.Chromosome1, chromosome)).Select(j => j.Sv).ToArray();
                var background = CoverageRuns(others.SelectMany(j => j.IsIntrachromosomal
                        ? new[] { (j.Sv.Chromosome1, j.Sv.Position1, j.Sv.Position2) }
                        : Breakends(j).Select(b => (b.Chromosome, b.Position, b.Position)))
                    .Where(s => SameChromosome(s.Item1, chromosome)).Select(s => (s.Item2, s.Item3)));
                for (long origin = 1; origin <= length; origin += windowBp)
                {
                    long start = origin + shift;
                    long end = Math.Min(origin + windowBp - 1, length) + shift;
                    double covered = background.Sum(r => Math.Max(0, Math.Min(r.End, end) - Math.Max(r.Start, start) + 1) * Math.Log(r.Depth + 1));
                    windows.Add(new JunctionWindow(
                        chromosome, start, end, spans.Count(s => s.Position1 <= end && start <= s.Position2),
                        start > length ? double.NaN : covered / (Math.Min(end, length) - start + 1)));
                }
            }
        }

        return windows;
    }

    /// <summary>Uniform between P(X &gt; count) and P(X ≥ count), as R <c>runif</c>: no number is drawn when both are equal; 1 without a mean.</summary>
    private static double RandomizedPoissonUpperTail(int count, double mean, RDefaultRandom random)
    {
        if (double.IsNaN(mean))
        {
            return 1;
        }

        double atLeast = count == 0 ? 1 : StatisticsHelper.RegularizedGammaP(count, mean);
        double more = StatisticsHelper.RegularizedGammaP(count + 1, mean);
        return atLeast == more ? more : more + ((atLeast - more) * random.NextUniform());
    }

    #endregion
}
