using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// The segmentation utilities of ChromHMM v1.28 (Ernst &amp; Kellis 2012; 2017 Nat Protoc 12:2478): <c>OverlapEnrichment</c>,
/// <c>NeighborhoodEnrichment</c>, <c>CompareModels</c> and <c>MakeBrowserFiles</c> (EPIGEN-CHROM-001). Coordinate and counting
/// rules follow the reference implementation and are checked numerically against <c>ChromHMM.jar</c> v1.28.
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region ChromHMM enrichment, model comparison and browser files

    /// <summary>One row of a ChromHMM segmentation: a half-open genomic interval and its 0-based state.</summary>
    public readonly record struct ChromosomeStateSegment(string Chromosome, int Start, int End, int StateIndex);

    /// <summary>One interval of an external annotation (BED coordinates by default), with an optional non-negative weight.</summary>
    public readonly record struct AnnotationInterval(string Chromosome, int Start, int End, double? Signal = null);

    /// <summary>A named external annotation for <see cref="OverlapEnrichment"/> (one file of ChromHMM's coordinate directory).</summary>
    public sealed record AnnotationSet(string Name, IReadOnlyList<AnnotationInterval> Intervals);

    /// <summary>An anchor position for <see cref="NeighborhoodEnrichment"/>, with strand (+/-) and optional weight.</summary>
    public readonly record struct AnchorPosition(string Chromosome, int Position, char Strand = '+', double? Signal = null);

    /// <summary>Options of <see cref="OverlapEnrichment"/> (ChromHMM defaults).</summary>
    public sealed record ChromHmmOverlapOptions
    {
        /// <summary><c>-b</c>: bin size of the segmentation.</summary>
        public int BinSize { get; init; } = 200;

        /// <summary><c>-s</c>: subtracted from the start coordinates to make them 0-based inclusive.</summary>
        public int StartOffset { get; init; }

        /// <summary><c>-e</c>: subtracted from the end coordinates to make them 0-based inclusive (1 for BED).</summary>
        public int EndOffset { get; init; } = 1;

        /// <summary><c>-center</c>: only the centre of each interval counts.</summary>
        public bool Center { get; init; }

        /// <summary><c>-multicount</c>: count overlapping intervals of an annotation separately (default: their union).</summary>
        public bool MultiCount { get; init; }

        /// <summary><c>-signal</c>: weight by <see cref="AnnotationInterval.Signal"/> (implies <see cref="MultiCount"/>).</summary>
        public bool UseSignal { get; init; }

        /// <summary>Base resolution (ChromHMM default); false is <c>-binres</c>.</summary>
        public bool BaseResolution { get; init; } = true;
    }

    /// <summary>Result of <see cref="OverlapEnrichment"/>; rows are the states present in the segmentation.</summary>
    /// <param name="StateIndices">0-based state of every row.</param>
    /// <param name="Categories">Annotation names (columns).</param>
    /// <param name="GenomePercent">Percentage of segmented bins in each state.</param>
    /// <param name="FoldEnrichment">[row][category]: (fraction of the annotation in the state) / (fraction of the genome in the state).</param>
    /// <param name="CategoryGenomePercent">The "Base" row: the percentage of the segmentation covered by each annotation.</param>
    /// <param name="NegativeLog10PValue">
    /// With <see cref="ChromHmmOverlapOptions.Center"/> only: −log10 of the hypergeometric (binomial with MultiCount/UseSignal)
    /// upper tail, capped at 300, as ChromHMM's <c>_log10pvals.txt</c>; otherwise null.
    /// </param>
    public sealed record ChromHmmOverlapEnrichment(
        IReadOnlyList<int> StateIndices,
        IReadOnlyList<string> Categories,
        IReadOnlyList<double> GenomePercent,
        double[][] FoldEnrichment,
        IReadOnlyList<double> CategoryGenomePercent,
        double[][]? NegativeLog10PValue);

    /// <summary>Result of <see cref="NeighborhoodEnrichment"/>.</summary>
    /// <param name="StateIndices">0-based state of every row.</param>
    /// <param name="Offsets">Position relative to the anchor (bp) of every column.</param>
    /// <param name="FoldEnrichment">[row][column]; NaN in a column where no anchor falls on a segmented bin.</param>
    public sealed record ChromHmmNeighborhoodEnrichment(
        IReadOnlyList<int> StateIndices, IReadOnlyList<int> Offsets, double[][] FoldEnrichment);

    private sealed class StateTrack
    {
        public required Dictionary<string, int[]> Labels { get; init; }
        public required double[] Tally { get; init; }
        public double Total { get; init; }
        public required int[] States { get; init; }

        /// <summary>Per chromosome the state of every bin (−1 = not segmented); the first occurrence of a bin wins.</summary>
        public static StateTrack Build(IReadOnlyList<ChromosomeStateSegment> segments, int binSize, bool requireAlignedStart)
        {
            ArgumentNullException.ThrowIfNull(segments);
            ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);
            if (segments.Count == 0)
                throw new ArgumentException("The segmentation is empty.", nameof(segments));

            var last = new Dictionary<string, int>(StringComparer.Ordinal);
            int states = 0;
            foreach (var s in segments)
            {
                if (s.Chromosome == null || s.Start < 0 || s.End <= s.Start || s.StateIndex < 0)
                    throw new ArgumentException($"Invalid segment {s}.", nameof(segments));
                if (requireAlignedStart && s.Start % binSize != 0)
                    throw new ArgumentException(
                        $"Segment start {s.Start} is not a multiple of the bin size {binSize} (use bin size 1 for lifted-over segmentations).",
                        nameof(segments));
                int end = (s.End - 1) / binSize;
                if (!last.TryGetValue(s.Chromosome, out int max) || max < end) last[s.Chromosome] = end;
                states = Math.Max(states, s.StateIndex + 1);
            }

            var labels = last.ToDictionary(kv => kv.Key, kv => Enumerable.Repeat(-1, kv.Value + 1).ToArray(), StringComparer.Ordinal);
            var tally = new double[states];
            foreach (var s in segments)
            {
                int[] l = labels[s.Chromosome];
                for (int bin = s.Start / binSize; bin <= (s.End - 1) / binSize; bin++)
                {
                    if (l[bin] >= 0) continue;
                    l[bin] = s.StateIndex;
                    tally[s.StateIndex]++;
                }
            }

            return new StateTrack
            {
                Labels = labels, Tally = tally, Total = tally.Sum(),
                States = Enumerable.Range(0, states).Where(i => tally[i] > 0).ToArray()
            };
        }
    }

    /// <summary>
    /// Fold enrichment of every chromatin state for external annotations (ChromHMM <c>OverlapEnrichment</c> on a hard segmentation).
    /// </summary>
    /// <remarks>
    /// Without MultiCount/UseSignal the intervals of an annotation are merged when they overlap and counted at base resolution.
    /// With MultiCount (not signal) every interval is counted; ChromHMM then weighs a bin by 1/binSize, which leaves the fold
    /// enrichments unchanged but scales the "Base" row accordingly (reproduced).
    /// </remarks>
    /// <exception cref="ArgumentException">An annotation does not overlap the segmentation at all, or an input is invalid.</exception>
    public static ChromHmmOverlapEnrichment OverlapEnrichment(
        IReadOnlyList<ChromosomeStateSegment> segments,
        IReadOnlyList<AnnotationSet> annotations,
        ChromHmmOverlapOptions? options = null)
    {
        options ??= new ChromHmmOverlapOptions();
        ArgumentNullException.ThrowIfNull(annotations);
        if (annotations.Count == 0)
            throw new ArgumentException("At least one annotation is required.", nameof(annotations));
        int bin = options.BinSize;
        StateTrack track = StateTrack.Build(segments, bin, requireAlignedStart: true);
        bool unique = !options.MultiCount && !options.UseSignal;

        var tallies = new double[annotations.Count][];
        var sums = new double[annotations.Count];
        for (int f = 0; f < annotations.Count; f++)
        {
            AnnotationSet set = annotations[f] ?? throw new ArgumentException("An annotation is null.", nameof(annotations));
            double[] tally = tallies[f] = new double[track.Tally.Length];
            if (unique)
                CountUnion(set, track, tally, options);
            else
                CountEvery(set, track, tally, options);

            sums[f] = tally.Sum();
            if (sums[f] < 1e-8)
                throw new ArgumentException(
                    $"No interval of '{set.Name}' is assigned to a state; check the chromosome names.", nameof(annotations));
        }

        int rows = track.States.Length;
        var fold = new double[rows][];
        var percent = new double[rows];
        double[][]? logP = options.Center ? new double[rows][] : null;
        for (int r = 0; r < rows; r++)
        {
            int s = track.States[r];
            double fraction = track.Tally[s] / track.Total;
            percent[r] = 100 * fraction;
            fold[r] = new double[annotations.Count];
            if (logP != null) logP[r] = new double[annotations.Count];
            for (int f = 0; f < annotations.Count; f++)
            {
                fold[r][f] = tallies[f][s] / sums[f] / fraction;
                if (logP == null) continue;
                long observed = JavaRound(tallies[f][s] * bin - 1) + 1;   // P(X >= observed)
                long drawn = JavaRound(sums[f] * bin);
                double value = unique
                    ? -Math.Log10(StatisticsHelper.HypergeometricUpperTail(Math.Max(0, observed),
                        JavaRound(track.Total * bin), JavaRound(track.Tally[s] * bin), drawn))
                    : -StatisticsHelper.LogBinomialUpperTail(observed, drawn, Math.Log(fraction)) / Math.Log(10);
                logP[r][f] = Math.Clamp(value, 0, 300);
            }
        }

        return new ChromHmmOverlapEnrichment(
            track.States, annotations.Select(a => a.Name).ToArray(), percent, fold,
            sums.Select(x => 100 * (x / track.Total)).ToArray(), logP);

        static long JavaRound(double x) => (long)Math.Floor(x + 0.5);
    }

    private static void CountUnion(AnnotationSet set, StateTrack track, double[] tally, ChromHmmOverlapOptions options)
    {
        int bin = options.BinSize;
        var byChromosome = new Dictionary<string, List<(int Start, int End)>>(StringComparer.Ordinal);
        foreach (var i in set.Intervals)
        {
            if (!track.Labels.ContainsKey(i.Chromosome)) continue;
            int start = i.Start - options.StartOffset, end = i.End - options.EndOffset;
            if (options.Center) start = end = (start + end) / 2;
            if (!byChromosome.TryGetValue(i.Chromosome, out var list))
                byChromosome[i.Chromosome] = list = [];
            list.Add((start, end));
        }

        foreach (var (chromosome, list) in byChromosome)
        {
            int[] labels = track.Labels[chromosome];
            list.Sort();
            (int start, int end) = list[0];
            for (int i = 1; i <= list.Count; i++)
            {
                if (i < list.Count && list[i].Start <= end)
                {
                    end = Math.Max(end, list[i].End);
                    continue;
                }

                Add(labels, start, end);
                if (i < list.Count) (start, end) = list[i];
            }
        }

        void Add(int[] labels, int start, int end)
        {
            int first = Math.Max(0, start / bin), last = Math.Min(labels.Length - 1, end / bin);
            for (int b = first; b <= last; b++)
                if (labels[b] >= 0) tally[labels[b]]++;
            if (!options.BaseResolution) return;
            double before = (start - first * bin) / (double)bin;
            double after = ((last + 1) * bin - end - 1) / (double)bin;
            if (first < labels.Length && labels[first] >= 0 && before > 0) tally[labels[first]] -= before;
            if (last >= 0 && labels[last] >= 0 && after > 0) tally[labels[last]] -= after;
        }
    }

    private static void CountEvery(AnnotationSet set, StateTrack track, double[] tally, ChromHmmOverlapOptions options)
    {
        int bin = options.BinSize;
        foreach (var i in set.Intervals)
        {
            int start = i.Start - options.StartOffset, end = i.End - options.EndOffset;
            double amount = options.UseSignal && i.Signal is { } signal ? signal : 1.0 / bin;
            if (amount < 0)
                throw new ArgumentException($"Negative weight in annotation '{set.Name}'.", nameof(set));
            if (!track.Labels.TryGetValue(i.Chromosome, out int[]? labels)) continue;

            if (options.Center)
            {
                int center = (start + end) / (2 * bin);
                if (center >= 0 && center < labels.Length && labels[center] >= 0) tally[labels[center]] += amount;
                continue;
            }

            int first = Math.Max(0, start / bin), last = Math.Min(labels.Length - 1, end / bin);
            for (int b = first; b <= last; b++)
                if (labels[b] >= 0) tally[labels[b]] += amount;
            if (!options.BaseResolution) continue;
            double before = (start - first * bin) / (double)bin;
            double after = ((last + 1) * bin - end - 1) / (double)bin;
            if (first < labels.Length && labels[first] >= 0 && before > 0) tally[labels[first]] -= amount * before;
            if (last >= 0 && labels[last] >= 0 && after > 0) tally[labels[last]] -= amount * after;
        }
    }

    /// <summary>
    /// Fold enrichment of every state at fixed positions around anchor points such as transcription start sites (ChromHMM
    /// <c>NeighborhoodEnrichment</c>). Columns run from −left·spacing to +right·spacing in the orientation of the anchor strand.
    /// </summary>
    /// <param name="segments">The segmentation.</param>
    /// <param name="anchors">Anchor positions (0-based after subtracting <paramref name="anchorOffset"/>).</param>
    /// <param name="binSize"><c>-b</c>.</param>
    /// <param name="left"><c>-l</c>: number of positions upstream.</param>
    /// <param name="right"><c>-r</c>: number of positions downstream.</param>
    /// <param name="spacing"><c>-s</c> (default: the bin size).</param>
    /// <param name="useStrand">Orient by strand (false is <c>-nostrand</c>).</param>
    /// <param name="useSignal"><c>-signal</c>: weight by <see cref="AnchorPosition.Signal"/>.</param>
    /// <param name="anchorOffset"><c>-o</c>: subtracted from every anchor position.</param>
    /// <remarks>
    /// As in ChromHMM the bin of a position is its integer quotient by the bin size, so positions in (−binSize, 0) fall in the first bin.
    /// </remarks>
    public static ChromHmmNeighborhoodEnrichment NeighborhoodEnrichment(
        IReadOnlyList<ChromosomeStateSegment> segments,
        IReadOnlyList<AnchorPosition> anchors,
        int binSize = 200, int left = 10, int right = 10, int? spacing = null,
        bool useStrand = true, bool useSignal = false, int anchorOffset = 0)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        ArgumentOutOfRangeException.ThrowIfNegative(left);
        ArgumentOutOfRangeException.ThrowIfNegative(right);
        StateTrack track = StateTrack.Build(segments, binSize, requireAlignedStart: false);
        int step = spacing ?? binSize;
        if (step < 1)
            throw new ArgumentOutOfRangeException(nameof(spacing), spacing, "The spacing must be positive.");

        int columns = 1 + left + right;
        var tally = new double[columns][];
        for (int c = 0; c < columns; c++) tally[c] = new double[track.Tally.Length];
        bool matched = false;
        foreach (var a in anchors)
        {
            if (useStrand && a.Strand is not ('+' or '-'))
                throw new ArgumentException($"'{a.Strand}' is not a strand; use '+' or '-'.", nameof(anchors));
            if (!track.Labels.TryGetValue(a.Chromosome, out int[]? labels)) continue;
            matched = true;
            int anchor = a.Position - anchorOffset;
            double amount = useSignal && a.Signal is { } signal ? signal : 1;
            bool forward = !useStrand || a.Strand == '+';
            for (int c = 0; c < columns; c++)
            {
                int offset = forward ? c - left : right - c;
                int position = (anchor + step * offset) / binSize;
                if (position >= 0 && position < labels.Length && labels[position] >= 0)
                    tally[c][labels[position]] += amount;
            }
        }

        if (!matched)
            throw new ArgumentException("No anchor chromosome matches the segmentation.", nameof(anchors));

        var sums = tally.Select(t => t.Sum()).ToArray();
        var fold = track.States
            .Select(s => Enumerable.Range(0, columns).Select(c => tally[c][s] / sums[c] / (track.Tally[s] / track.Total)).ToArray())
            .ToArray();
        return new ChromHmmNeighborhoodEnrichment(
            track.States, Enumerable.Range(-left, columns).Select(o => o * step).ToArray(), fold);
    }

    /// <summary>
    /// ChromHMM <c>CompareModels</c>: for every state of the reference model, the largest Pearson correlation of its emission
    /// vector with the emission vector of any state of each compared model (marks matched by name).
    /// </summary>
    /// <returns><c>result[referenceState][model]</c>, models in the given order (ChromHMM's columns are sorted by state count).</returns>
    public static double[][] CompareModels(ChromHmmModel reference, IReadOnlyList<ChromHmmModel> models)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(models);
        int marks = reference.MarkNames.Count;
        var column = reference.MarkNames.Select((m, i) => (m, i)).ToDictionary(x => x.m, x => x.i, StringComparer.Ordinal);
        var result = new double[reference.StateCount][];
        for (int s = 0; s < result.Length; s++) result[s] = new double[models.Count];

        for (int f = 0; f < models.Count; f++)
        {
            ChromHmmModel other = models[f] ?? throw new ArgumentException("A model is null.", nameof(models));
            if (other.MarkNames.Count != marks || other.MarkNames.Distinct().Count() != marks
                || other.MarkNames.Any(m => !column.ContainsKey(m)))
                throw new ArgumentException("Every model must have the marks of the reference model.", nameof(models));
            var rows = new double[other.StateCount][];
            for (int s = 0; s < rows.Length; s++)
            {
                rows[s] = new double[marks];
                for (int m = 0; m < marks; m++) rows[s][column[other.MarkNames[m]]] = other.GetEmissionProbability(s, m);
            }

            for (int r = 0; r < result.Length; r++)
            {
                double[] x = Enumerable.Range(0, marks).Select(m => reference.GetEmissionProbability(r, m)).ToArray();
                double best = -1;
                foreach (double[] y in rows) best = Math.Max(best, ChromHmmCorrelation(x, y));
                result[r][f] = best;
            }
        }

        return result;
    }

    /// <summary>The Roadmap colours of the 15-state core-marks model (colormap_15_coreMarks.tab), "r,g,b" per state.</summary>
    public static IReadOnlyList<string> Roadmap15StateColors { get; } = Array.AsReadOnly(new[]
    {
        "255,0,0", "255,69,0", "50,205,50", "0,128,0", "0,100,0", "194,225,5", "255,255,0", "102,205,170", "138,145,208",
        "205,92,92", "233,150,122", "189,183,107", "128,128,128", "192,192,192", "255,255,255"
    });

    /// <summary>The Roadmap colours of the 18-state core+K27ac model (colormap_18_core_K27ac.tab), "r,g,b" per state.</summary>
    public static IReadOnlyList<string> Roadmap18StateColors { get; } = Array.AsReadOnly(new[]
    {
        "255,0,0", "255,69,0", "255,69,0", "255,69,0", "0,128,0", "0,100,0", "194,225,5", "194,225,5", "255,195,77",
        "255,195,77", "255,255,0", "102,205,170", "138,145,208", "205,92,92", "189,183,107", "128,128,128", "192,192,192",
        "255,255,255"
    });

    /// <summary>
    /// The colours ChromHMM <c>MakeBrowserFiles</c> assigns without a colour file: the most mutually distant web colours,
    /// chained by similarity from blue.
    /// </summary>
    public static IReadOnlyList<string> DefaultChromHmmStateColors(int states)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(states, 1);
        int[] levels = [0, 51, 102, 153, 204, 255];
        var candidates = new (int R, int G, int B)[216];
        for (int i = 0; i < 216; i++) candidates[i] = (levels[i / 36], levels[i / 6 % 6], levels[i % 6]);
        var taken = new bool[216];
        taken[0] = taken[215] = true;
        var random = new JavaRandom(132);
        var spaced = new (int R, int G, int B)[states];
        spaced[0] = candidates[5];
        for (int n = 1; n < states; n++)
        {
            int best = -1, bestIndex = -1;
            for (int c = 1; c < 215; c++)
            {
                if (taken[c]) continue;
                int min = int.MaxValue;
                for (int e = 0; e < n; e++) min = Math.Min(min, Distance(candidates[c], spaced[e]));
                if (min > best) (best, bestIndex) = (min, c);
            }

            if (bestIndex == -1) bestIndex = random.NextInt(216);
            spaced[n] = candidates[bestIndex];
            taken[bestIndex] = true;
        }

        var ordered = new (int R, int G, int B)[states];
        var used = new bool[states];
        ordered[0] = spaced[0];
        for (int pos = 1; pos < states; pos++)
        {
            int best = int.MaxValue, bestIndex = -1;
            for (int c = 1; c < states; c++)
            {
                if (used[c]) continue;
                int d = Distance(spaced[c], ordered[pos - 1]);
                if (d < best) (best, bestIndex) = (d, c);
            }

            used[bestIndex] = true;
            ordered[pos] = spaced[bestIndex];
        }

        return ordered.Select(c => string.Create(CultureInfo.InvariantCulture, $"{c.R},{c.G},{c.B}")).ToArray();

        static int Distance((int R, int G, int B) a, (int R, int G, int B) b)
            => Math.Abs(a.R - b.R) + Math.Abs(a.G - b.G) + Math.Abs(a.B - b.B);
    }

    /// <summary>
    /// ChromHMM <c>MakeBrowserFiles</c>, dense view: a UCSC BED9 track (<c>itemRgb</c>) with one row per segment.
    /// </summary>
    /// <param name="segments">The segmentation.</param>
    /// <param name="trackName">Segmentation name shown in the browser.</param>
    /// <param name="stateColors">"r,g,b" per state index (<c>-c</c>); default <see cref="DefaultChromHmmStateColors"/>.</param>
    /// <param name="stateLabels">Optional label per state index, appended as <c>number_label</c> (<c>-m</c>).</param>
    /// <param name="ordering">State ordering named in the track description.</param>
    /// <param name="includeHeader">False is <c>-nobrowserheader</c>.</param>
    public static string ToBrowserDenseBed(
        IReadOnlyList<ChromosomeStateSegment> segments, string trackName,
        IReadOnlyList<string>? stateColors = null, IReadOnlyList<string>? stateLabels = null,
        ChromHmmStateOrdering ordering = ChromHmmStateOrdering.Emission, bool includeHeader = true)
    {
        stateColors = CheckBrowserInput(segments, trackName, stateColors);
        var sb = new StringBuilder();
        if (includeHeader)
            sb.Append(CultureInfo.InvariantCulture,
                $"track name=\"{trackName}\" description=\"{trackName} ({ordering} ordered)\" visibility=1 itemRgb=\"On\"\n");
        foreach (var s in segments)
        {
            sb.Append(CultureInfo.InvariantCulture,
                $"{s.Chromosome}\t{s.Start}\t{s.End}\t{BrowserLabel(s.StateIndex, stateLabels)}\t0\t.\t{s.Start}\t{s.End}\t{Color(stateColors, s.StateIndex)}\n");
        }

        return sb.ToString();
    }

    /// <summary>
    /// ChromHMM <c>MakeBrowserFiles</c>, expanded view: a UCSC BED12 track with one row per state and chromosome, listing that
    /// state's segments as blocks (states in reverse order, as ChromHMM writes them for the browser).
    /// </summary>
    /// <inheritdoc cref="ToBrowserDenseBed" path="/param"/>
    public static string ToBrowserExpandedBed(
        IReadOnlyList<ChromosomeStateSegment> segments, string trackName,
        IReadOnlyList<string>? stateColors = null, IReadOnlyList<string>? stateLabels = null,
        ChromHmmStateOrdering ordering = ChromHmmStateOrdering.Emission, bool includeHeader = true)
    {
        stateColors = CheckBrowserInput(segments, trackName, stateColors);
        var chromosomes = segments.Select(s => s.Chromosome).Distinct().Order(StringComparer.Ordinal).ToArray();
        var end = segments.GroupBy(s => s.Chromosome).ToDictionary(g => g.Key, g => g.Max(s => s.End));
        var blocks = segments.ToLookup(s => (s.Chromosome, s.StateIndex));
        var sb = new StringBuilder();
        if (includeHeader)
        {
            sb.Append(CultureInfo.InvariantCulture,
                $"track name=\"Expanded_{trackName}\" description=\"{trackName} ({ordering} ordered)\" visibility=2 itemRgb=\"On\"\n");
            sb.Append(CultureInfo.InvariantCulture, $"browser position {chromosomes[0]}:1-{(int)(end[chromosomes[0]] * .001) + 1}\n");
        }

        foreach (int state in segments.Select(s => s.StateIndex).Distinct().OrderDescending())
        {
            foreach (string chromosome in chromosomes)
            {
                var list = blocks[(chromosome, state)].Select(s => (s.Start, s.End)).ToList();
                if (list.Count == 0) continue;
                int max = end[chromosome];
                list.Add((max - 1, max));
                sb.Append(CultureInfo.InvariantCulture,
                    $"{chromosome}\t0\t{max}\t{BrowserLabel(state, stateLabels)}\t0\t.\t{list[0].Start}\t{max}\t{Color(stateColors, state)}\t{list.Count + 1}\t0");
                foreach (var b in list) sb.Append(CultureInfo.InvariantCulture, $",{b.End - b.Start}");
                sb.Append("\t0");
                foreach (var b in list) sb.Append(CultureInfo.InvariantCulture, $",{b.Start}");
                sb.Append('\n');
            }
        }

        return sb.ToString();
    }

    private static IReadOnlyList<string> CheckBrowserInput(
        IReadOnlyList<ChromosomeStateSegment> segments, string trackName, IReadOnlyList<string>? colors)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(trackName);
        if (segments.Count == 0)
            throw new ArgumentException("The segmentation is empty.", nameof(segments));
        if (segments.Any(s => s.Chromosome == null || s.Start < 0 || s.End <= s.Start || s.StateIndex < 0))
            throw new ArgumentException("Invalid segment.", nameof(segments));
        return colors ?? DefaultChromHmmStateColors(segments.Max(s => s.StateIndex) + 1);
    }

    private static string Color(IReadOnlyList<string> colors, int state)
        => state < colors.Count ? colors[state]
            : throw new ArgumentException($"Color not given for state {state + 1}.", nameof(colors));

    private static string BrowserLabel(int state, IReadOnlyList<string>? labels)
    {
        string id = (state + 1).ToString(CultureInfo.InvariantCulture);
        return labels != null && state < labels.Count && !string.IsNullOrEmpty(labels[state]) ? id + "_" + labels[state] : id;
    }

    /// <summary>
    /// ChromHMM <c>Reorder</c> applied to a segmentation: relabels every segment with the new position of its state, using
    /// the same <paramref name="stateOrder"/> as <see cref="ChromHmmModel.ReorderStates"/> (element k = old 0-based state
    /// placed at position k).
    /// </summary>
    public static IReadOnlyList<ChromosomeStateSegment> ReorderSegments(
        IReadOnlyList<ChromosomeStateSegment> segments, IReadOnlyList<int> stateOrder)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(stateOrder);
        var newIndex = new int[stateOrder.Count];
        var seen = new bool[stateOrder.Count];
        for (int k = 0; k < stateOrder.Count; k++)
        {
            int old = stateOrder[k];
            if (old < 0 || old >= stateOrder.Count || seen[old])
                throw new ArgumentException("stateOrder must be a permutation of the states.", nameof(stateOrder));
            seen[old] = true;
            newIndex[old] = k;
        }

        var relabelled = new List<ChromosomeStateSegment>(segments.Count);
        foreach (var segment in segments)
        {
            if (segment.StateIndex < 0 || segment.StateIndex >= newIndex.Length)
                throw new ArgumentException($"Segment state {segment.StateIndex} is outside stateOrder.", nameof(segments));
            relabelled.Add(segment with { StateIndex = newIndex[segment.StateIndex] });
        }

        return relabelled;
    }

    #endregion
}
