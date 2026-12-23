namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Complex amplicons (gGnome amp), ONCO-SV-001

    // Source: Hadi et al. (2020) Cell 183:197–210 and github.com/mskilab-org/gGnome @dc85a56 (GPL-3), function amp() with its
    // function defaults; nothing of it is copied, the rules are restated here.

    /// <summary>gGnome ignores deletion- and duplication-like junctions that span less than this when it describes an amplicon.</summary>
    private const long AmpliconTinyJunctionSpanBp = 10_000;

    /// <summary>gGnome counts a junction as "high copy" above this copy number.</summary>
    private const double AmpliconHighCopyJunction = 3;

    /// <summary>Classes of <see cref="ClassifyAmplicons"/>.</summary>
    public enum AmpliconType
    {
        /// <summary>No junction reaches the copy-number threshold ("nos"); reported only on request.</summary>
        Unclassified,

        /// <summary>Breakage–fusion–bridge: fold-back inversions carry the copy number, few high-copy junctions.</summary>
        BreakageFusionBridge,

        /// <summary>Tyfonas: fold-back inversions carry the copy number, many high-copy junctions.</summary>
        Tyfonas,

        /// <summary>Double minute: little fold-back copy number, few high-copy junctions.</summary>
        DoubleMinute,

        /// <summary>Complex double minute ("cpxdm"): little fold-back copy number, many high-copy junctions.</summary>
        ComplexDoubleMinute
    }

    /// <summary>Settings of <see cref="ClassifyAmplicons"/>; the defaults are those of gGnome <c>amp()</c>.</summary>
    public sealed record AmpliconOptions
    {
        /// <summary>A segment is amplified when its copy number divided by the ploidy is greater than this.</summary>
        public double MinSegmentCopyRatio { get; init; } = 2;

        /// <summary>The highest junction copy number of an amplicon must reach this.</summary>
        public double MinJunctionCopyNumber { get; init; } = 8;

        /// <summary>The amplified segments of a cluster must be wider than this in total.</summary>
        public long MinWidthBp { get; init; } = 100_000;

        /// <summary>Inversion-like junctions that span less than this are fold-back inversions.</summary>
        public long MaxFoldbackSpanBp { get; init; } = 100_000;

        /// <summary>From this ratio of fold-back to maximum copy number an amplicon is a BFB or a tyfonas.</summary>
        public double MinFoldbackCopyFraction { get; init; } = 0.5;

        /// <summary>From this number of high-copy junctions a fold-back amplicon is a tyfonas.</summary>
        public int TyfonasMinHighCopyJunctions { get; init; } = 26;

        /// <summary>From this number of high-copy junctions another amplicon is a complex double minute.</summary>
        public int ComplexDoubleMinuteMinHighCopyJunctions { get; init; } = 31;

        /// <summary>
        /// Also report clusters below <see cref="MinJunctionCopyNumber"/> with at least three segments and two junctions, as
        /// <see cref="AmpliconType.Unclassified"/>.
        /// </summary>
        public bool IncludeUnclassified { get; init; }
    }

    /// <summary>An amplicon: amplified segments connected by the reference or by junctions.</summary>
    /// <param name="Type">Class.</param>
    /// <param name="Segments">Amplified segments in genome order.</param>
    /// <param name="Junctions">
    /// Input indices of the junctions with at least one breakend in the amplicon, without deletion- and duplication-like ones below 10 kb.
    /// </param>
    /// <param name="FoldbackCopyNumber">Twice the summed copy number of the fold-back inversions.</param>
    /// <param name="HighCopyJunctionCount">Junctions with a copy number above 3.</param>
    /// <param name="MaxJunctionCopyNumber">Highest junction copy number.</param>
    /// <param name="MaxCopyNumber">Highest segment copy number.</param>
    public sealed record Amplicon(
        AmpliconType Type,
        IReadOnlyList<TotalCopyNumberSegment> Segments,
        IReadOnlyList<int> Junctions,
        double FoldbackCopyNumber,
        int HighCopyJunctionCount,
        double MaxJunctionCopyNumber,
        int MaxCopyNumber);

    /// <summary>
    /// Finds and classifies high-level amplicons with the rules of gGnome <c>amp()</c> (Hadi et al. 2020): amplified segments
    /// (copy number / ploidy &gt; 2) that touch each other or are joined by a junction form a cluster; a cluster wider than 100 kb with a
    /// junction of copy number ≥ 8 is a breakage–fusion–bridge event, tyfonas, double minute or complex double minute, depending on
    /// the share of fold-back inversions and the number of high-copy junctions.
    /// </summary>
    /// <remarks>
    /// The ploidy is the width-weighted mean copy number of <paramref name="segments"/>, so the profile must cover the genome. The
    /// copy numbers should come from a junction-balanced genome graph (JaBbA), for which gGnome set its thresholds. A breakend
    /// belongs to the segment that contains its base.
    /// </remarks>
    /// <param name="segments">Integer copy-number segments of the genome, without overlaps.</param>
    /// <param name="rearrangements">Junctions, each with <see cref="SomaticRearrangement.JunctionCopyNumber"/>.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <returns>The amplicons in genome order of their first segment.</returns>
    /// <exception cref="ArgumentNullException">a list is null.</exception>
    /// <exception cref="ArgumentException">
    /// a segment or junction is invalid, segments overlap, or a junction has no finite copy number ≥ 0.
    /// </exception>
    public static IReadOnlyList<Amplicon> ClassifyAmplicons(
        IReadOnlyList<TotalCopyNumberSegment> segments,
        IReadOnlyList<SomaticRearrangement> rearrangements,
        AmpliconOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new AmpliconOptions();
        var junctions = NormalizeCopyNumberedRearrangements(rearrangements);
        var profile = GroupCopyNumberSegments(segments);
        double ploidy = WidthWeightedPloidy(segments);

        var amplified = new List<TotalCopyNumberSegment>();
        var nodes = new Dictionary<(string Chromosome, int Index), int>();
        foreach (var (chromosome, ordered) in profile.OrderBy(p => ChromosomeSortKey(p.Key)).ThenBy(p => p.Key, StringComparer.OrdinalIgnoreCase))
        {
            for (int i = 0; i < ordered.Length; i++)
            {
                if (ordered[i].TotalCopyNumber / ploidy > options.MinSegmentCopyRatio)
                {
                    nodes[(chromosome.ToUpperInvariant(), i)] = amplified.Count;
                    amplified.Add(ordered[i]);
                }
            }
        }

        var ends = junctions.Select(j => (
            First: NodeAt(j.Sv.Chromosome1, j.Sv.Position1, j.Sv.Strand1),
            Second: NodeAt(j.Sv.Chromosome2, j.Sv.Position2, j.Sv.Strand2))).ToArray();
        var clusters = new DisjointSets(amplified.Count);
        foreach (var ((chromosome, index), node) in nodes)
        {
            if (nodes.TryGetValue((chromosome, index + 1), out int next) && amplified[next].Start <= amplified[node].End + 1)
            {
                clusters.Union(node, next);
            }
        }

        foreach (var (first, second) in ends)
        {
            if (first is { } a && second is { } b)
            {
                clusters.Union(a, b);
            }
        }

        return Enumerable.Range(0, amplified.Count).GroupBy(clusters.Find)
            .Where(cluster => cluster.Sum(node => WidthOf(amplified[node])) > options.MinWidthBp)
            .Select(cluster => DescribeAmplicon(
                cluster.Select(node => amplified[node]).ToArray(),
                junctions.Where(j => Touches(ends[j.Index], cluster.Key) && !IsSmallSimpleEvent(j, AmpliconTinyJunctionSpanBp - 1)).ToArray(),
                options))
            .OfType<Amplicon>().ToList();

        bool Touches((int? First, int? Second) end, int cluster)
            => end.First is { } a && clusters.Find(a) == cluster || end.Second is { } b && clusters.Find(b) == cluster;

        int? NodeAt(string chromosome, long position, char strand)
            => SegmentIndexAt(profile, chromosome, position, strand) is { } index
               && nodes.TryGetValue((chromosome.ToUpperInvariant(), index), out int node)
                ? node
                : null;
    }

    private static double WidthOf(TotalCopyNumberSegment segment) => (double)(segment.End - segment.Start) + 1;

    private static double WidthWeightedPloidy(IReadOnlyList<TotalCopyNumberSegment> segments)
        => segments.Sum(s => s.TotalCopyNumber * WidthOf(s)) / segments.Sum(WidthOf);

    /// <summary>
    /// Index of the segment that a breakend belongs to, null outside the profile. At a base shared by two segments a '+' breakend
    /// belongs to the left one, a '-' breakend to the right one.
    /// </summary>
    private static int? SegmentIndexAt(Dictionary<string, TotalCopyNumberSegment[]> profile, string chromosome, long position, char strand)
    {
        if (!profile.TryGetValue(chromosome, out var ordered))
        {
            return null;
        }

        int index = strand == '+'
            ? Array.FindIndex(ordered, s => s.End >= position)
            : Array.FindLastIndex(ordered, s => s.Start <= position);
        return index >= 0 && ordered[index].Start <= position && position <= ordered[index].End ? index : null;
    }

    /// <summary>Normalises the rearrangements; every one must carry a junction copy number.</summary>
    private static IndexedRearrangement[] NormalizeCopyNumberedRearrangements(IReadOnlyList<SomaticRearrangement> rearrangements)
    {
        var junctions = rearrangements.Select(NormalizeRearrangement).ToArray();
        foreach (var junction in junctions)
        {
            if (junction.Sv.JunctionCopyNumber is not { } copies || !double.IsFinite(copies) || copies < 0)
            {
                throw new ArgumentException($"Rearrangement {junction.Index} needs a finite junction copy number ≥ 0.", nameof(rearrangements));
            }
        }

        return junctions;
    }

    /// <summary>Applies the decision tree; null when the cluster is not reported.</summary>
    private static Amplicon? DescribeAmplicon(TotalCopyNumberSegment[] segments, IndexedRearrangement[] junctions, AmpliconOptions options)
    {
        const int minUnclassifiedSegments = 3;
        const int minUnclassifiedJunctions = 2;
        if (junctions.Length == 0)
        {
            return null;
        }

        double foldback = 2 * junctions.Where(j => IsFoldback(j, options.MaxFoldbackSpanBp)).Sum(CopiesOf);
        int highCopy = junctions.Count(j => CopiesOf(j) > AmpliconHighCopyJunction);
        double maxJunction = junctions.Max(CopiesOf);
        int maxCopy = segments.Max(s => s.TotalCopyNumber);

        AmpliconType type;
        if (maxJunction < options.MinJunctionCopyNumber)
        {
            if (!options.IncludeUnclassified || segments.Length < minUnclassifiedSegments || junctions.Length < minUnclassifiedJunctions)
            {
                return null;
            }

            type = AmpliconType.Unclassified;
        }
        else if (foldback / maxCopy >= options.MinFoldbackCopyFraction)
        {
            type = highCopy < options.TyfonasMinHighCopyJunctions ? AmpliconType.BreakageFusionBridge : AmpliconType.Tyfonas;
        }
        else
        {
            type = highCopy < options.ComplexDoubleMinuteMinHighCopyJunctions ? AmpliconType.DoubleMinute : AmpliconType.ComplexDoubleMinute;
        }

        return new Amplicon(type, segments, junctions.Select(j => j.Index).ToArray(), foldback, highCopy, maxJunction, maxCopy);

        static double CopiesOf(IndexedRearrangement junction) => junction.Sv.JunctionCopyNumber!.Value;

        static bool IsFoldback(IndexedRearrangement junction, long maxSpan)
            => junction.IsIntrachromosomal && junction.Sv.Strand1 == junction.Sv.Strand2
               && junction.Sv.Position2 - junction.Sv.Position1 < maxSpan;
    }

    #endregion
}
