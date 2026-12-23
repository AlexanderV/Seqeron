namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Templated insertion chains and cycles (gGnome tic), ONCO-SV-001

    // Source: Hadi et al. (2020) Cell 183:197–210 and github.com/mskilab-org/gGnome @dc85a56 (GPL-3), function tic() with its
    // documented defaults; nothing of it is copied, the rules are restated here.

    /// <summary>Settings of <see cref="DetectTemplatedInsertions"/>; the defaults are those of gGnome <c>tic()</c>.</summary>
    public sealed record TemplatedInsertionOptions
    {
        /// <summary>Longest templated insertion.</summary>
        public long MaxInsertBp { get; init; } = 500_000;

        /// <summary>
        /// Breakends closer than this belong to one cluster; a cluster of more than two makes its junctions unclean.
        /// </summary>
        public long CushionBp { get; init; } = 1_000_000;

        /// <summary>Junctions of a clean pair must span at least this distance (interchromosomal junctions always do).</summary>
        public long MinSpanBp { get; init; } = 1_000_000;

        /// <summary>
        /// Minimum size: the number of junctions of a cycle, or the number of junctions plus one of a chain, must reach this value.
        /// </summary>
        public int MinLength { get; init; } = 2;

        /// <summary>Deletion- and duplication-like junctions up to this span are ignored; negative to keep all.</summary>
        public long MaxSmallEventSpanBp { get; init; } = 10_000;
    }

    /// <summary>A reference segment inserted between two junctions.</summary>
    /// <param name="Chromosome">Chromosome, without a "chr" prefix.</param>
    /// <param name="Start">First base.</param>
    /// <param name="End">Last base.</param>
    /// <param name="IsReversed">True when the segment is traversed from <paramref name="End"/> to <paramref name="Start"/> in the order of the event.</param>
    public readonly record struct TemplatedInsertion(string Chromosome, long Start, long End, bool IsReversed);

    /// <summary>A chain or cycle of templated insertions.</summary>
    /// <param name="Junctions">Input indices of the junctions in the order of the walk.</param>
    /// <param name="Insertions">
    /// The segments between consecutive junctions; for a cycle the last one leads back to the first junction.
    /// </param>
    /// <param name="IsCycle">True when the walk is closed.</param>
    public sealed record TemplatedInsertionEvent(
        IReadOnlyList<int> Junctions, IReadOnlyList<TemplatedInsertion> Insertions, bool IsCycle)
    {
        /// <summary>Number of chromosomes that donate an inserted segment.</summary>
        public int InsertionChromosomeCount => Insertions.Select(i => i.Chromosome).Distinct(StringComparer.OrdinalIgnoreCase).Count();
    }

    /// <summary>
    /// Finds "clean" templated insertion chains and cycles with the rules of gGnome <c>tic()</c> (Hadi et al. 2020): two breakends of
    /// different junctions at most 500 kb apart, the left one joined to the right ('-') and the right one joined to the left ('+'),
    /// delimit an inserted segment. Junctions that share such segments form a chain or a cycle. The whole chain is discarded when
    /// one of its junctions has a breakend in a cluster of more than two breakends (spacing &lt; 1 Mb), in a pair too far apart for an
    /// insertion, or in a pair with a junction that spans less than 1 Mb.
    /// </summary>
    /// <remarks>
    /// gGnome also requires a path through the genome graph along the inserted segment. The input here has no graph; the reference
    /// between the two breakends is taken as intact. Loose ends are not an input either (gGnome ignores them by default).
    /// </remarks>
    /// <param name="rearrangements">Somatic SV calls of one tumour.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <returns>The events, ordered by their lowest junction index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="rearrangements"/> is null.</exception>
    /// <exception cref="ArgumentException">an SV is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">a distance is negative or the minimum length is below 1.</exception>
    public static IReadOnlyList<TemplatedInsertionEvent> DetectTemplatedInsertions(
        IReadOnlyList<SomaticRearrangement> rearrangements, TemplatedInsertionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new TemplatedInsertionOptions();
        if (options.MaxInsertBp < 0 || options.CushionBp < 0 || options.MinSpanBp < 0 || options.MinLength < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(options), "Distances must be ≥ 0 and MinLength ≥ 1.");
        }

        var junctions = rearrangements.Select(NormalizeRearrangement)
            .Where(j => !IsSmallSimpleEvent(j, options.MaxSmallEventSpanBp)).ToDictionary(j => j.Index);

        var unclean = new HashSet<int>();
        var partners = new Dictionary<(int Junction, int End), (int Junction, int End, TemplatedInsertion Segment)>();
        foreach (var cluster in ClusterJunctionEnds(junctions.Values, options.CushionBp).Where(c => c.Count > 1))
        {
            var (left, right) = (cluster[0], cluster[^1]);
            if (cluster.Count > 2 || right.Position - left.Position > options.MaxInsertBp
                || cluster.Any(e => SpanOf(junctions[e.Junction]) < options.MinSpanBp))
            {
                unclean.UnionWith(cluster.Select(e => e.Junction));
            }
            else if (left.Junction != right.Junction && left.Strand == '-' && right.Strand == '+')
            {
                var segment = new TemplatedInsertion(left.Chromosome, left.Position, right.Position, false);
                partners[(left.Junction, left.End)] = (right.Junction, right.End, segment);
                partners[(right.Junction, right.End)] = (left.Junction, left.End, segment with { IsReversed = true });
            }
        }

        var events = new List<TemplatedInsertionEvent>();
        var visited = new HashSet<int>();
        foreach (int junction in partners.Keys.Select(k => k.Junction).Distinct().Order())
        {
            if (visited.Contains(junction))
            {
                continue;
            }

            var walk = WalkInsertions(junction, partners);
            visited.UnionWith(walk.Junctions);
            if (!walk.Junctions.Any(unclean.Contains) && walk.Junctions.Count + (walk.IsCycle ? 0 : 1) >= options.MinLength)
            {
                events.Add(walk);
            }
        }

        return events;
    }

    private readonly record struct JunctionEnd(string Chromosome, long Position, char Strand, int Junction, int End);

    /// <summary>Span of a junction; an interchromosomal junction has no finite span.</summary>
    private static long SpanOf(IndexedRearrangement junction)
        => junction.IsIntrachromosomal ? junction.Sv.Position2 - junction.Sv.Position1 : long.MaxValue;

    /// <summary>Junction ends grouped so that neighbours in a group are closer than <paramref name="cushion"/>, in genome order.</summary>
    private static List<List<JunctionEnd>> ClusterJunctionEnds(IEnumerable<IndexedRearrangement> junctions, long cushion)
    {
        var ends = junctions.SelectMany(j => new[]
        {
            new JunctionEnd(j.Sv.Chromosome1, j.Sv.Position1, j.Sv.Strand1, j.Index, 1),
            new JunctionEnd(j.Sv.Chromosome2, j.Sv.Position2, j.Sv.Strand2, j.Index, 2)
        });
        var clusters = new List<List<JunctionEnd>>();
        foreach (var chromosome in ends.GroupBy(e => e.Chromosome, StringComparer.OrdinalIgnoreCase))
        {
            // '-' before '+' at one base: that base is the inserted segment.
            var ordered = chromosome.OrderBy(e => e.Position).ThenBy(e => e.Strand == '-' ? 0 : 1).ThenBy(e => e.Junction).ToArray();
            for (int i = 0; i < ordered.Length; i++)
            {
                if (i == 0 || ordered[i].Position - ordered[i - 1].Position >= cushion)
                {
                    clusters.Add(new List<JunctionEnd>());
                }

                clusters[^1].Add(ordered[i]);
            }
        }

        return clusters;
    }

    /// <summary>
    /// Follows the insertions through a junction. Every junction end has at most one partner, so the component is a path or a cycle.
    /// A path starts at its end with the lower junction index, a cycle at the lowest index with the first end of that junction last.
    /// </summary>
    private static TemplatedInsertionEvent WalkInsertions(
        int start, Dictionary<(int Junction, int End), (int Junction, int End, TemplatedInsertion Segment)> partners)
    {
        var forward = Follow(start, 2);
        if (forward.IsCycle)
        {
            return forward;
        }

        var backward = Follow(start, 1);
        int last = forward.Junctions[^1];
        int first = backward.Junctions[^1];
        int lastFreeEnd = forward.Junctions.Count == 1 ? 2 : FreeEnd(last);
        int firstFreeEnd = backward.Junctions.Count == 1 ? 1 : FreeEnd(first);
        return first <= last ? Follow(first, 3 - firstFreeEnd) : Follow(last, 3 - lastFreeEnd);

        int FreeEnd(int junction) => partners.ContainsKey((junction, 1)) ? 2 : 1;

        TemplatedInsertionEvent Follow(int junction, int exit)
        {
            var junctions = new List<int> { junction };
            var insertions = new List<TemplatedInsertion>();
            while (partners.TryGetValue((junctions[^1], exit), out var next))
            {
                insertions.Add(next.Segment);
                if (next.Junction == junction)
                {
                    return new TemplatedInsertionEvent(junctions, insertions, true);
                }

                junctions.Add(next.Junction);
                exit = 3 - next.End;
            }

            return new TemplatedInsertionEvent(junctions, insertions, false);
        }
    }

    #endregion
}
