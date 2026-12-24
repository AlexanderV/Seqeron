namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Reciprocal pairs (gGnome qrp), ONCO-SV-001

    // Sources: Setton et al. (2023) Nature 621:129–137 (PMC10482687), Methods "Analysis of gap segment topology";
    // github.com/mskilab-org/gGnome @dc85a56 (GPL-3), qrp() and eclusters2(). Nothing of it is copied, the rules are restated here.

    /// <summary>Class of a reciprocal pair, by its two gap segments.</summary>
    public enum ReciprocalPairType
    {
        /// <summary>rDup: both gap segments are gained (gGnome <c>qrppos</c>). Enriched in BRCA1-deficient tumours.</summary>
        ReciprocalDuplication,

        /// <summary>rDel: both gap segments are lost (gGnome <c>qrpmin</c>). Enriched in BRCA2-deficient tumours.</summary>
        ReciprocalDeletion,

        /// <summary>rDelDup: one is gained, one is lost (gGnome <c>qrpmix</c>). Enriched in both.</summary>
        ReciprocalDeletionDuplication
    }

    /// <summary>How the breakends that delimit a gap segment are matched.</summary>
    public enum BreakendPairing
    {
        /// <summary>Each is the nearest breakend of the other, also when the orientation is ignored.</summary>
        Strict,

        /// <summary>Each is the nearest breakend of the other among those of the opposite orientation.</summary>
        OneToOne,

        /// <summary>One is the nearest breakend of the other among those of the opposite orientation.</summary>
        Loose
    }

    /// <summary>Settings of <see cref="FindReciprocalPairs"/>; the defaults are those of gGnome.</summary>
    public sealed record ReciprocalPairOptions
    {
        /// <summary>The bases between the two breakends of a gap segment are fewer than this.</summary>
        public int MaxGapBp { get; init; } = 1_000_000;

        /// <summary>Deletions and duplications up to this span, and lone inversion-like junctions below it, are left out.</summary>
        public int MaxIgnoredSpanBp { get; init; } = 100_000;

        /// <summary>Matching of the breakends.</summary>
        public BreakendPairing Pairing { get; init; } = BreakendPairing.Strict;
    }

    /// <summary>The segment between two neighbouring breakends of different junctions.</summary>
    /// <param name="Chromosome">Chromosome, without a "chr" prefix.</param>
    /// <param name="Position1">Left breakend.</param>
    /// <param name="Position2">Right breakend.</param>
    /// <param name="IsGained">
    /// True (+ polarity) when the junctions attach to the segment itself, so that it is copied; false (− polarity) when they attach to its
    /// neighbours, so that it is lost.
    /// </param>
    public readonly record struct GapSegment(string Chromosome, long Position1, long Position2, bool IsGained)
    {
        /// <summary>Length in bases; 0 when the breakends share one breakpoint.</summary>
        public long Length => Position2 - Position1 + (IsGained ? 1 : -1);
    }

    /// <summary>Two junctions whose breakends pair up at both sites.</summary>
    /// <param name="Type">Class.</param>
    /// <param name="Junctions">Input indices, ascending.</param>
    /// <param name="Gaps">Gap segments in genome order: two, or up to four with ties or <see cref="BreakendPairing.Loose"/>.</param>
    public sealed record ReciprocalPair(ReciprocalPairType Type, IReadOnlyList<int> Junctions, IReadOnlyList<GapSegment> Gaps);

    /// <summary>
    /// Finds reciprocal pairs — two junctions that connect the same two sites, such as a balanced or nearly balanced translocation or a large
    /// inversion — with the method of gGnome <c>qrp()</c>, and classifies them as rDup, rDel or rDelDup (Setton et al. 2023).
    /// </summary>
    /// <remarks>
    /// A site is a gap segment: two breakends of different junctions, of opposite orientation, less than 1 Mb apart. All four breakends must
    /// belong to one, and no third junction may be linked to the pair. Short reads do not show whether an rDup or rDelDup is a
    /// translocation / inversion or a templated insertion.
    /// </remarks>
    /// <param name="rearrangements">All junctions of the tumour.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <returns>The pairs by first junction.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="rearrangements"/> is null.</exception>
    /// <exception cref="ArgumentException">a junction is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an option is out of range.</exception>
    public static IReadOnlyList<ReciprocalPair> FindReciprocalPairs(
        IReadOnlyList<SomaticRearrangement> rearrangements, ReciprocalPairOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new ReciprocalPairOptions();
        if (options.MaxGapBp < 1 || options.MaxIgnoredSpanBp < 0 || !Enum.IsDefined(options.Pairing))
        {
            throw new ArgumentOutOfRangeException(nameof(options), "MaxGapBp must be ≥ 1, MaxIgnoredSpanBp ≥ 0 and Pairing a defined value.");
        }

        var junctions = DropUnpairableJunctions(rearrangements.Select(NormalizeRearrangement).ToArray(), options.MaxIgnoredSpanBp);
        var ends = junctions.SelectMany(Breakends).ToArray();
        var links = LinkBreakends(ends, options);
        var clusters = new DisjointSets(rearrangements.Count);
        foreach (var (a, b) in links)
        {
            clusters.Union(ends[a].Junction, ends[b].Junction);
        }

        var linked = links.SelectMany(l => new[] { l.A, l.B }).ToHashSet();
        var linksOf = links.ToLookup(l => clusters.Find(ends[l.A].Junction));
        return Enumerable.Range(0, ends.Length).GroupBy(e => clusters.Find(ends[e].Junction))
            .Where(cluster => cluster.Count() == 4 && cluster.All(linked.Contains))
            .Select(cluster => DescribeReciprocalPair(
                cluster.Select(e => ends[e].Junction).Distinct().Order().ToArray(), linksOf[cluster.Key].Select(l => GapBetween(ends[l.A], ends[l.B]))))
            .OfType<ReciprocalPair>()
            .OrderBy(pair => pair.Junctions[0]).ToList();
    }

    /// <summary>
    /// Leaves out short deletions and duplications, then the duplications and short inversion-like junctions that no other junction
    /// interrupts. A duplication also goes when it only holds complete smaller duplications.
    /// </summary>
    private static IndexedRearrangement[] DropUnpairableJunctions(IndexedRearrangement[] junctions, long maxIgnoredSpan)
    {
        var candidates = junctions.Where(j => !IsSmallSimpleEvent(j, maxIgnoredSpan)).ToArray();
        return candidates.Where(j => !IsLone(j)).ToArray();

        bool IsLone(IndexedRearrangement junction)
        {
            if (!junction.IsIntrachromosomal || JoinType(junction) == FragmentJoinType.DeletionLike)
            {
                return false;
            }

            var inside = candidates.Where(other => other.Index != junction.Index && Breakends(other).Any(IsInside)).ToArray();
            return JoinType(junction) == FragmentJoinType.DuplicationLike
                ? inside.All(other => other.IsIntrachromosomal && JoinType(other) == FragmentJoinType.DuplicationLike && Breakends(other).All(IsInside))
                : inside.Length == 0 && SpanOf(junction) + 1 < maxIgnoredSpan;

            bool IsInside(Breakend end) => ShadowOverlaps(junction, end.Chromosome, end.Position, end.Position);
        }
    }

    /// <summary>Pairs of breakends (indices, A &lt; B) that delimit a gap segment.</summary>
    private static List<(int A, int B)> LinkBreakends(Breakend[] ends, ReciprocalPairOptions options)
    {
        var nearest = NearestBreakends(ends, oppositeOnly: true);
        var nearestOfAny = options.Pairing == BreakendPairing.Strict ? NearestBreakends(ends, oppositeOnly: false) : nearest;
        return nearest.SelectMany((others, i) => others.Select(o => (A: Math.Min(i, o), B: Math.Max(i, o)))).Distinct()
            .Where(l => BasesBetween(ends[l.A], ends[l.B]) < options.MaxGapBp
                        && (options.Pairing == BreakendPairing.Loose || (IsMutual(nearest, l) && IsMutual(nearestOfAny, l))))
            .ToList();

        static bool IsMutual(List<int>[] nearest, (int A, int B) link) => nearest[link.A].Contains(link.B) && nearest[link.B].Contains(link.A);
    }

    /// <summary>The nearest breakends (all at the smallest distance) of other junctions on the same chromosome.</summary>
    private static List<int>[] NearestBreakends(Breakend[] ends, bool oppositeOnly)
    {
        var nearest = ends.Select(_ => new List<int>()).ToArray();
        foreach (var chromosome in Enumerable.Range(0, ends.Length).GroupBy(i => ends[i].Chromosome, StringComparer.OrdinalIgnoreCase))
        {
            var members = chromosome.ToArray();
            foreach (int i in members)
            {
                long best = long.MaxValue;
                foreach (int other in members.Where(o => ends[o].Junction != ends[i].Junction && !(oppositeOnly && ends[o].Strand == ends[i].Strand)))
                {
                    long distance = BasesBetween(ends[i], ends[other]);
                    if (distance < best)
                    {
                        best = distance;
                        nearest[i].Clear();
                    }

                    if (distance == best)
                    {
                        nearest[i].Add(other);
                    }
                }
            }
        }

        return nearest;
    }

    private static long BasesBetween(Breakend a, Breakend b) => Math.Max(0, Math.Abs(a.Position - b.Position) - 1);

    /// <summary>The segment is gained when the end that opens to the right ('-') lies at or left of the one that opens to the left ('+').</summary>
    private static GapSegment GapBetween(Breakend a, Breakend b)
    {
        var (left, right) = a.Strand == '-' ? (a, b) : (b, a);
        return new GapSegment(a.Chromosome, Math.Min(a.Position, b.Position), Math.Max(a.Position, b.Position), left.Position <= right.Position);
    }

    private static ReciprocalPair? DescribeReciprocalPair(int[] junctions, IEnumerable<GapSegment> gaps)
    {
        var ordered = gaps.OrderBy(g => ChromosomeSortKey(g.Chromosome)).ThenBy(g => g.Chromosome, StringComparer.OrdinalIgnoreCase)
            .ThenBy(g => g.Position1).ThenBy(g => g.Position2).ToArray();
        int lost = ordered.Count(g => !g.IsGained);
        if (lost == 0)
        {
            return new ReciprocalPair(ReciprocalPairType.ReciprocalDuplication, junctions, ordered);
        }

        if (lost == ordered.Length)
        {
            return new ReciprocalPair(ReciprocalPairType.ReciprocalDeletion, junctions, ordered);
        }

        return lost == 1 ? new ReciprocalPair(ReciprocalPairType.ReciprocalDeletionDuplication, junctions, ordered) : null;
    }

    #endregion
}
