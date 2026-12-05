namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region OLC spurious-branch (tip) pruning

    /// <summary>
    /// Dovetail edges of the oriented overlap graph with their overhang lengths (Myers' edge length, SGA <c>getSeqLen</c>); a
    /// "containment" (overhang &lt; 1) is not an edge. Shared by <see cref="AssembleStringGraph"/> and the OLC tip pruning.
    /// </summary>
    private static List<StringGraphEdge> DovetailEdges(
        IEnumerable<Overlap> found, IReadOnlyList<string> oriented, Dictionary<(int, int), GappedOverlap>? alignments)
    {
        var edges = new List<StringGraphEdge>();
        foreach (var o in found)
        {
            int to = o.ReadIndex2;
            int overlapTo = alignments is null ? o.OverlapLength : alignments[(o.ReadIndex1, to)].Length2;
            int overhang = oriented[to].Length - overlapTo;
            if (overhang < 1) continue; // the target would lie inside the source: a containment
            edges.Add(new StringGraphEdge(o.ReadIndex1, to, overhang, oriented[o.ReadIndex1].Length - o.Position1));
        }

        return edges;
    }

    /// <summary>
    /// Terminal-branch (tip) pruning of the OLC overlap graph: Langmead (OLC notes p.26: "error-induced dead-end branches should be
    /// pruned"; the notes give no length), made precise by Myers (2005) / SGA <c>assemble</c> (<c>SGTrimVisitor</c>): on the
    /// transitively reduced graph (Myers Algorithm 1, fuzz 10) the unbranched chains are compacted and a unit with no edge at one end
    /// and a spelled length &lt; <paramref name="minTipLength"/> (SGA <c>-l</c>, default 300) is removed, repeated for up to
    /// <paramref name="tipRounds"/> rounds (SGA <c>-x</c>, 10). The edge cap, small-repeat resolution and bubble smoothing of
    /// <c>sga assemble</c> are not applied. Returns the removed node indices (index into the substring-free read list).
    /// </summary>
    private static bool[] PruneOverlapTips(
        List<string> oriented, int strands, IEnumerable<Overlap> found,
        Dictionary<(int, int), GappedOverlap>? alignments, int minTipLength, int tipRounds)
    {
        int m = oriented.Count / strands;
        var edges = DovetailEdges(found, oriented, alignments);
        var transitive = TransitiveEdgeSet(oriented.Count, edges, new StringGraphOptions().Fuzz, strands == 2);
        edges = edges.Where(e => !transitive.Contains((e.From, e.To))).ToList();

        var options = new StringGraphOptions
        {
            MinTipLength = minTipLength, TipRounds = tipRounds, BubbleRounds = 0,
            SmallRepeatResolveLength = 0, MaxEdges = int.MaxValue,
        };
        var cleaned = CleanStringGraph(oriented, edges, Enumerable.Repeat(1, m).ToArray(), strands == 2, options);
        return cleaned.RemovedReads.ToArray();
    }

    #endregion
}
