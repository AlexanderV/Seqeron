namespace SuffixTree.Esa;

/// <summary>
/// The entry points of the 64-bit copies of MEM, MUM, the anchors and the longest-common-substring family over one query in one call (work package S3.3); each is the walk of <see cref="MemWalk{TNode, TNav}"/>,
/// <see cref="MumWalk{TNode, TNav}"/>, <see cref="AnchorWalk{TNode, TNav}"/> or <see cref="LcsWalk{TNode, TNav}"/> run once over the whole query as a final call. The arguments are valid (the public members check them).
/// </summary>
internal static class WideEngine
{
    /// <summary>The maximal exact matches of at least <paramref name="minLength"/> symbols.</summary>
    internal static void Mem<TNode, TNav, TQuery, TSink>(ref TNav nav, in TQuery query, long minLength, MatchOrder order, ref TSink sink)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        TQuery q = query;
        if (q.Length < minLength) return;
        new MemWalk<TNode, TNav>(nav, minLength, order, 0).Run(ref q, true, ref sink);
    }

    /// <summary>The maximal unique matches of at least <paramref name="minLength"/> symbols.</summary>
    internal static void Mum<TNode, TNav, TQuery, TSink>(ref TNav nav, in TQuery query, long minLength, MumUniqueness uniqueness, ref TSink sink)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        TQuery q = query;
        if (q.Length < minLength) return;
        var walk = new MumWalk<TNode, TNav>(nav, minLength, uniqueness, 0);
        walk.Run(ref q, true, ref sink);
        walk.Finish(ref sink);
    }

    /// <summary>The exact-match anchors (one per maximal run of at least <paramref name="minLength"/> symbols, at its first peak).</summary>
    internal static void Anchors<TNode, TNav, TQuery, TSink>(ref TNav nav, in TQuery query, long minLength, ref TSink sink)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        TQuery q = query;
        if (q.Length == 0 || minLength <= 0) return;
        var walk = new AnchorWalk<TNode, TNav>(nav, minLength, 0);
        walk.Run(ref q, ref sink);
        walk.Finish(ref sink);
    }

    /// <summary>The first longest common substring (the first pass).</summary>
    internal static LcsSummary LcsFirst<TNode, TNav, TQuery>(ref TNav nav, in TQuery query)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
    {
        TQuery q = query;
        var walk = new LcsWalk<TNode, TNav>(nav, 0);
        walk.Run(ref q);
        return walk.Result;
    }

    /// <summary>The second pass: every end of a longest common substring of length <paramref name="length"/> (the result of the first pass) with its text occurrences, to the sink.</summary>
    internal static void LcsOccurrences<TNode, TNav, TQuery, TSink>(ref TNav nav, in TQuery query, long length, ref TSink sink)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, ILcsSink
    {
        TQuery q = query;
        long n = q.Length;
        TNode node = nav.Root, edge = nav.NullNode;
        long edgeOffset = 0, len = 0, depth = 0;
        for (long i = 0; i < n; i++)
        {
            WideOps.Advance<TNode, TNav, TQuery>(ref nav, ref q, i, ref node, ref edge, ref edgeOffset, ref len, ref depth);
            if (len != length) continue;
            TNode locus = nav.IsNull(edge) ? node : edge;
            long first = nav.FirstLeafRank(locus), last = nav.LastLeafRank(locus);
            sink.QueryOccurrence(i - length + 1, length, Math.Max(0, last - first + 1));
            for (long rank = first; rank <= last; rank++) sink.TextOccurrence(nav.LeafAt(rank));
        }
    }
}
