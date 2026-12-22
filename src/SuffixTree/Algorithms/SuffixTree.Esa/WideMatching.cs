namespace SuffixTree.Esa;

/// <summary>
/// The 64-bit copies of the maximal exact matches (MEM), the maximal unique matches (MUM), the exact-match anchors and the longest-common-substring family of <c>SuffixTreeAlgorithms</c> (work package S3.3, ADR-006 O-S3-9): positions,
/// lengths and counts are <see cref="long"/>, the query is a <see cref="ReadOnlySpan{T}"/> of at most 2^31 - 1 symbols per call (a longer query is fed in chunks to a <see cref="MatchStream"/>), the matches go to a struct sink
/// (<see cref="IMatchSink"/>) or, for a small answer, to a list. Over a text of at most 2^31 - 1 symbols the copies answer exactly what the members of <see cref="EsaSuffixTree"/> answer (same values, same order); above it only the
/// copies work (the 32-bit members refuse by name). The walk is the 32-bit code line for line over a navigator whose numbers are 64-bit: the 32-bit navigator of S1 widened at its boundary where the index holds 32-bit forms, the long
/// navigator (<c>EsaNavigator64</c>) otherwise. <b>Memory:</b> the walk keeps O(1) beyond the sink, except the hits of one query start in <see cref="MatchOrder.TextPosition"/> (at most <see cref="MaxSortedHitsPerStart"/>, 16 bytes
/// each, refused by name above it: ask for <see cref="MatchOrder.SuffixArray"/> or raise the minimum length) and the candidates of MUM <see cref="MumUniqueness.Both"/> (24 bytes each); the list-returning members keep the answer.
/// </summary>
public static partial class WideMatching
{
    /// <summary>The most hits of one query start that <see cref="MatchOrder.TextPosition"/> sorts (a buffer of 2 x 8 bytes per hit): a start with more hits is <see cref="NotSupportedException"/> that names <see cref="MatchOrder.SuffixArray"/>.</summary>
    public const long MaxSortedHitsPerStart = 1L << 23;

    // ------------------------------------------------------------------------------------------------------------------------ MEM, MUM, anchors

    /// <summary>
    /// The maximal exact matches of at least <paramref name="minLength"/> symbols (MUMmer 3 <c>-maxmatch</c>, forward strand): every <c>(r, q, len)</c> that is left- and right-maximal, every text occurrence, ascending by query position and then
    /// (in <see cref="MatchOrder.TextPosition"/>) by text position.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <param name="order">The order within one query start.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> is below 1 or <paramref name="order"/> is not a defined value.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">A query start has more than <see cref="MaxSortedHitsPerStart"/> matches in <see cref="MatchOrder.TextPosition"/>.</exception>
    public static void FindMaximalExactMatches<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, ref TSink sink, MatchOrder order = MatchOrder.TextPosition)
        where TSink : struct, IMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        ValidateOrder(order);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (WideNavigators.UsesNarrow(index))
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(index);
            WideEngine.Mem<EsaNode, NarrowWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, order, ref sink);
        }
        else
        {
            LongWideNavigator nav = WideNavigators.Long(index);
            WideEngine.Mem<EsaNode64, LongWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, order, ref sink);
        }
    }

    /// <summary>
    /// The maximal unique matches of at least <paramref name="minLength"/> symbols (MUMmer 3 <c>-mum</c> for <see cref="MumUniqueness.Both"/>, <c>-mumreference</c> for <see cref="MumUniqueness.Reference"/>, forward strand), ascending by
    /// query position and then by text position. <see cref="MumUniqueness.Both"/> keeps the reference-unique candidates of the whole query (24 bytes each) until the sweep that drops those that recur in the query.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="uniqueness">Once in the text and once in the query, or once in the text.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> is below 1 or <paramref name="uniqueness"/> is not a defined value.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static void FindMaximalUniqueMatches<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, MumUniqueness uniqueness, ref TSink sink)
        where TSink : struct, IMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        ValidateUniqueness(uniqueness);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (WideNavigators.UsesNarrow(index))
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(index);
            WideEngine.Mum<EsaNode, NarrowWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, uniqueness, ref sink);
        }
        else
        {
            LongWideNavigator nav = WideNavigators.Long(index);
            WideEngine.Mum<EsaNode64, LongWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, uniqueness, ref sink);
        }
    }

    /// <summary>
    /// The exact-match anchors: one maximal exact match per maximal run of matching statistics of at least <paramref name="minLength"/> (its first peak), ordered by query position; <paramref name="minLength"/> of 0 or below gives none, as in
    /// the 32-bit member.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length.</param>
    /// <param name="sink">Receives the anchors.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static void FindExactMatchAnchors<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, ref TSink sink)
        where TSink : struct, IMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (WideNavigators.UsesNarrow(index))
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(index);
            WideEngine.Anchors<EsaNode, NarrowWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, ref sink);
        }
        else
        {
            LongWideNavigator nav = WideNavigators.Long(index);
            WideEngine.Anchors<EsaNode64, LongWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(query), minLength, ref sink);
        }
    }

    /// <summary>The maximal exact matches as a list (the whole answer is kept: for a small answer); see <see cref="FindMaximalExactMatches{TSink}"/>.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="order">The order within one query start.</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> is below 1 or <paramref name="order"/> is not a defined value.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static IReadOnlyList<WideMatch> FindMaximalExactMatchesToList(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, MatchOrder order = MatchOrder.TextPosition)
    {
        var sink = new ListSink([]);
        FindMaximalExactMatches(tree, query, minLength, ref sink, order);
        return sink.List;
    }

    /// <summary>The maximal unique matches as a list (the whole answer is kept); see <see cref="FindMaximalUniqueMatches{TSink}"/>.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="uniqueness">Once in the text and once in the query, or once in the text.</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> is below 1 or <paramref name="uniqueness"/> is not a defined value.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static IReadOnlyList<WideMatch> FindMaximalUniqueMatchesToList(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, MumUniqueness uniqueness = MumUniqueness.Both)
    {
        var sink = new ListSink([]);
        FindMaximalUniqueMatches(tree, query, minLength, uniqueness, ref sink);
        return sink.List;
    }

    /// <summary>The anchors as a list (the whole answer is kept); see <see cref="FindExactMatchAnchors{TSink}"/>.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length.</param>
    /// <returns>The anchors.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static IReadOnlyList<WideMatch> FindExactMatchAnchorsToList(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength)
    {
        var sink = new ListSink([]);
        FindExactMatchAnchors(tree, query, minLength, ref sink);
        return sink.List;
    }

    internal static void ValidateOrder(MatchOrder order)
    {
        if (order is not (MatchOrder.TextPosition or MatchOrder.SuffixArray)) throw new ArgumentOutOfRangeException(nameof(order), order, "Undefined MatchOrder value.");
    }

    internal static void ValidateUniqueness(MumUniqueness uniqueness)
    {
        if (uniqueness is not (MumUniqueness.Both or MumUniqueness.Reference)) throw new ArgumentOutOfRangeException(nameof(uniqueness), uniqueness, "Undefined MumUniqueness value.");
    }

    /// <summary>The list sink of this class (the answer is kept).</summary>
    private readonly struct ListSink(List<WideMatch> list) : IMatchSink
    {
        internal List<WideMatch> List => list;

        public void Add(long textPosition, long queryPosition, long length) => list.Add(new WideMatch(textPosition, queryPosition, length));
    }
}
