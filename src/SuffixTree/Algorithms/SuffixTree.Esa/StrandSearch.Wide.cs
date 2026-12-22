namespace SuffixTree.Esa;

public static partial class StrandSearch
{
    /// <summary>
    /// The maximal exact matches of <paramref name="query"/> against the text on the strands of <paramref name="mode"/>, through the 64-bit walk (<see cref="WideMatching"/>): the forward matches are those of the walk over the query, the
    /// reverse matches those of the walk over the reverse complement of the query, <b>read on the fly: no reverse-complement string is built</b>, with the query coordinate on the strand searched and the forward coordinate
    /// <c>L - (q' + len)</c> (ADR-006 section 2.3). The matches go to the sink: the forward ones, then the reverse ones, each in the order of the walk. Over a text of at most 2^31 - 1 symbols the answer is that of the members over
    /// <see cref="ISuffixTreeAnalysis"/>; above it only this one works. How a caller bounds the memory: see <see cref="IMatchSink"/>.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <param name="order">The order within one query start.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="order"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static void FindMaximalExactMatches<TSink>(this EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, ref TSink sink, MatchOrder order = MatchOrder.TextPosition)
        where TSink : struct, IStrandMatchSink
        => WalkStrands(tree, query, minLength, mode, alphabet, null, order, ref sink);

    /// <summary>
    /// The maximal unique matches of <paramref name="query"/> on the strands of <paramref name="mode"/>, through the 64-bit walk (see <see cref="FindMaximalExactMatches{TSink}(EsaSuffixTree, ReadOnlySpan{char}, long, StrandMode, StrandAlphabet, ref TSink, MatchOrder)"/>).
    /// The uniqueness of a reverse match in the query is that of the <b>reverse complement of the query</b> (the query of the strand searched), as in the 200 recorded <c>mummer -b</c> rows.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="uniqueness">Once in the text and once in the query of the strand, or once in the text.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="uniqueness"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static void FindMaximalUniqueMatches<TSink>(this EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness uniqueness, ref TSink sink)
        where TSink : struct, IStrandMatchSink
        => WalkStrands(tree, query, minLength, mode, alphabet, uniqueness, MatchOrder.TextPosition, ref sink);

    /// <summary>The maximal exact matches on the strands as a list (the whole answer is kept: for a small answer); see <see cref="FindMaximalExactMatches{TSink}(EsaSuffixTree, ReadOnlySpan{char}, long, StrandMode, StrandAlphabet, ref TSink, MatchOrder)"/>.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="order">The order within one query start.</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="order"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none.</exception>
    public static IReadOnlyList<StrandMatch> FindMaximalExactMatchesToList(this EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, MatchOrder order = MatchOrder.TextPosition)
    {
        var sink = new ListOfMatches([]);
        WalkStrands(tree, query, minLength, mode, alphabet, null, order, ref sink);
        return sink.List;
    }

    /// <summary>The maximal unique matches on the strands as a list (the whole answer is kept); see <see cref="FindMaximalUniqueMatches{TSink}(EsaSuffixTree, ReadOnlySpan{char}, long, StrandMode, StrandAlphabet, MumUniqueness, ref TSink)"/>.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="uniqueness">Once in the text and once in the query of the strand, or once in the text.</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="uniqueness"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none.</exception>
    public static IReadOnlyList<StrandMatch> FindMaximalUniqueMatchesToList(this EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness uniqueness = MumUniqueness.Both)
    {
        var sink = new ListOfMatches([]);
        WalkStrands(tree, query, minLength, mode, alphabet, uniqueness, MatchOrder.TextPosition, ref sink);
        return sink.List;
    }

    private static void WalkStrands<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness? uniqueness, MatchOrder order, ref TSink sink)
        where TSink : struct, IStrandMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(alphabet);
        ValidateMode(mode);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        WideMatching.ValidateOrder(order);
        if (uniqueness is { } checkedUniqueness) WideMatching.ValidateUniqueness(checkedUniqueness);
        if (mode != StrandMode.Forward)
        {
            for (int i = 0; i < query.Length; i++)
            {
                if (!alphabet.TryComplement(query[i], out _)) throw new ArgumentException($"The letter '{query[i]}' (U+{(int)query[i]:X4}) at index {i} has no complement in the {alphabet.Name} alphabet.", nameof(query));
            }
        }

        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        var adapter = new StrandAdapter<TSink>(sink, query.Length);
        if (mode != StrandMode.Reverse)
        {
            adapter.Strand = Strand.Forward;
            Run(tree.Index, new SpanQuery(query), minLength, uniqueness, order, ref adapter);
        }

        if (mode != StrandMode.Forward)
        {
            adapter.Strand = Strand.Reverse;
            Run(tree.Index, new ReverseComplementQuery(query, alphabet), minLength, uniqueness, order, ref adapter);
        }

        sink = adapter.Inner;
    }

    private static void Run<TQuery, TAdapter>(EsaIndex index, TQuery query, long minLength, MumUniqueness? uniqueness, MatchOrder order, ref TAdapter adapter)
        where TQuery : struct, IQuery, allows ref struct
        where TAdapter : struct, IMatchSink
    {
        if (WideNavigators.UsesNarrow(index))
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(index);
            if (uniqueness is { } u) WideEngine.Mum<EsaNode, NarrowWideNavigator, TQuery, TAdapter>(ref nav, in query, minLength, u, ref adapter);
            else WideEngine.Mem<EsaNode, NarrowWideNavigator, TQuery, TAdapter>(ref nav, in query, minLength, order, ref adapter);
        }
        else
        {
            LongWideNavigator nav = WideNavigators.Long(index);
            if (uniqueness is { } u) WideEngine.Mum<EsaNode64, LongWideNavigator, TQuery, TAdapter>(ref nav, in query, minLength, u, ref adapter);
            else WideEngine.Mem<EsaNode64, LongWideNavigator, TQuery, TAdapter>(ref nav, in query, minLength, order, ref adapter);
        }
    }

    /// <summary>Hands the matches of a strand to a strand sink with the coordinate mapping of the reverse strand.</summary>
    private struct StrandAdapter<TSink>(TSink inner, long queryLength) : IMatchSink
        where TSink : struct, IStrandMatchSink
    {
        internal TSink Inner = inner;
        internal Strand Strand;

        public void Add(long textPosition, long queryPosition, long length)
            => Inner.Add(new StrandMatch(Strand, textPosition, queryPosition, checked((int)length), Strand == Strand.Forward ? queryPosition : queryLength - (queryPosition + length)));
    }

    private readonly struct ListOfMatches(List<StrandMatch> list) : IStrandMatchSink
    {
        internal List<StrandMatch> List => list;

        public void Add(in StrandMatch match) => list.Add(match);
    }
}
