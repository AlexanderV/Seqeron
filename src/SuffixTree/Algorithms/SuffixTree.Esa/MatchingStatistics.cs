namespace SuffixTree.Esa;

/// <summary>The query as the stream reads it: the symbols of one chunk, numbered from the first symbol of the whole query (<c>start</c>); a read before the chunk is an error (the walk never makes one).</summary>
internal readonly ref struct ChunkQuery : IQuery
{
    private readonly ReadOnlySpan<char> _chunk;
    private readonly long _start;

    /// <summary>The chunk that starts at the query index <paramref name="start"/>.</summary>
    internal ChunkQuery(ReadOnlySpan<char> chunk, long start)
    {
        _chunk = chunk;
        _start = start;
    }

    /// <inheritdoc />
    public long Length => _start + _chunk.Length;

    /// <inheritdoc />
    public int At(long index) => _chunk[(int)(index - _start)];

    /// <inheritdoc />
    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>
/// The matching statistics of a query against the text (work package S3.4, ADR-006 section 3): for every start <c>i</c> the length <c>ms[i]</c> of the longest prefix of <c>q[i..]</c> that occurs in the text (Chang and Lawler 1994) and the
/// suffix-array interval of that prefix, so that the count of its occurrences, and lazily their positions, come with it. <b>One walk:</b> the locus walk by PSI (the suffix link of a locus is the kernel of ADR-001 section 5, with no explicit node
/// and no rescan), instantiated over the 32-bit views of an index that they serve and over the long views (every index, and the only one above 2^31 - 1 symbols); every member below is a sink over that one loop (<see cref="Fill(EsaSuffixTree, ReadOnlySpan{char}, Span{int})"/>
/// included), so there is no second implementation to keep equal. The query is a <see cref="ReadOnlySpan{T}"/> of at most 2^31 - 1 symbols per call; a query that is not in memory is fed in chunks to a <see cref="MatchingStatisticsStream"/>.
/// <para><b>The reverse strand</b> is the walk over the reverse complement of the query read on the fly (no reverse-complement string): the coordinates are those of ADR-006 section 15.1 (the query start on the strand searched, the forward start
/// <c>L - (q' + len)</c>), a letter without a complement is refused by name before any matching with the message of the strand members, and <see cref="StrandMode.Both"/> is the forward events then the reverse events.</para>
/// <para><b>Memory (the gate A1: RssAnon at most 320 MB).</b> The walk keeps O(1) beyond what the caller gives it: a sink, a span or a stream; nothing grows with the length of the query or with the number of occurrences, and the positions of an
/// interval are read only by <see cref="Locate"/>, a page at a time into a span of the caller's size. What the index costs is the index's: a container reads its sections where they lie, PSI included; the pyramid of the LCP array is the RMQ
/// section of the container where it has one (nothing on the heap), else a heap pyramid of 0.13 bytes per symbol (the 32-bit form) or 0.25 (the wide form), and <b>a container without the RMQ section above <see cref="MaxHeapPyramidSymbols"/> (the
/// 32-bit form) or <see cref="MaxHeapPyramidSymbolsWide"/> symbols is refused by name</b> (<see cref="NotSupportedException"/> that names the n, the limit and the remedy): build it with <c>EsaBuildOptions.IncludeRmq</c> (the builder does not
/// combine it with <c>Resume</c>), or give the container of a resumable build the section afterwards with <see cref="EsaRmqWriter.AddRmqSection"/> (the same bytes, appended in place, the memory of the call independent of n). A container built without PSI supports <c>ms[]</c> only up to <c>PackHeapLimit</c> = 2^28 symbols (the inverse suffix array on the heap), above it the call is <see cref="NotSupportedException"/> with a note; <b>the gate A1 is held there only up to about 4 x 10^7 symbols</b> (the array costs 4 bytes per symbol on the heap: 285 MB of RssAnon measured at 3.3 x 10^7 symbols), so a container of more symbols than that should be built with PSI (the default).</para>
/// </summary>
public static class MatchingStatistics
{
    /// <summary>
    /// The largest number of symbols of a container served by the 32-bit views (<c>POS_WIDTH</c> 4, fewer than 2^31 - 1 symbols) at which <c>ms[]</c> holds the gate A1 (RssAnon at most 320 MB) with a heap pyramid of the LCP array, that is,
    /// without the RMQ section: 500,000,000. <b>Measured:</b> the peak of RssAnon of a process that opens a container and walks a 1 % query of 10^7 symbols in chunks of 2^20 symbols is 164.9, 177.7 and 217.9 MB over containers of 10^8,
    /// 2 x 10^8 and 5 x 10^8 symbols (three fresh processes each; the line 151.4 MB + 0.133 bytes per symbol x n is within 0.3 MB of every cell; 126 MB of the intercept is the test host and 20 MB the query), so the gate holds at 5 x 10^8 with
    /// 102 MB to spare; <b>extrapolated, and not the stated n:</b> the line plus a margin of 10 % of the gate reaches 320 MB at 1.03 x 10^9 (284 MB at 10^9). The stated n is the largest <i>measured</i> n that holds, because no container
    /// above it could be measured on the machine of the package (the disk); a measurement at 10^9 symbols would let it rise. Below 2^25 symbols the pack holds the inverse suffix array instead (4.8 bytes per symbol, 285 MB at 3.3 x 10^7
    /// symbols, measured). The table is in PROGRESS-S3.md (work package S3.4); above the limit a container without the RMQ section is refused by name, with the way out: <see cref="EsaRmqWriter.AddRmqSection"/>.
    /// </summary>
    public const long MaxHeapPyramidSymbols = 500_000_000;

    /// <summary>
    /// The same for a container served by the long views (<c>POS_WIDTH</c> 5, or 2^31 - 1 symbols and more), whose heap pyramid is the wide form (0.25 bytes per symbol against 0.13 of the 32-bit form): 100,000,000.
    /// <b>Measured:</b> containers of 5-byte positions of 10^7 and 10^8 symbols (the reference containers re-encoded by the test encoder of S2.7, which gives the same answers as the 4-byte ones) peak at 150.4 and 179.5 MB; the stated n is the largest
    /// measured one. A text of 2^31 symbols or more needs the RMQ section whatever the limit (its heap pyramid alone is 0.5 GB).
    /// </summary>
    public const long MaxHeapPyramidSymbolsWide = 100_000_000;

    // ------------------------------------------------------------------------------------------------------------------------ the sink form

    /// <summary>
    /// The matching statistics of <paramref name="query"/> on the forward strand: one call of <paramref name="sink"/> per query start, in ascending order, with the length and the suffix-array interval (<see cref="IMatchingStatisticsSink"/>).
    /// <b>How a caller bounds the memory:</b> the walk keeps O(1) beyond the sink, so the memory of the answer is what the sink keeps.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct (it may be a ref struct that holds spans the caller owns).</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols (nothing is case-folded; N and the IUPAC letters are ordinary letters).</param>
    /// <param name="sink">Receives one event per query start.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate (see the class remarks); the message names the n, the limit and the remedy.</exception>
    /// <exception cref="InvalidDataException">A container that is damaged where the walk reads it.</exception>
    public static void Stream<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, ref TSink sink)
        where TSink : struct, IMatchingStatisticsSink, allows ref struct
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        Walk(tree.Index, new SpanQuery(query), ref sink);
    }

    /// <summary>
    /// The matching statistics of <paramref name="query"/> on the strands of <paramref name="mode"/>: the forward events (the query as it is), then the reverse events (the reverse complement of the query read on the fly), each by ascending
    /// query start, with the coordinate on the strand searched and the forward coordinate <c>L - (q' + len)</c> (<see cref="StrandMatchingStatistic"/>). A letter of the query without a complement is refused before any matching in a mode that needs
    /// the complement. <b>How a caller bounds the memory:</b> the walk keeps O(1) beyond the sink.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (needed by <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>).</param>
    /// <param name="sink">Receives the events.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching; the message is that of the strand members).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void Stream<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, IStrandMatchingStatisticsSink, allows ref struct
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(alphabet);
        ValidateMode(mode);
        if (mode != StrandMode.Forward) RequireComplements(query, alphabet);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        var adapter = new StrandAdapter<TSink>(sink, query.Length);
        if (mode != StrandMode.Reverse)
        {
            adapter.Strand = Strand.Forward;
            Walk(index, new SpanQuery(query), ref adapter);
        }

        if (mode != StrandMode.Forward)
        {
            adapter.Strand = Strand.Reverse;
            Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);
        }

        sink = adapter.Inner;
    }

    // ------------------------------------------------------------------------------------------------------------------------ the array form: a sink over the one loop

    /// <summary>
    /// Writes <c>ms[i]</c> of the forward strand into <paramref name="lengths"/> (one value per query start), a sink over the one loop (<see cref="Stream{TSink}(EsaSuffixTree, ReadOnlySpan{char}, ref TSink)"/>). <b>How a caller bounds the memory:</b>
    /// the span is the caller's and holds four bytes per query symbol (12 GB for 3 x 10^9 symbols: use a stream and a sink for a query that is not in memory); the walk keeps nothing else.
    /// </summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="lengths">At least <c>query.Length</c> values; the first <c>query.Length</c> are written.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentException">The span is shorter than the query (refused before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void Fill(EsaSuffixTree tree, ReadOnlySpan<char> query, Span<int> lengths)
    {
        ArgumentNullException.ThrowIfNull(tree);
        RequireRoom(query.Length, lengths.Length, nameof(lengths));
        var sink = new Int32LengthSink(lengths);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        Walk(tree.Index, new SpanQuery(query), ref sink);
    }

    /// <summary>
    /// Writes <c>ms[i]</c> of the forward strand into <paramref name="lengths"/> as <see cref="long"/> values (a sink over the one loop). <b>How a caller bounds the memory:</b> the span is the caller's and holds eight bytes per query symbol.
    /// </summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="lengths">At least <c>query.Length</c> values; the first <c>query.Length</c> are written.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentException">The span is shorter than the query (refused before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void Fill(EsaSuffixTree tree, ReadOnlySpan<char> query, Span<long> lengths)
    {
        ArgumentNullException.ThrowIfNull(tree);
        RequireRoom(query.Length, lengths.Length, nameof(lengths));
        var sink = new Int64LengthSink(lengths);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        Walk(tree.Index, new SpanQuery(query), ref sink);
    }

    /// <summary>
    /// Writes the lengths <c>ms[i]</c> and the counts of occurrences of one strand into two spans (a sink over the one loop): <c>counts[i]</c> is <c>hi - lo + 1</c>, 0 when <c>ms[i]</c> is 0. For <see cref="Strand.Reverse"/> the values are
    /// those of the walk over the reverse complement of the query, indexed by the start on that strand. <b>How a caller bounds the memory:</b> the spans are the caller's, eight bytes per query symbol each.
    /// </summary>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="strand">The strand searched.</param>
    /// <param name="alphabet">The alphabet of the complement; needed by <see cref="Strand.Reverse"/>, may be null for <see cref="Strand.Forward"/>.</param>
    /// <param name="lengths">At least <c>query.Length</c> values.</param>
    /// <param name="counts">At least <c>query.Length</c> values.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null, or <paramref name="alphabet"/> is null for the reverse strand.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="strand"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">A span is shorter than the query, or the reverse strand and a letter of the query has no complement (refused by name, before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void Fill(EsaSuffixTree tree, ReadOnlySpan<char> query, Strand strand, StrandAlphabet? alphabet, Span<long> lengths, Span<long> counts)
    {
        ArgumentNullException.ThrowIfNull(tree);
        if (strand is not (Strand.Forward or Strand.Reverse)) throw new ArgumentOutOfRangeException(nameof(strand), strand, "Undefined Strand value.");
        RequireRoom(query.Length, lengths.Length, nameof(lengths));
        RequireRoom(query.Length, counts.Length, nameof(counts));
        if (strand == Strand.Reverse)
        {
            ArgumentNullException.ThrowIfNull(alphabet);
            RequireComplements(query, alphabet);
        }

        var sink = new LengthAndCountSink(lengths, counts);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        if (strand == Strand.Forward) Walk(tree.Index, new SpanQuery(query), ref sink);
        else Walk(tree.Index, new ReverseComplementQuery(query, alphabet!), ref sink);
    }

    // ------------------------------------------------------------------------------------------------------------------------ the positions, lazily

    /// <summary>
    /// Reads the text positions of the occurrences of an interval through the suffix array, a page at a time: the walk never lists positions, the caller asks for as many as its span holds. The positions are in suffix-array order (the order of
    /// <c>Locate</c> of the tree); <paramref name="skip"/> pages over the interval. <b>How a caller bounds the memory:</b> by the size of <paramref name="positions"/>, which is the only buffer.
    /// </summary>
    /// <param name="tree">The tree the interval belongs to.</param>
    /// <param name="lo">The first rank of the interval (at least 1: rank 0 is the empty suffix, which is no position).</param>
    /// <param name="hi">The last rank of the interval (at most n); an interval with <paramref name="hi"/> below <paramref name="lo"/> is empty and writes nothing (the interval of an empty match is <c>[0, -1]</c>).</param>
    /// <param name="skip">The number of occurrences to skip (at least 0).</param>
    /// <param name="positions">Receives the positions; at most <c>positions.Length</c> are written.</param>
    /// <returns>The number of positions written: <c>min(positions.Length, max(0, hi - lo + 1 - skip))</c>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="skip"/> is negative, or a non-empty interval is not inside the ranks <c>1 .. n</c>.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="InvalidDataException">A container whose suffix array holds an entry that is no position.</exception>
    public static int Locate(EsaSuffixTree tree, long lo, long hi, long skip, Span<long> positions)
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (hi < lo) return 0;
        long n = index.TextLength;
        if (lo < 1 || hi > n) throw new ArgumentOutOfRangeException(nameof(lo), $"The interval [{lo}, {hi}] is not inside the ranks 1 .. {n} of the suffix array of a text of {n} symbols.");
        long first = lo + skip;
        if (first > hi || positions.IsEmpty) return 0;
        int count = (int)Math.Min(positions.Length, hi - first + 1);
        SaView sa = index.Sa;
        bool vet = index.IsMapped;
        for (int i = 0; i < count; i++)
        {
            long position = sa[first + i];
            if (vet && (ulong)position >= (ulong)n) throw new InvalidDataException($"the suffix array holds {position} at rank {first + i}, which is no position of a text of {n} symbols: the file is damaged");
            positions[i] = position;
        }

        return count;
    }

    // ------------------------------------------------------------------------------------------------------------------------ the anchors, a sink over the stream

    /// <summary>
    /// The exact-match anchors of <paramref name="query"/> as a sink over the matching statistics (see <see cref="MatchingStatisticsAnchorSink{TSink}"/>): one match per maximal run of matching statistics of at least
    /// <paramref name="minLength"/> at its first peak, ordered by query position; a minimum of 0 or below gives none, as the <c>int</c> member does. The answer equals that of the production anchors (the same text position: the first rank of the
    /// interval of the peak). <b>How a caller bounds the memory:</b> the walk keeps O(1) beyond the sink; the sink is the caller's.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length.</param>
    /// <param name="sink">Receives the anchors.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void FindExactMatchAnchors<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, ref TSink sink)
        where TSink : struct, IMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        if (minLength <= 0 || query.Length == 0) return;
        var anchors = new MatchingStatisticsAnchorSink<TSink>(tree, minLength, sink);
        Walk(tree.Index, new SpanQuery(query), ref anchors);
        anchors.Flush();
        sink = anchors.Inner;
    }

    /// <summary>
    /// The exact-match anchors on the strands of <paramref name="mode"/>: the anchors of the query as it is, then those of its reverse complement (read on the fly), the reverse ones with the coordinate on the strand searched and the forward
    /// coordinate <c>L - (q' + len)</c>. <b>How a caller bounds the memory:</b> the walk keeps O(1) beyond the sink.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree.</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="minLength">The minimum match length.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="sink">Receives the anchors.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of the query has none (refused by name, before any matching).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate.</exception>
    public static void FindExactMatchAnchors<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, IStrandMatchSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(alphabet);
        ValidateMode(mode);
        if (mode != StrandMode.Forward) RequireComplements(query, alphabet);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        if (minLength <= 0 || query.Length == 0) return;
        EsaIndex index = tree.Index;
        var adapter = new StrandAnchorAdapter<TSink>(sink, query.Length);
        if (mode != StrandMode.Reverse)
        {
            adapter.Strand = Strand.Forward;
            var anchors = new MatchingStatisticsAnchorSink<StrandAnchorAdapter<TSink>>(tree, minLength, adapter);
            Walk(index, new SpanQuery(query), ref anchors);
            anchors.Flush();
            adapter = anchors.Inner;
        }

        if (mode != StrandMode.Forward)
        {
            adapter.Strand = Strand.Reverse;
            var anchors = new MatchingStatisticsAnchorSink<StrandAnchorAdapter<TSink>>(tree, minLength, adapter);
            Walk(index, new ReverseComplementQuery(query, alphabet), ref anchors);
            anchors.Flush();
            adapter = anchors.Inner;
        }

        sink = adapter.Inner;
    }

    // ------------------------------------------------------------------------------------------------------------------------ the common parts

    internal static void Walk<TQuery, TSink>(EsaIndex index, TQuery query, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchingStatisticsSink, allows ref struct
    {
        MsLimits.Ensure(index);
        if (MsNavigators.UsesNarrow(index))
        {
            NarrowMsNavigator nav = MsNavigators.Narrow(index);
            MsEngine.Run<NarrowMsNavigator, TQuery, TSink>(ref nav, in query, ref sink);
        }
        else
        {
            LongMsNavigator nav = MsNavigators.Long(index);
            MsEngine.Run<LongMsNavigator, TQuery, TSink>(ref nav, in query, ref sink);
        }
    }

    internal static void ValidateMode(StrandMode mode)
    {
        if (mode is not (StrandMode.Forward or StrandMode.Reverse or StrandMode.Both)) throw new ArgumentOutOfRangeException(nameof(mode), mode, "Undefined StrandMode value.");
    }

    /// <summary>Refuses, by name and before any matching, the first letter of <paramref name="query"/> that <paramref name="alphabet"/> has no complement for (the message of the strand members).</summary>
    internal static void RequireComplements(ReadOnlySpan<char> query, StrandAlphabet alphabet)
    {
        for (int i = 0; i < query.Length; i++)
        {
            if (!alphabet.TryComplement(query[i], out _)) throw new ArgumentException($"The letter '{query[i]}' (U+{(int)query[i]:X4}) at index {i} has no complement in the {alphabet.Name} alphabet.", nameof(query));
        }
    }

    private static void RequireRoom(int queryLength, int spanLength, string parameter)
    {
        if (spanLength < queryLength) throw new ArgumentException($"The span holds {spanLength} values but the query has {queryLength} symbols: ms[] has one value per query start.", parameter);
    }

    /// <summary>Writes the lengths as <see cref="int"/> into a span of the caller.</summary>
    private readonly ref struct Int32LengthSink : IMatchingStatisticsSink
    {
        private readonly Span<int> _target;

        internal Int32LengthSink(Span<int> target) => _target = target;

        public void Add(long queryStart, long length, long lo, long hi) => _target[(int)queryStart] = (int)length;
    }

    /// <summary>Writes the lengths as <see cref="long"/> into a span of the caller.</summary>
    private readonly ref struct Int64LengthSink : IMatchingStatisticsSink
    {
        private readonly Span<long> _target;

        internal Int64LengthSink(Span<long> target) => _target = target;

        public void Add(long queryStart, long length, long lo, long hi) => _target[(int)queryStart] = length;
    }

    /// <summary>Writes the lengths and the counts into two spans of the caller.</summary>
    private readonly ref struct LengthAndCountSink : IMatchingStatisticsSink
    {
        private readonly Span<long> _lengths;
        private readonly Span<long> _counts;

        internal LengthAndCountSink(Span<long> lengths, Span<long> counts)
        {
            _lengths = lengths;
            _counts = counts;
        }

        public void Add(long queryStart, long length, long lo, long hi)
        {
            _lengths[(int)queryStart] = length;
            _counts[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;
        }
    }

    /// <summary>Hands the events of a strand to a strand sink with the coordinate mapping of the reverse strand.</summary>
    private ref struct StrandAdapter<TSink>(TSink inner, long queryLength) : IMatchingStatisticsSink
        where TSink : struct, IStrandMatchingStatisticsSink, allows ref struct
    {
        internal TSink Inner = inner;
        internal Strand Strand;

        public void Add(long queryStart, long length, long lo, long hi)
            => Inner.Add(new StrandMatchingStatistic(Strand, queryStart, Strand == Strand.Forward ? queryStart : queryLength - (queryStart + length), length, lo, hi));
    }

    /// <summary>Hands the anchors of a strand to a strand match sink with the coordinate mapping of the reverse strand.</summary>
    internal struct StrandAnchorAdapter<TSink>(TSink inner, long queryLength) : IMatchSink
        where TSink : struct, IStrandMatchSink
    {
        internal TSink Inner = inner;
        internal Strand Strand;

        public void Add(long textPosition, long queryPosition, long length)
            => Inner.Add(new StrandMatch(Strand, textPosition, queryPosition, checked((int)length), Strand == Strand.Forward ? queryPosition : queryLength - (queryPosition + length)));
    }
}
