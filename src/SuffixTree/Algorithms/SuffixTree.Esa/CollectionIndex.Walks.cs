using System.Runtime.InteropServices;

namespace SuffixTree.Esa;

public sealed partial class CollectionIndex
{
    /// <summary>
    /// The matching statistics of <paramref name="query"/> on the strands of <paramref name="mode"/> over the whole separated text (the walk of <see cref="MatchingStatistics.Stream{TSink}(EsaSuffixTree, ReadOnlySpan{char}, StrandMode, StrandAlphabet, ref TSink)"/>:
    /// a query that holds the separator letter on a strand that is searched is refused by name, so a match never crosses a border and the walk is exact with no filter): one event per query start with the length and the suffix-array interval of its occurrences; <see cref="Locate(in StrandMatchingStatistic, long, Span{CollectionHit})"/> gives
    /// the occurrences their document and offset. <b>Refused by name in a legacy collection.</b> The walk keeps O(1) beyond the sink.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols, <b>without the separator letter on a strand that is searched</b>: the separator letter in <see cref="StrandMode.Forward"/> and <see cref="StrandMode.Both"/>, a letter whose complement is the separator in <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/> (its reverse complement would hold the separator).</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="sink">Receives the events.</param>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none, or <paramref name="query"/> holds the separator letter on a strand that is searched (refused by name, before any matching, in the order: null alphabet, mode, complement, separator; the message names the letter, its index in the query and the strand).</exception>
    /// <exception cref="NotSupportedException">The collection is legacy (the message names <see cref="FastaOptions.Separator"/>), or the container cannot serve <c>ms[]</c> within the gate of <see cref="MatchingStatistics"/>.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public void StreamMatchingStatistics<TSink>(ReadOnlySpan<char> query, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, IStrandMatchingStatisticsSink, allows ref struct
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        CheckQuery(query, mode, alphabet);
        RequireSeparated("The matching statistics per document");
        MatchingStatistics.Stream(_tree, query, mode, alphabet, ref sink);
    }

    /// <summary>The occurrences of a matching statistic as hits: the document and the offset of each, the strand of the event, the strand offset and the length of the match; paged by <paramref name="skip"/> in the order of the suffix array. Refused by name in a legacy collection.</summary>
    /// <param name="statistic">An event of <see cref="StreamMatchingStatistics{TSink}"/> of this index (an empty match has no occurrence).</param>
    /// <param name="skip">The number of occurrences to skip.</param>
    /// <param name="hits">Receives the hits.</param>
    /// <returns>The number of hits written, at most <paramref name="hits"/>.Length.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="skip"/> is negative, or the interval of the event is not inside the ranks of this index.</exception>
    /// <exception cref="NotSupportedException">The collection is legacy.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public int Locate(in StrandMatchingStatistic statistic, long skip, Span<CollectionHit> hits)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        RequireSeparated("Locating a match per document");
        return LocateInterval(statistic.Lo, statistic.Hi, skip, statistic.Strand, statistic.Length, hits);
    }

    /// <summary>The occurrences of a seed as hits (see <see cref="Locate(in StrandMatchingStatistic, long, Span{CollectionHit})"/>); a seed that has more occurrences than the <see cref="SeedOptions.MaxOccurrences"/> of its finder has no positions and writes none. Refused by name in a legacy collection.</summary>
    /// <param name="seed">A seed of the finder of <see cref="CreateSeedFinder"/>.</param>
    /// <param name="skip">The number of occurrences to skip.</param>
    /// <param name="hits">Receives the hits.</param>
    /// <returns>The number of hits written, at most <paramref name="hits"/>.Length.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="skip"/> is negative, or the interval of the seed is not inside the ranks of this index.</exception>
    /// <exception cref="NotSupportedException">The collection is legacy.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public int Locate(in Seed seed, long skip, Span<CollectionHit> hits)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        RequireSeparated("Locating a seed per document");
        return LocateInterval(seed.Lo, seed.Hi, skip, seed.Strand, seed.Length, hits);
    }

    /// <summary>
    /// The maximal exact matches (MEMs) of <paramref name="query"/> against the whole separated text on the strands of <paramref name="mode"/> (the walk of <see cref="StrandSearch"/>), each with its document and offset. A MEM is maximal in the whole text, which for a separated text
    /// is maximal inside its document. <b>Refused by name in a legacy collection.</b>
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols, without the separator letter on a strand that is searched (see <see cref="StreamMatchingStatistics{TSink}"/>).</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <param name="order">The order within one query start.</param>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="order"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none, or <paramref name="query"/> holds the separator letter on a strand that is searched (refused by name, the complement first; the message names the letter, its index and the strand).</exception>
    /// <exception cref="NotSupportedException">The collection is legacy, or a query start has more than <see cref="WideMatching.MaxSortedHitsPerStart"/> matches in <see cref="MatchOrder.TextPosition"/>.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public void FindMaximalExactMatches<TSink>(ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, ref TSink sink, MatchOrder order = MatchOrder.TextPosition)
        where TSink : struct, ICollectionMatchSink
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        WideMatching.ValidateOrder(order);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        CheckQuery(query, mode, alphabet);
        RequireSeparated("The maximal exact matches per document");
        var adapter = new MatchAdapter<TSink>(this, Locator(), sink);
        StrandSearch.FindMaximalExactMatches(_tree, query, minLength, mode, alphabet, ref adapter, order);
        sink = adapter.Inner;
    }

    /// <summary>
    /// The maximal unique matches (MUMs) of <paramref name="query"/> against the whole separated text on the strands of <paramref name="mode"/>, each with its document and offset. <b>A MUM is unique in the whole collection</b> (once in the text, and for
    /// <see cref="MumUniqueness.Both"/> once in the query of the strand searched), not within its document. <b>Refused by name in a legacy collection.</b>
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols, without the separator letter on a strand that is searched (see <see cref="StreamMatchingStatistics{TSink}"/>).</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="uniqueness">Once in the text and once in the query, or once in the text.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="uniqueness"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none, or <paramref name="query"/> holds the separator letter on a strand that is searched (refused by name, the complement first; the message names the letter, its index and the strand).</exception>
    /// <exception cref="NotSupportedException">The collection is legacy.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public void FindMaximalUniqueMatches<TSink>(ReadOnlySpan<char> query, long minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness uniqueness, ref TSink sink)
        where TSink : struct, ICollectionMatchSink
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        WideMatching.ValidateUniqueness(uniqueness);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        CheckQuery(query, mode, alphabet);
        RequireSeparated("The maximal unique matches per document");
        var adapter = new MatchAdapter<TSink>(this, Locator(), sink);
        StrandSearch.FindMaximalUniqueMatches(_tree, query, minLength, mode, alphabet, uniqueness, ref adapter);
        sink = adapter.Inner;
    }

    /// <summary>
    /// A finder of the supermaximal exact matches (SMEM seeds) of queries against the whole separated text (<see cref="CollectionSeedFinder"/>: the finder of S3.5, <see cref="SeedFinder"/>, behind the refusal of a query that holds the separator letter on a strand that is searched, by name, as the walks of this class);
    /// <see cref="Locate(in Seed, long, Span{CollectionHit})"/> gives the occurrences of a seed their document and offset. <b>Refused by name in a legacy collection.</b>
    /// </summary>
    /// <param name="options">The options of the finder.</param>
    /// <returns>The finder, one object for the tree and the options, safe for concurrent use.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="NotSupportedException">The collection is legacy, or the container cannot serve the walk within the gate of <see cref="MatchingStatistics"/>.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public CollectionSeedFinder CreateSeedFinder(SeedOptions options)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        ArgumentNullException.ThrowIfNull(options);
        RequireSeparated("The seeds per document");
        return new CollectionSeedFinder(this, _tree, new SeedFinder(_tree, options));
    }

    private int LocateInterval(long lo, long hi, long skip, Strand strand, long length, Span<CollectionHit> hits)
    {
        if (hi < lo || hits.IsEmpty) return 0;
        int total = 0;
        while (total < hits.Length)
        {
            Span<CollectionHit> rest = hits[total..];
            int take = Math.Min(rest.Length, ChunkHits);
            Span<long> positions = MemoryMarshal.Cast<CollectionHit, long>(rest[..take])[..take];
            int got = MatchingStatistics.Locate(_tree, lo, hi, skip + total, positions);
            if (got > 0) Widen(positions[..got], rest[..got], strand, length);
            total += got;
            if (got < take) break;
        }

        return total;
    }

    /// <summary>Hands the matches of a strand to a collection sink with the document and the offset of the text interval.</summary>
    private struct MatchAdapter<TSink>(CollectionIndex owner, DocumentLocator? locator, TSink inner) : IStrandMatchSink
        where TSink : struct, ICollectionMatchSink
    {
        internal TSink Inner = inner;

        public void Add(in StrandMatch match)
        {
            long document = owner.DocumentOf(match.TextStart, locator, out long offset, out _);
            Inner.Add(new CollectionMatch(match.Strand, document, offset, match.QueryStart, match.ForwardQueryStart, match.Length));
        }
    }
}
