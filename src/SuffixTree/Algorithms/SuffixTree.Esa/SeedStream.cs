namespace SuffixTree.Esa;

/// <summary>
/// The seeds of a query that arrives in chunks (work package S3.5): the stream of the matching statistics (<see cref="MatchingStatisticsStream"/>) with the seed rule over its events, so that a query that is not in memory is seeded with
/// O(chunk) memory and the answer is that of one call, seed for seed and in the same order, re-seeding included (the letters that a re-seed needs are read from the text, never kept). <b>How a caller bounds the memory:</b> by the size of
/// the chunks it feeds (the reverse strand also copies a chunk into a buffer of the size of the largest chunk) and by what its sink keeps; beyond that the stream holds a few hundred bytes without re-seeding, and with it one entry of
/// 64 bytes per long seed whose middle the walk has not reached, at most <see cref="SeedFinder.MaxPendingReseeds"/>. The reverse strand: create the stream with <see cref="Strand.Reverse"/> and feed the chunks from the last to the
/// first. A stream is used by one thread at a time; a call that throws leaves it unusable: start a new one.
/// </summary>
public sealed class SeedStream : IDisposable
{
    private readonly ICore _core;

    private SeedStream(ICore core) => _core = core;

    /// <summary>The number of query symbols fed so far.</summary>
    public long Consumed => _core.Walk.Consumed;

    /// <summary>Starts a stream over <paramref name="tree"/>.</summary>
    /// <param name="tree">The tree (in memory or over a container); every call of the stream registers with its reader gate.</param>
    /// <param name="options">The options of the seeds.</param>
    /// <param name="strand">The strand searched; <see cref="Strand.Reverse"/> needs <paramref name="alphabet"/> and chunks fed from the last to the first.</param>
    /// <param name="alphabet">The alphabet of the complement, for the reverse strand (may be null for the forward one).</param>
    /// <param name="queryOffset">Added to every query start handed to the sink.</param>
    /// <returns>The stream.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="options"/> is null, or <paramref name="alphabet"/> is null for the reverse strand.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="strand"/> is not a defined value, or <paramref name="queryOffset"/> is negative.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve the walk within the gate (see <see cref="MatchingStatistics"/>).</exception>
    public static SeedStream Create(EsaSuffixTree tree, SeedOptions options, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0)
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(options);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        MsLimits.Ensure(index);
        if (MsNavigators.UsesNarrow(index)) return new SeedStream(new Core<NarrowMsNavigator>(tree, MsNavigators.Narrow(index), options, strand, alphabet, queryOffset));
        return new SeedStream(new Core<LongMsNavigator>(tree, MsNavigators.Long(index), options, strand, alphabet, queryOffset));
    }

    /// <summary>Feeds the next chunk of the query and hands the seeds that it decides to <paramref name="sink"/>.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="chunk">The next symbols (the previous ones for the reverse strand), of any length including 0.</param>
    /// <param name="sink">Receives the seeds; how a caller bounds the memory of the answer is in <see cref="ISeedSink"/>.</param>
    /// <exception cref="InvalidOperationException">The stream is finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    /// <exception cref="ArgumentException">The reverse strand and a letter of <paramref name="chunk"/> has no complement (refused by name, before the chunk is walked).</exception>
    /// <exception cref="NotSupportedException">Re-seeding needs more than <see cref="SeedFinder.MaxPendingReseeds"/> pending middles.</exception>
    public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
        where TSink : struct, ISeedSink
        => _core.Feed(chunk, ref sink);

    /// <summary>Ends the query: decides the starts that the last chunk left undecided.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="sink">Receives the seeds; how a caller bounds the memory of the answer is in <see cref="ISeedSink"/>.</param>
    /// <exception cref="InvalidOperationException">The stream is already finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    /// <exception cref="NotSupportedException">As <see cref="Feed{TSink}"/>.</exception>
    public void Finish<TSink>(ref TSink sink)
        where TSink : struct, ISeedSink
        => _core.Finish(ref sink);

    /// <summary>Releases the stream (idempotent).</summary>
    public void Dispose() => _core.Walk.Dispose();

    /// <summary>The stream behind, by instantiation of the navigator.</summary>
    private interface ICore
    {
        MatchingStatisticsStream Walk { get; }

        void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, ISeedSink;

        void Finish<TSink>(ref TSink sink)
            where TSink : struct, ISeedSink;
    }

    private sealed class Core<TNav> : ICore
        where TNav : struct, IMsNavigator
    {
        private readonly EsaIndex _index;
        private readonly TNav _navigator;
        private SeedState _state;

        internal Core(EsaSuffixTree tree, TNav navigator, SeedOptions options, Strand strand, StrandAlphabet? alphabet, long queryOffset)
        {
            _index = tree.Index;
            _navigator = navigator;
            _state = new SeedState(options, strand);
            Walk = MatchingStatisticsStream.CreateOver(new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences), tree, strand, alphabet, queryOffset);
        }

        public MatchingStatisticsStream Walk { get; }

        public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, ISeedSink
        {
            var rule = new RuleSink<TSink>(this, sink);
            Walk.Feed(chunk, ref rule);
            sink = rule.User;
        }

        public void Finish<TSink>(ref TSink sink)
            where TSink : struct, ISeedSink
        {
            var rule = new RuleSink<TSink>(this, sink);
            Walk.Finish(ref rule);
            sink = rule.User;
        }

        /// <summary>The events of the walk handed to the seed rule over the state of the stream (the walk holds the reader gate of the tree while it runs).</summary>
        private struct RuleSink<TSink>(Core<TNav> core, TSink user) : IMatchingStatisticsSink
            where TSink : struct, ISeedSink
        {
            internal TSink User = user;

            public void Add(long queryStart, long length, long lo, long hi) => SeedRule.Step(ref core._state, in core._navigator, core._index, queryStart, length, lo, hi, ref User);
        }
    }
}
