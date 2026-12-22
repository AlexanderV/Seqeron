namespace SuffixTree.Esa;

/// <summary>
/// The matching statistics of a query that arrives in chunks (work package S3.4): the stream whose state is the locus, so that a query that is not in memory (3 x 10^9 symbols) is walked with O(chunk) memory. <b>How a chunk border is handled:</b>
/// the state carried from one call to the next is the query start under decision, the length of its match so far and the locus of the match (an interval of the suffix array and its depth); a start whose match reaches the end of the chunk is
/// <b>undecided</b> (the next symbol may extend it) and is decided by the next chunk or by <see cref="Finish{TSink}"/>. The suffix link of a locus needs no query symbol (PSI and the pyramid of the LCP array), and the next symbol that the walk reads
/// is always the one at <c>start + length</c>, which is never before the first symbol that has not been read: <b>the stream keeps no symbol of the query between two calls</b>, whatever the length of the match in flight, and holds a few hundred bytes
/// (measured by the tests, not declared). <b>How a caller bounds the memory:</b> by the size of the chunks it feeds (the reverse strand also copies a chunk into a buffer of the size of the largest chunk) and by what its sink keeps. The reverse
/// strand: create the stream with <see cref="Strand.Reverse"/> and feed the chunks from the last to the first (each is complemented and reversed here); the starts are those on the reverse complement of the query and
/// <c>QueryLength - (start + length)</c> is the forward coordinate. A stream is used by one thread at a time.
/// </summary>
public sealed class MatchingStatisticsStream : IDisposable
{
    private readonly EsaSuffixTree? _tree;
    private readonly IStreamCore _core;
    private readonly StrandAlphabet? _alphabet;
    private readonly Strand _strand;
    private char[] _buffer = [];
    private long _consumed;
    private bool _finished;
    private bool _disposed;

    private MatchingStatisticsStream(EsaSuffixTree? tree, IStreamCore core, Strand strand, StrandAlphabet? alphabet)
    {
        _tree = tree;
        _core = core;
        _strand = strand;
        _alphabet = alphabet;
    }

    /// <summary>The number of query symbols fed so far.</summary>
    public long Consumed => _consumed;

    /// <summary>Starts a stream over <paramref name="tree"/>.</summary>
    /// <param name="tree">The tree (in memory or over a container); every call of the stream registers with its reader gate.</param>
    /// <param name="strand">The strand searched; <see cref="Strand.Reverse"/> needs <paramref name="alphabet"/> and chunks fed from the last to the first.</param>
    /// <param name="alphabet">The alphabet of the complement, for the reverse strand (may be null for the forward one).</param>
    /// <param name="queryOffset">Added to every query start handed to the sink (the position of the first symbol fed).</param>
    /// <returns>The stream.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null, or <paramref name="alphabet"/> is null for the reverse strand.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="strand"/> is not a defined value, or <paramref name="queryOffset"/> is negative.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve <c>ms[]</c> within the gate (see <see cref="MatchingStatistics"/>): the message names the n, the limit and the remedy.</exception>
    public static MatchingStatisticsStream Create(EsaSuffixTree tree, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0)
    {
        ArgumentNullException.ThrowIfNull(tree);
        if (strand is not (Strand.Forward or Strand.Reverse)) throw new ArgumentOutOfRangeException(nameof(strand), strand, "Undefined Strand value.");
        if (strand == Strand.Reverse) ArgumentNullException.ThrowIfNull(alphabet);
        ArgumentOutOfRangeException.ThrowIfNegative(queryOffset);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        MsLimits.Ensure(index);
        if (MsNavigators.UsesNarrow(index)) return new MatchingStatisticsStream(tree, new StreamCore<NarrowMsNavigator>(MsNavigators.Narrow(index), queryOffset), strand, alphabet);
        return new MatchingStatisticsStream(tree, new StreamCore<LongMsNavigator>(MsNavigators.Long(index), queryOffset), strand, alphabet);
    }

    /// <summary>The stream over a navigator (the construction that <see cref="Create"/> ends in; a navigator over generated sections is what a test hands in). <paramref name="gate"/>, when not null, is the tree whose reader gate every call registers with.</summary>
    internal static MatchingStatisticsStream CreateOver<TNav>(TNav navigator, EsaSuffixTree? gate, Strand strand, StrandAlphabet? alphabet, long queryOffset)
        where TNav : struct, IMsNavigator
    {
        if (strand is not (Strand.Forward or Strand.Reverse)) throw new ArgumentOutOfRangeException(nameof(strand), strand, "Undefined Strand value.");
        if (strand == Strand.Reverse) ArgumentNullException.ThrowIfNull(alphabet);
        ArgumentOutOfRangeException.ThrowIfNegative(queryOffset);
        return new MatchingStatisticsStream(gate, new StreamCore<TNav>(navigator, queryOffset), strand, alphabet);
    }

    /// <summary>Feeds the next chunk of the query and hands the starts that it decides to <paramref name="sink"/>. A call that throws leaves the stream unusable: start a new one.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="chunk">The next symbols (the previous ones for the reverse strand), of any length including 0.</param>
    /// <param name="sink">Receives the events.</param>
    /// <exception cref="InvalidOperationException">The stream is finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    /// <exception cref="ArgumentException">The reverse strand and a letter of <paramref name="chunk"/> has no complement (refused by name, before the chunk is walked).</exception>
    public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
        where TSink : struct, IMatchingStatisticsSink
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (_finished) throw new InvalidOperationException("the stream is finished");
        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();
        if (chunk.IsEmpty) return;
        if (_strand == Strand.Forward)
        {
            _core.Feed(chunk, ref sink);
        }
        else
        {
            if (_buffer.Length < chunk.Length) _buffer = new char[Math.Max(chunk.Length, _buffer.Length * 2)];
            Span<char> rc = _buffer.AsSpan(0, chunk.Length);
            if (!_alphabet!.TryReverseComplement(chunk, rc)) MatchingStatistics.RequireComplements(chunk, _alphabet);
            _core.Feed(rc, ref sink);
        }

        _consumed += chunk.Length;
    }

    /// <summary>Ends the query: decides the starts that the last chunk left undecided.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="sink">Receives the events.</param>
    /// <exception cref="InvalidOperationException">The stream is already finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    public void Finish<TSink>(ref TSink sink)
        where TSink : struct, IMatchingStatisticsSink
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (_finished) throw new InvalidOperationException("the stream is finished");
        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();
        _core.Finish(ref sink);
        _finished = true;
    }

    /// <summary>Releases the stream (idempotent).</summary>
    public void Dispose() => _disposed = true;

    /// <summary>The walk behind a stream, by instantiation of the navigator.</summary>
    private interface IStreamCore
    {
        void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, IMatchingStatisticsSink;

        void Finish<TSink>(ref TSink sink)
            where TSink : struct, IMatchingStatisticsSink;
    }

    private sealed class StreamCore<TNav> : IStreamCore
        where TNav : struct, IMsNavigator
    {
        private TNav _nav;
        private MsState _state;
        private long _consumed;

        internal StreamCore(TNav nav, long queryOffset)
        {
            _nav = nav;
            _state = MsState.Begin(nav.TextLength, queryOffset);
        }

        public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, IMatchingStatisticsSink
        {
            var query = new ChunkQuery(chunk, _consumed);
            MsEngine.Run(ref _nav, ref _state, ref query, false, ref sink);
            _consumed += chunk.Length;
        }

        public void Finish<TSink>(ref TSink sink)
            where TSink : struct, IMatchingStatisticsSink
        {
            var query = new ChunkQuery(default, _consumed);
            MsEngine.Run(ref _nav, ref _state, ref query, true, ref sink);
        }
    }
}
