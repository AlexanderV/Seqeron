namespace SuffixTree.Esa;

/// <summary>
/// A walk of a query that arrives in chunks (work package S3.3): the 64-bit copies of MEM, MUM, the anchors and the first longest common substring over a query of any length (more than 2^31 - 1 symbols is the point: a
/// <see cref="ReadOnlySpan{T}"/> cannot hold it). <b>How a border is handled: carried state.</b> The stream keeps the whole state of the walk between two calls (the loci, the query start under decision, the symbol before it, the peak of
/// the run of the anchors, the candidates of MUM <see cref="MumUniqueness.Both"/>), so a match that crosses a border is found whole and the matches are those of one call over the concatenation, in the same order. A query start
/// whose match reaches the end of the chunk is <b>undecided</b> (its right end is known only when the next symbol arrives): it is decided by the next chunk or by <see cref="Finish{TSink}"/>. The symbols of a match in flight are
/// <b>not kept</b>: the part of the query inside the current match equals the text at an occurrence of the match string, so the walk reads it from the text; between two calls the stream holds no chunk, whatever the length of a match
/// (memory O(chunk) in the call, O(1) between). MUM <see cref="MumUniqueness.Both"/> emits at <see cref="Finish{TSink}"/> and keeps 24 bytes per reference-unique candidate of the whole query (raise the minimum length to bound
/// it); the other kinds emit as the matches are decided. The reverse strand: create the stream with <see cref="Strand.Reverse"/> and feed the chunks from the last to the first (each is complemented and reversed here); the
/// positions are those on the reverse complement of the query, <c>QueryLength - (position + length)</c> is the forward coordinate. A stream is used by one thread at a time.
/// </summary>
public sealed class MatchStream : IDisposable
{
    private readonly EsaSuffixTree? _tree;
    private readonly IStreamCore _core;
    private readonly StrandAlphabet? _alphabet;
    private readonly Strand _strand;
    private char[] _buffer = [];
    private long _consumed;
    private bool _finished;
    private bool _disposed;

    private MatchStream(EsaSuffixTree? tree, IStreamCore core, Strand strand, StrandAlphabet? alphabet)
    {
        _tree = tree;
        _core = core;
        _strand = strand;
        _alphabet = alphabet;
    }

    /// <summary>The number of query symbols fed so far.</summary>
    public long Consumed => _consumed;

    /// <summary>The number of query symbols that the stream holds between calls: at most the symbol before the query start under decision, whatever the length of the match in flight.</summary>
    public long RetainedSymbols => _core.Retained;

    /// <summary>Starts a stream over <paramref name="tree"/>.</summary>
    /// <param name="tree">The tree (in memory or over a container); every call of the stream registers with its reader gate.</param>
    /// <param name="kind">What to compute.</param>
    /// <param name="minLength">The minimum match length (at least 1 for <see cref="MatchKind.MaximalExact"/> and <see cref="MatchKind.MaximalUnique"/>; below 1 gives no anchors; ignored for <see cref="MatchKind.LongestCommonSubstring"/>).</param>
    /// <param name="uniqueness">For <see cref="MatchKind.MaximalUnique"/>.</param>
    /// <param name="order">For <see cref="MatchKind.MaximalExact"/>: the order within one query start.</param>
    /// <param name="strand">The strand searched; <see cref="Strand.Reverse"/> needs <paramref name="alphabet"/> and chunks fed from the last to the first.</param>
    /// <param name="alphabet">The alphabet of the complement, for the reverse strand.</param>
    /// <param name="queryOffset">Added to every query position handed to the sink (the position of the first symbol fed).</param>
    /// <returns>The stream.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null, or <paramref name="alphabet"/> is null for the reverse strand.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An enum value is not defined, or <paramref name="minLength"/> is below 1 for a kind that needs it.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static MatchStream Create(EsaSuffixTree tree, MatchKind kind, long minLength, MumUniqueness uniqueness = MumUniqueness.Both, MatchOrder order = MatchOrder.TextPosition, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0)
    {
        ArgumentNullException.ThrowIfNull(tree);
        Validate(kind, minLength, uniqueness, order, strand, alphabet);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (WideNavigators.UsesNarrow(index)) return new MatchStream(tree, new StreamCore<EsaNode, NarrowWideNavigator>(WideNavigators.Narrow(index), kind, minLength, uniqueness, order, queryOffset), strand, alphabet);
        return new MatchStream(tree, new StreamCore<EsaNode64, LongWideNavigator>(WideNavigators.Long(index), kind, minLength, uniqueness, order, queryOffset), strand, alphabet);
    }

    /// <summary>The stream over a navigator (the construction that <see cref="Create"/> ends in; a navigator over generated sections is what a test hands in). <paramref name="gate"/>, when not null, is the tree whose reader gate every call registers with.</summary>
    internal static MatchStream CreateOver<TNode, TNav>(TNav navigator, EsaSuffixTree? gate, MatchKind kind, long minLength, MumUniqueness uniqueness, MatchOrder order, Strand strand, StrandAlphabet? alphabet, long queryOffset)
        where TNav : struct, IWideNavigator<TNode>
    {
        Validate(kind, minLength, uniqueness, order, strand, alphabet);
        return new MatchStream(gate, new StreamCore<TNode, TNav>(navigator, kind, minLength, uniqueness, order, queryOffset), strand, alphabet);
    }

    private static void Validate(MatchKind kind, long minLength, MumUniqueness uniqueness, MatchOrder order, Strand strand, StrandAlphabet? alphabet)
    {
        if (kind is not (MatchKind.MaximalExact or MatchKind.MaximalUnique or MatchKind.Anchors or MatchKind.LongestCommonSubstring)) throw new ArgumentOutOfRangeException(nameof(kind), kind, "Undefined MatchKind value.");
        WideMatching.ValidateUniqueness(uniqueness);
        WideMatching.ValidateOrder(order);
        if (strand is not (Strand.Forward or Strand.Reverse)) throw new ArgumentOutOfRangeException(nameof(strand), strand, "Undefined Strand value.");
        if (strand == Strand.Reverse) ArgumentNullException.ThrowIfNull(alphabet);
        if (kind is MatchKind.MaximalExact or MatchKind.MaximalUnique) ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
    }

    /// <summary>Feeds the next chunk of the query and hands the matches that it decides to <paramref name="sink"/>. A call that throws (the sorted buffer of <see cref="MatchOrder.TextPosition"/> is full, a sink that throws) leaves the stream unusable: start a new one.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="chunk">The next symbols (the previous ones for the reverse strand), of any length including 0.</param>
    /// <param name="sink">Receives the matches.</param>
    /// <exception cref="InvalidOperationException">The stream is finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    /// <exception cref="ArgumentException">The reverse strand and a letter of <paramref name="chunk"/> has no complement (refused by name, before the chunk is walked).</exception>
    public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
        where TSink : struct, IMatchSink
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
            if (!_alphabet!.TryReverseComplement(chunk, rc)) throw Refused(chunk, _alphabet);
            _core.Feed(rc, ref sink);
        }

        _consumed += chunk.Length;
    }

    /// <summary>Ends the query: decides the starts that the last chunk left undecided and hands the matches that only the end can decide (MUM <see cref="MumUniqueness.Both"/>, the last run of the anchors, the longest common substring).</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="sink">Receives the matches.</param>
    /// <exception cref="InvalidOperationException">The stream is already finished.</exception>
    /// <exception cref="ObjectDisposedException">The stream or its tree is disposed.</exception>
    public void Finish<TSink>(ref TSink sink)
        where TSink : struct, IMatchSink
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (_finished) throw new InvalidOperationException("the stream is finished");
        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();
        _core.Finish(ref sink);
        _finished = true;
    }

    /// <summary>Releases the stream (idempotent).</summary>
    public void Dispose() => _disposed = true;

    private static ArgumentException Refused(ReadOnlySpan<char> chunk, StrandAlphabet alphabet)
    {
        for (int i = 0; i < chunk.Length; i++)
        {
            if (!alphabet.TryComplement(chunk[i], out _)) return new ArgumentException($"The letter '{chunk[i]}' (U+{(int)chunk[i]:X4}) at index {i} has no complement in the {alphabet.Name} alphabet.", nameof(chunk));
        }

        return new ArgumentException("The chunk cannot be complemented.", nameof(chunk));
    }

    /// <summary>The walks behind a stream, by instantiation of the navigator.</summary>
    private interface IStreamCore
    {
        long Retained { get; }

        void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, IMatchSink;

        void Finish<TSink>(ref TSink sink)
            where TSink : struct, IMatchSink;
    }

    private sealed class StreamCore<TNode, TNav> : IStreamCore
        where TNav : struct, IWideNavigator<TNode>
    {
        private readonly TNav _nav;
        private readonly MatchKind _kind;
        private readonly MemWalk<TNode, TNav>? _mem;
        private readonly MumWalk<TNode, TNav>? _mum;
        private readonly AnchorWalk<TNode, TNav>? _anchors;
        private readonly LcsWalk<TNode, TNav>? _lcs;
        private readonly bool _noAnchors;
        private long _consumed;

        internal StreamCore(TNav nav, MatchKind kind, long minLength, MumUniqueness uniqueness, MatchOrder order, long queryOffset)
        {
            _nav = nav;
            _kind = kind;
            switch (kind)
            {
                case MatchKind.MaximalExact:
                    _mem = new MemWalk<TNode, TNav>(nav, minLength, order, queryOffset);
                    break;
                case MatchKind.MaximalUnique:
                    _mum = new MumWalk<TNode, TNav>(nav, minLength, uniqueness, queryOffset);
                    break;
                case MatchKind.Anchors:
                    _anchors = new AnchorWalk<TNode, TNav>(nav, minLength, queryOffset);
                    _noAnchors = minLength <= 0;
                    break;
                default:
                    _lcs = new LcsWalk<TNode, TNav>(nav, queryOffset);
                    break;
            }
        }

        public long Retained => _consumed > 0 && _kind is MatchKind.MaximalExact or MatchKind.MaximalUnique ? 1 : 0;

        public void Feed<TSink>(ReadOnlySpan<char> chunk, ref TSink sink)
            where TSink : struct, IMatchSink
        {
            var query = new StreamQuery<TNode, TNav>(_nav, chunk, _consumed);
            switch (_kind)
            {
                case MatchKind.MaximalExact:
                    _mem!.Run(ref query, false, ref sink);
                    Check(_mem.NextUnread, query.Length);
                    break;
                case MatchKind.MaximalUnique:
                    _mum!.Run(ref query, false, ref sink);
                    Check(_mum.NextUnread, query.Length);
                    break;
                case MatchKind.Anchors:
                    if (!_noAnchors) _anchors!.Run(ref query, ref sink);
                    break;
                default:
                    _lcs!.Run(ref query);
                    break;
            }

            _consumed += chunk.Length;
        }

        public void Finish<TSink>(ref TSink sink)
            where TSink : struct, IMatchSink
        {
            var query = new StreamQuery<TNode, TNav>(_nav, default, _consumed);
            switch (_kind)
            {
                case MatchKind.MaximalExact:
                    _mem!.Run(ref query, true, ref sink);
                    break;
                case MatchKind.MaximalUnique:
                    _mum!.Run(ref query, true, ref sink);
                    _mum.Finish(ref sink);
                    break;
                case MatchKind.Anchors:
                    if (!_noAnchors) _anchors!.Finish(ref sink);
                    break;
                default:
                    {
                        LcsSummary best = _lcs!.Result;
                        if (best.Length > 0) sink.Add(best.TextPosition, best.QueryStart, best.Length);
                        break;
                    }
            }
        }

        private static void Check(long nextUnread, long end)
        {
            if (nextUnread != end) throw new InvalidOperationException($"the walk stopped at {nextUnread} where the chunk ends at {end}: the chunk must be consumed up to its end");
        }
    }
}
