namespace SuffixTree.Esa;

/// <summary>
/// The seeds of queries against the text of a tree (work package S3.5, ADR-006 section 4, O-S3-5): the supermaximal exact matches (SMEM) of bwa and of Li, from a minimum length, with a minimum and a maximum number of occurrences and the
/// re-seeding of bwa-mem, on the strands of a mode. <b>One walk:</b> the seeds are a sink over the one loop of the matching statistics (<see cref="MatchingStatistics"/>), so there is no second matching engine, no <c>ms[]</c> array and no list
/// of occurrences; positions are read, lazily, by <see cref="MatchingStatistics.Locate"/>. A query is a <see cref="ReadOnlySpan{T}"/> of at most 2^31 - 1 symbols per call; a query that is not in memory is fed in chunks to a
/// <see cref="SeedStream"/>.
/// <para><b>One finder per tree and options:</b> the constructor prepares the walk once (it checks the limits of a container, those of <see cref="MatchingStatistics"/>, and builds what the walk reads), so that a call costs the walk of its
/// query and nothing else: <b>it allocates no memory</b>, over a tree in memory or over a container (a reader of millions of short reads does not grow the heap). A finder is immutable and safe for concurrent use; a call registers with the
/// reader gate of the tree, so a disposed tree is refused.</para>
/// <para><b>Memory.</b> Without re-seeding the finder keeps one number beyond the walk. With re-seeding it keeps at most four covering seeds and one entry of 64 bytes for every long seed whose middle the walk has not reached yet (at most half
/// its length of starts later); the first two entries are on the stack, more go to the heap, at most <see cref="MaxPendingReseeds"/> of them: a query that repeats a very long stretch of the text is refused by name beyond that
/// (<see cref="NotSupportedException"/>). The work of a re-seed is a walk of the query around the middle that the seeds which cover it span.</para>
/// </summary>
public sealed class SeedFinder
{
    /// <summary>The number of occurrences above which a long seed is not re-seeded (bwa's <c>split_width</c>): 10.</summary>
    public const long ReseedSplitWidth = 10;

    /// <summary>The most long seeds whose middle the walk has not reached that re-seeding holds: 65,536 (2^16), 4 MB; a query that needs more is refused by name.</summary>
    public const int MaxPendingReseeds = 1 << 16;

    private readonly EsaSuffixTree _tree;
    private readonly EsaIndex _index;
    private readonly bool _narrow;
    private readonly NarrowMsNavigator _narrowWalk;
    private readonly LongMsNavigator _longWalk;

    /// <summary>A finder of the seeds of queries against the text of <paramref name="tree"/> with <paramref name="options"/>.</summary>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="options">The options.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="options"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve the walk within the gate (see <see cref="MatchingStatistics"/>): the message names the n, the limit and the remedy.</exception>
    public SeedFinder(EsaSuffixTree tree, SeedOptions options)
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(options);
        _tree = tree;
        Options = options;
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        _index = tree.Index;
        MsLimits.Ensure(_index);
        _narrow = MsNavigators.UsesNarrow(_index);
        if (_narrow) _narrowWalk = MsNavigators.Narrow(_index);
        else _longWalk = MsNavigators.Long(_index);
    }

    /// <summary>The options of the finder.</summary>
    public SeedOptions Options { get; }

    /// <summary>
    /// The seeds of <paramref name="query"/> on the forward strand, one call of <paramref name="sink"/> per seed (the order is that of <see cref="ISeedSink"/>). <b>How a caller bounds the memory:</b> the finder keeps nothing of the answer, so the
    /// memory of the answer is what the sink keeps.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct (it may be a ref struct that holds spans the caller owns).</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols (nothing is case-folded; N and the IUPAC letters are ordinary letters).</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">Re-seeding needs more than <see cref="MaxPendingReseeds"/> pending middles.</exception>
    /// <exception cref="InvalidDataException">A container that is damaged where the walk reads it.</exception>
    public void Find<TSink>(ReadOnlySpan<char> query, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        RunStrand(new SpanQuery(query), Strand.Forward, ref sink);
    }

    /// <summary>
    /// The seeds of <paramref name="query"/> on the strands of <paramref name="mode"/>: those of the query as it is, then those of its reverse complement (read on the fly), each in the order of <see cref="ISeedSink"/>, with the coordinate on the
    /// strand searched (<see cref="Seed.ForwardQueryStart"/> maps it to the query). Each strand is searched on its own: a seed of one strand is not dropped because a seed of the other contains it (bwa, whose index holds both strands, does drop
    /// it). A letter of the query without a complement is refused before any matching in a mode that needs the complement. <b>How a caller bounds the memory:</b> as <see cref="Find{TSink}(ReadOnlySpan{char}, ref TSink)"/>.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (needed by <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>).</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching; the message is that of the strand members).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">As the forward call.</exception>
    public void Find<TSink>(ReadOnlySpan<char> query, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        ArgumentNullException.ThrowIfNull(alphabet);
        MatchingStatistics.ValidateMode(mode);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        if (mode != StrandMode.Reverse) RunStrand(new SpanQuery(query), Strand.Forward, ref sink);
        if (mode != StrandMode.Forward) RunStrand(new ReverseComplementQuery(query, alphabet), Strand.Reverse, ref sink);
    }

    private void RunStrand<TQuery, TSink>(TQuery query, Strand strand, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, ISeedSink, allows ref struct
    {
        if (_narrow) Run(_narrowWalk, _index, query, Options, strand, ref sink);
        else Run(_longWalk, _index, query, Options, strand, ref sink);
    }

    /// <summary>The seeds of one strand over a navigator (the construction that <see cref="Find{TSink}(ReadOnlySpan{char}, ref TSink)"/> ends in).</summary>
    internal static void Run<TNav, TQuery, TSink>(TNav navigator, EsaIndex index, TQuery query, SeedOptions options, Strand strand, ref TSink sink)
        where TNav : struct, IMsNavigator
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, ISeedSink, allows ref struct
    {
        var walk = new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences);
        var rule = new RuleSink<TNav, TSink>(new SeedState(options, strand), navigator, index, sink);
        MsEngine.Run(ref walk, in query, ref rule);
        sink = rule.User;
    }

    /// <summary>The events of the walk handed to the seed rule, with the state of the strand.</summary>
    private ref struct RuleSink<TNav, TSink>(SeedState state, TNav navigator, EsaIndex index, TSink user) : IMatchingStatisticsSink
        where TNav : struct, IMsNavigator
        where TSink : struct, ISeedSink, allows ref struct
    {
        private readonly TNav _navigator = navigator;
        private SeedState _state = state;

        internal TSink User = user;

        public void Add(long queryStart, long length, long lo, long hi) => SeedRule.Step(ref _state, in _navigator, index, queryStart, length, lo, hi, ref User);
    }
}
