namespace SuffixTree.Esa;

/// <summary>
/// The seeds of a query against the text (work package S3.5, ADR-006 section 4, O-S3-5): the supermaximal exact matches (SMEM) of bwa and of Li, from a minimum length, with a minimum and a maximum number of occurrences and the
/// re-seeding of bwa-mem, on the strands of a mode. <b>One walk:</b> the seeds are a sink over the one loop of the matching statistics (<see cref="MatchingStatistics"/>), so there is no second matching engine, no <c>ms[]</c> array and no list
/// of occurrences; positions are read, lazily, by <see cref="MatchingStatistics.Locate"/>. The limits of a container are those of <see cref="MatchingStatistics"/> (<see cref="NotSupportedException"/> by name). The query is a
/// <see cref="ReadOnlySpan{T}"/> of at most 2^31 - 1 symbols per call; a query that is not in memory is fed in chunks to a <see cref="SeedStream"/>.
/// <para><b>Memory.</b> Without re-seeding the finder keeps one number beyond the walk and allocates nothing but what the walk itself allocates. With re-seeding it keeps at most four covering seeds and one entry of 64 bytes for every
/// long seed whose middle the walk has not reached yet (at most half its length of starts later), at most <see cref="MaxPendingReseeds"/> of them: a query that repeats a very long stretch of the text is refused by name beyond that
/// (<see cref="NotSupportedException"/>). The work of a re-seed is a walk of the query around the middle that the seeds which cover it span.</para>
/// </summary>
public static class SeedFinder
{
    /// <summary>The number of occurrences above which a long seed is not re-seeded (bwa's <c>split_width</c>): 10.</summary>
    public const long ReseedSplitWidth = 10;

    /// <summary>The most long seeds whose middle the walk has not reached that re-seeding holds: 65,536 (2^16), 4 MB; a query that needs more is refused by name.</summary>
    public const int MaxPendingReseeds = 1 << 16;

    /// <summary>
    /// The seeds of <paramref name="query"/> on the forward strand, one call of <paramref name="sink"/> per seed (the order is that of <see cref="ISeedSink"/>). <b>How a caller bounds the memory:</b> the finder keeps nothing of the answer, so the
    /// memory of the answer is what the sink keeps.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct (it may be a ref struct that holds spans the caller owns).</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols (nothing is case-folded; N and the IUPAC letters are ordinary letters).</param>
    /// <param name="options">The options.</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> or <paramref name="options"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">The container cannot serve the walk within the gate, or re-seeding needs more than <see cref="MaxPendingReseeds"/> pending middles.</exception>
    /// <exception cref="InvalidDataException">A container that is damaged where the walk reads it.</exception>
    public static void Find<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, SeedOptions options, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(options);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        RunStrand(tree.Index, new SpanQuery(query), options, Strand.Forward, ref sink);
    }

    /// <summary>
    /// The seeds of <paramref name="query"/> on the strands of <paramref name="mode"/>: those of the query as it is, then those of its reverse complement (read on the fly), each in the order of <see cref="ISeedSink"/>, with the coordinate on the
    /// strand searched (<see cref="Seed.ForwardQueryStart"/> maps it to the query). Each strand is searched on its own: a seed of one strand is not dropped because a seed of the other contains it (bwa, whose index holds both strands, does drop
    /// it). A letter of the query without a complement is refused before any matching in a mode that needs the complement. <b>How a caller bounds the memory:</b> as <see cref="Find{TSink}(EsaSuffixTree, ReadOnlySpan{char}, SeedOptions, ref TSink)"/>.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="options">The options.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (needed by <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>).</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/>, <paramref name="options"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching; the message is that of the strand members).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">As the forward call.</exception>
    public static void Find<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> query, SeedOptions options, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentNullException.ThrowIfNull(alphabet);
        MatchingStatistics.ValidateMode(mode);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        EsaIndex index = tree.Index;
        if (mode != StrandMode.Reverse) RunStrand(index, new SpanQuery(query), options, Strand.Forward, ref sink);
        if (mode != StrandMode.Forward) RunStrand(index, new ReverseComplementQuery(query, alphabet), options, Strand.Reverse, ref sink);
    }

    private static void RunStrand<TQuery, TSink>(EsaIndex index, TQuery query, SeedOptions options, Strand strand, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, ISeedSink, allows ref struct
    {
        MsLimits.Ensure(index);
        if (MsNavigators.UsesNarrow(index)) Run(MsNavigators.Narrow(index), index, query, options, strand, ref sink);
        else Run(MsNavigators.Long(index), index, query, options, strand, ref sink);
    }

    /// <summary>The seeds of one strand over a navigator (the construction that <see cref="Find{TSink}(EsaSuffixTree, ReadOnlySpan{char}, SeedOptions, ref TSink)"/> ends in).</summary>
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
