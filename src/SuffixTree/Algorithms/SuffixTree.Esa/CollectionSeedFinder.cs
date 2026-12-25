namespace SuffixTree.Esa;

/// <summary>
/// The finder of the supermaximal exact matches (SMEM seeds) of a separated collection (work package S3.7, the round of the separator letter): the <see cref="SeedFinder"/> of S3.5 over the tree of the collection behind the check that the walks of <see cref="CollectionIndex"/> make, <b>a query that holds the
/// separator letter on a strand that is searched is refused by name</b> (the query itself on the forward strand, a query letter whose complement is the separator on the reverse strand, so that no seed lies across a border), and nothing else is changed: the options, the strands, the sinks, the seeds and the allocation of
/// <see cref="SeedFinder"/> are those of S3.5, and <see cref="CollectionIndex.Locate(in Seed, long, Span{CollectionHit})"/> gives the occurrences of a seed their document and offset. One finder is immutable and safe for concurrent use; a call registers with the reader gate of the tree, so a disposed tree
/// is refused before any argument is.
/// </summary>
public sealed class CollectionSeedFinder
{
    private readonly CollectionIndex _owner;
    private readonly EsaSuffixTree _tree;
    private readonly SeedFinder _inner;

    internal CollectionSeedFinder(CollectionIndex owner, EsaSuffixTree tree, SeedFinder inner)
    {
        _owner = owner;
        _tree = tree;
        _inner = inner;
    }

    /// <summary>The options of the finder.</summary>
    public SeedOptions Options => _inner.Options;

    /// <summary>
    /// The seeds of <paramref name="query"/> on the forward strand, one call of <paramref name="sink"/> per seed (<see cref="SeedFinder.Find{TSink}(ReadOnlySpan{char}, ref TSink)"/>); a query that holds the separator letter is refused by name before any matching.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct (it may be a ref struct that holds spans the caller owns).</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols, without the separator letter of the collection.</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ArgumentException"><paramref name="query"/> holds the separator letter (the message names the letter, its index in the query and the forward strand).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">Re-seeding needs more than <see cref="SeedFinder.MaxPendingReseeds"/> pending middles.</exception>
    /// <exception cref="InvalidDataException">A container that is damaged where the walk reads it.</exception>
    public void Find<TSink>(ReadOnlySpan<char> query, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        _owner.CheckForwardQuery(query);
        _inner.Find(query, ref sink);
    }

    /// <summary>
    /// The seeds of <paramref name="query"/> on the strands of <paramref name="mode"/> (<see cref="SeedFinder.Find{TSink}(ReadOnlySpan{char}, StrandMode, StrandAlphabet, ref TSink)"/>), after the checks of the arguments in the order of the walks of the collection: a null alphabet, the mode, a letter of the query that has no complement
    /// in a mode that needs it, then <b>the separator letter on a strand that is searched</b> (<paramref name="query"/> itself in <see cref="StrandMode.Forward"/> and <see cref="StrandMode.Both"/>, a letter whose complement is the separator in <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>).
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="query">The query, at most 2^31 - 1 symbols, without the separator letter on a strand that is searched.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (needed by <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>).</param>
    /// <param name="sink">Receives the seeds.</param>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none, or <paramref name="query"/> holds the separator letter on a strand that is searched (the message names the letter, its index in the query and the strand).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="NotSupportedException">As the forward call.</exception>
    public void Find<TSink>(ReadOnlySpan<char> query, StrandMode mode, StrandAlphabet alphabet, ref TSink sink)
        where TSink : struct, ISeedSink, allows ref struct
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CollectionIndex.CheckCall(mode, alphabet);
        if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);
        _owner.CheckQuery(query, mode, alphabet);
        _inner.Find(query, mode, alphabet, ref sink);
    }
}
