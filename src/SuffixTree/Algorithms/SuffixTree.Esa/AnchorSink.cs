namespace SuffixTree.Esa;

/// <summary>
/// A sink for the matches of <see cref="CollectionIndex.FindMaximalExactMatches{TSink}"/> and <see cref="CollectionIndex.FindMaximalUniqueMatches{TSink}"/> that turns each into an <see cref="Anchor"/> and adds it to a collection of the caller
/// (work package S3.9): the pipeline <c>walk, then <see cref="MatchChaining"/></c> without a conversion of the caller's own. The memory is what the collection keeps (40 bytes an anchor).
/// </summary>
public readonly struct AnchorSink : ICollectionMatchSink
{
    private readonly ICollection<Anchor> _anchors;

    /// <summary>A sink that adds to <paramref name="anchors"/>.</summary>
    /// <param name="anchors">The collection that receives the anchors, in the order of the walk.</param>
    /// <exception cref="ArgumentNullException"><paramref name="anchors"/> is null.</exception>
    public AnchorSink(ICollection<Anchor> anchors)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        _anchors = anchors;
    }

    /// <summary>The collection that receives the anchors.</summary>
    public ICollection<Anchor> Anchors => _anchors;

    /// <inheritdoc />
    public void Add(in CollectionMatch match) => _anchors.Add(Anchor.Of(match));
}
