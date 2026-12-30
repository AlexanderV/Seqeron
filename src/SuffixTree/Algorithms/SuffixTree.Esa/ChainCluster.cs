using System.Collections.ObjectModel;

namespace SuffixTree.Esa;

/// <summary>
/// One match of a cluster as <c>mgaps</c> reports it (work package S3.9): its start and length <b>after</b> the overlap with the previous match of the cluster is cut off, the number of letters that were cut, and the gaps to the previous match.
/// The length after the cut is at least 1: a match joins a chain only when its length exceeds its overlap with the previous match of the chain, so <c>mgaps</c> never prints an empty match.
/// </summary>
/// <param name="ReferenceOffset">The start in the document, after the cut.</param>
/// <param name="QueryOffset">The start in the query on the strand searched, after the cut.</param>
/// <param name="Length">The length after the cut.</param>
/// <param name="Overlap">The number of letters cut off the start of the match: its overlap with the previous match of the cluster in the larger of the two coordinates (0 for the first match of a cluster and for a match that does not overlap).</param>
/// <param name="ReferenceGap">The distance in the document from the end of the previous match to the start of this one (0 for the first match of a cluster).</param>
/// <param name="QueryGap">The distance in the query from the end of the previous match to the start of this one (0 for the first match of a cluster).</param>
public readonly record struct ChainMatch(long ReferenceOffset, long QueryOffset, long Length, long Overlap, long ReferenceGap, long QueryGap);

/// <summary>
/// Receives the clusters of <see cref="MatchChaining.Cluster{TSink}(ReadOnlySpan{Anchor}, ChainOptions, ref TSink, CancellationToken)"/> and of <see cref="MatchChaining.ClusterPooled{TSink}(ReadOnlySpan{Anchor}, ReadOnlySpan{long}, ChainOptions, ref TSink, CancellationToken)"/>
/// (work package S3.9): a struct sink, called once per cluster, in the order of the output. The memory is what the sink keeps.
/// </summary>
public interface IChainSink
{
    /// <summary>One cluster.</summary>
    /// <param name="documentId">The document of the cluster.</param>
    /// <param name="strand">The strand of the query of the cluster.</param>
    /// <param name="matches">The matches of the cluster in the order of <c>mgaps</c> (by the query). <b>The span is valid during the call only</b>: it is a buffer that the next cluster reuses, so a sink that keeps the matches copies them.</param>
    void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches);
}

/// <summary>
/// A cluster of anchors as <c>mgaps</c> reports it (work package S3.9, ADR-006 O-S3-6): the matches in order, and the extents. An instance is immutable.
/// </summary>
public sealed class ChainCluster
{
    private readonly ReadOnlyCollection<ChainMatch> _matches;

    internal ChainCluster(long documentId, Strand strand, ChainMatch[] matches)
    {
        DocumentId = documentId;
        Strand = strand;
        _matches = new ReadOnlyCollection<ChainMatch>(matches);
        long referenceStart = long.MaxValue, referenceEnd = long.MinValue, queryStart = long.MaxValue, queryEnd = long.MinValue, length = 0;
        foreach (ChainMatch m in matches)
        {
            referenceStart = Math.Min(referenceStart, m.ReferenceOffset);
            referenceEnd = Math.Max(referenceEnd, m.ReferenceOffset + m.Length);
            queryStart = Math.Min(queryStart, m.QueryOffset);
            queryEnd = Math.Max(queryEnd, m.QueryOffset + m.Length);
            length += m.Length;
        }

        ReferenceStart = referenceStart;
        ReferenceEnd = referenceEnd;
        QueryStart = queryStart;
        QueryEnd = queryEnd;
        Length = length;
    }

    /// <summary>The document of the cluster.</summary>
    public long DocumentId { get; }

    /// <summary>The strand of the query of the cluster.</summary>
    public Strand Strand { get; }

    /// <summary>The matches, by the query, with their overlaps cut off. The list cannot be changed.</summary>
    public IReadOnlyList<ChainMatch> Matches => _matches;

    /// <summary>The first offset of the cluster in its document: the least start of its matches.</summary>
    public long ReferenceStart { get; }

    /// <summary>The offset in the document after the last letter of the cluster (exclusive): the largest end of its matches.</summary>
    public long ReferenceEnd { get; }

    /// <summary>The first offset of the cluster in the query on the strand searched.</summary>
    public long QueryStart { get; }

    /// <summary>The offset in the query on the strand searched after the last letter of the cluster (exclusive).</summary>
    public long QueryEnd { get; }

    /// <summary>The sum of the lengths of the matches after the cut (<c>mgaps</c> prints these lengths).</summary>
    public long Length { get; }

    /// <summary>The first offset of the cluster in the query as it is: <see cref="QueryStart"/> for a forward cluster, <c>L - </c><see cref="QueryEnd"/> for a reverse one.</summary>
    /// <param name="queryLength">The length <c>L</c> of the query, at least <see cref="QueryEnd"/>.</param>
    /// <returns>The forward coordinate of the first letter of the cluster.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="queryLength"/> is below <see cref="QueryEnd"/>.</exception>
    public long ForwardQueryStart(long queryLength)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(queryLength, QueryEnd);
        return Strand == Strand.Reverse ? queryLength - QueryEnd : QueryStart;
    }

    /// <summary>The offset in the query as it is after the last letter of the cluster (exclusive): <see cref="QueryEnd"/> for a forward cluster, <c>L - </c><see cref="QueryStart"/> for a reverse one.</summary>
    /// <param name="queryLength">The length <c>L</c> of the query, at least <see cref="QueryEnd"/>.</param>
    /// <returns>The forward coordinate after the last letter of the cluster.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="queryLength"/> is below <see cref="QueryEnd"/>.</exception>
    public long ForwardQueryEnd(long queryLength)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(queryLength, QueryEnd);
        return Strand == Strand.Reverse ? queryLength - QueryStart : QueryEnd;
    }
}
