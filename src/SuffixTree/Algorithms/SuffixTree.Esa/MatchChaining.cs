using System.Globalization;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace SuffixTree.Esa;

/// <summary>
/// The clustering of anchors by diagonal, gap and length (work package S3.9, ADR-006 O-S3-6): the <c>mgaps</c> model of MUMmer 3 and 4 (<c>nucmer</c> defaults <c>-c</c> 65, <c>-g</c> 90, <c>-d</c> 0.12, <c>-D</c> 5) without the extension and the alignment of
/// <c>nucmer</c>. The clusters are those that <c>mgaps</c> prints for the same anchors, matches and gap columns included (the overlap of two matches of a cluster is cut off the later one and reported).
/// <para><b>The model.</b> The anchors of one group (a strand of a document) are put in the order of the query (then of the reference), repeats inside one another are dropped and overlapping anchors of one diagonal are merged (<c>Filter_Matches</c>). Two anchors
/// are joined when the gap along the query from the end of the first to the start of the second is at most <c>MaxGap</c> and their diagonals differ by at most <c>max(DiagonalDifference, DiagonalFactor x gap)</c>; the joined anchors form sets (the union-find of <c>mgaps</c>, in its order).
/// In each set the best chain of non-crossing anchors is taken by dynamic programming (<c>Process_Cluster</c>); it is a cluster when the total of its lengths reaches <c>MinClusterLength</c>; its anchors leave the set and the rest is processed again.</para>
/// <para><b>Two models of the reference.</b> <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/> clusters each (strand, document) alone, as a caller that keeps its documents apart expects. <see cref="ClusterPooled(IEnumerable{Anchor}, IReadOnlyList{long}, ChainOptions, CancellationToken)"/>
/// is the model of <c>nucmer</c>: the documents are one reference (a separator between them), the anchors of all documents of a strand are clustered together, so that a chain can run across the border of two documents, and a cluster is cut where its matches pass into the next document.</para>
/// <para><b>Order of the output.</b> The forward strand first, then the reverse strand; the per-document model by the document ascending, the pooled model in the order of <c>mgaps</c>; within a group the clusters are in the order of the roots of the union-find of <c>mgaps</c>, the matches of a cluster by the query.
/// The order of the input does not change the output.</para>
/// <para><b>Memory.</b> A group needs 32 bytes an anchor (the records, the union-find and the member links), a set of joined anchors 73 bytes an anchor (the dynamic program and the matches of the cluster that is handed over), and the grouping 4 bytes an anchor when there
/// is more than one group: <see cref="StateBytes"/>. The streaming forms keep nothing else (the sink keeps what it keeps); a call that does not fit <see cref="ChainOptions.StateBudgetBytes"/> is refused by name before any array is allocated, the size of the largest set excepted
/// (it is known after the clustering of its group, so clusters of earlier groups may have been handed to the sink). The time of a group is quadratic in the largest set, as that of <c>mgaps</c>.</para>
/// </summary>
/// <example>
/// Two anchors on two diagonals that overlap by 8 letters on the reference; the second is cut by the overlap.
/// <code>
/// var anchors = new List&lt;Anchor&gt; { new(0, 100, 0, 50, Strand.Forward), new(0, 142, 45, 50, Strand.Forward) };
/// IReadOnlyList&lt;ChainCluster&gt; clusters = MatchChaining.Cluster(anchors, new ChainOptions(minClusterLength: 100));
/// // clusters[0].Matches[1] is ChainMatch(ReferenceOffset: 150, QueryOffset: 53, Length: 42, Overlap: 8, ReferenceGap: 0, QueryGap: 3)
/// </code>
/// </example>
public static class MatchChaining
{
    /// <summary>The default of <see cref="ChainOptions.StateBudgetBytes"/>: 280,000,000 bytes, which holds a peak of at most 320 MB at 10^7 anchors (two groups of 5 x 10^6, or one group of at most 7,777,777).</summary>
    public const long DefaultStateBudgetBytes = 280_000_000;

    /// <summary>The bytes of an <see cref="Anchor"/> in an array.</summary>
    private static readonly int AnchorBytes = Unsafe.SizeOf<Anchor>();

    /// <summary>
    /// The clusters of the anchors, each (strand, document) alone, materialised.
    /// </summary>
    /// <param name="anchors">The anchors, in any order, duplicates allowed. An array or a list is read in place and must not change during the call; any other enumerable is buffered first (40 bytes an anchor, within the budget; the buffer grows by doubling, so the memory of a lazy enumerable near the budget is up to twice that: pass an array or a list).</param>
    /// <param name="options">The thresholds and the budget.</param>
    /// <param name="cancellationToken">Read before the work, between groups, between clusters and inside the loops of a group.</param>
    /// <returns>The clusters in the order of the output (see the class remarks).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="anchors"/> or <paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentException">An anchor has a length below 1, a negative offset or document, a strand outside the enum, or an offset plus its length above <see cref="long.MaxValue"/>; <see cref="ArgumentException.ParamName"/> is <c>anchors</c> and the message names the index of the anchor and its document. Nothing is handed over.</exception>
    /// <exception cref="NotSupportedException">The state does not fit the budget; the message names the numbers and the way out.</exception>
    /// <exception cref="OperationCanceledException">The token was cancelled.</exception>
    public static IReadOnlyList<ChainCluster> Cluster(IEnumerable<Anchor> anchors, ChainOptions options, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        ArgumentNullException.ThrowIfNull(options);
        var clusters = new List<ChainCluster>();
        var sink = new ListSink(clusters);
        ChainEngine.Run(Read(anchors, options, cancellationToken), null, options, ref sink, cancellationToken);
        return clusters;
    }

    /// <summary>
    /// The clusters of the anchors in the model of <c>nucmer</c>: the documents are one reference, materialised.
    /// </summary>
    /// <param name="anchors">The anchors, as for <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/>; every interval must lie inside its document.</param>
    /// <param name="documentLengths">The length of each document, in the order of the document numbers (0, 1, 2, ...): the document <c>d</c> starts at the sum of the lengths and one separator of the documents before it.</param>
    /// <param name="options">The thresholds and the budget.</param>
    /// <param name="cancellationToken">As for <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/>.</param>
    /// <returns>The clusters in the order of the output, cut at the borders of the documents.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A document length is negative or the pooled length is above <see cref="long.MaxValue"/> (<c>ParamName</c> <c>documentLengths</c>), or an anchor is refused as for <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/> or lies in a document that is not in the lengths or leaves its document.</exception>
    /// <exception cref="NotSupportedException">The state does not fit the budget.</exception>
    /// <exception cref="OperationCanceledException">The token was cancelled.</exception>
    public static IReadOnlyList<ChainCluster> ClusterPooled(IEnumerable<Anchor> anchors, IReadOnlyList<long> documentLengths, ChainOptions options, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        ArgumentNullException.ThrowIfNull(documentLengths);
        ArgumentNullException.ThrowIfNull(options);
        var lengths = new long[documentLengths.Count];
        for (int d = 0; d < lengths.Length; d++) lengths[d] = documentLengths[d];
        long[] starts = PooledStarts(lengths);
        var clusters = new List<ChainCluster>();
        var sink = new ListSink(clusters);
        ChainEngine.Run(Read(anchors, options, cancellationToken), starts, options, ref sink, cancellationToken);
        return clusters;
    }

    /// <summary>The clusters of the anchors, each (strand, document) alone, handed to a sink one by one: no object per cluster and no array of the result.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="anchors">The anchors, in any order.</param>
    /// <param name="options">The thresholds and the budget.</param>
    /// <param name="sink">Receives the clusters in the order of the output; the matches it is given are valid during the call only.</param>
    /// <param name="cancellationToken">As for <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentException">An anchor is refused (see <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/>); nothing has been handed to the sink.</exception>
    /// <exception cref="NotSupportedException">The state does not fit the budget.</exception>
    /// <exception cref="OperationCanceledException">The token was cancelled, or the sink cancelled it.</exception>
    public static void Cluster<TSink>(ReadOnlySpan<Anchor> anchors, ChainOptions options, ref TSink sink, CancellationToken cancellationToken = default)
        where TSink : struct, IChainSink
        => ChainEngine.Run(anchors, null, options, ref sink, cancellationToken);

    /// <summary>The clusters of the anchors in the model of <c>nucmer</c>, handed to a sink one by one.</summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="anchors">The anchors; every interval must lie inside its document.</param>
    /// <param name="documentLengths">The length of each document.</param>
    /// <param name="options">The thresholds and the budget.</param>
    /// <param name="sink">Receives the clusters, cut at the borders of the documents.</param>
    /// <param name="cancellationToken">As for <see cref="Cluster(IEnumerable{Anchor}, ChainOptions, CancellationToken)"/>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentException">As for <see cref="ClusterPooled(IEnumerable{Anchor}, IReadOnlyList{long}, ChainOptions, CancellationToken)"/>; nothing has been handed to the sink.</exception>
    /// <exception cref="NotSupportedException">The state does not fit the budget.</exception>
    /// <exception cref="OperationCanceledException">The token was cancelled, or the sink cancelled it.</exception>
    public static void ClusterPooled<TSink>(ReadOnlySpan<Anchor> anchors, ReadOnlySpan<long> documentLengths, ChainOptions options, ref TSink sink, CancellationToken cancellationToken = default)
        where TSink : struct, IChainSink
        => ChainEngine.Run(anchors, PooledStarts(documentLengths), options, ref sink, cancellationToken);

    /// <summary>
    /// The bytes of state that a call takes beyond the anchors it is given and what the sink keeps while it groups and orders them: <c>max(8 x anchors, 4 x anchors + 32 x largestGroup)</c>. With one group the 4 bytes an anchor of the grouping are not needed, so the figure
    /// is an upper bound there. The dynamic program of a set of <c>k</c> joined anchors takes 80 bytes an anchor more (73, rounded up) on top of the 32 bytes an anchor of the largest group and, with more than one group, the 4 bytes an anchor of the grouping; that is checked
    /// against the budget when the set is known, which is after its group has been ordered.
    /// </summary>
    /// <param name="anchors">The number of anchors, 0 to 2^31 - 1.</param>
    /// <param name="largestGroup">The number of anchors of the largest group (a strand of a document, or a strand in the pooled model), 0 to <paramref name="anchors"/>.</param>
    /// <returns>The bytes.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is outside its range.</exception>
    public static long StateBytes(long anchors, long largestGroup)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(anchors);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(anchors, int.MaxValue);
        ArgumentOutOfRangeException.ThrowIfNegative(largestGroup);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(largestGroup, anchors);
        return Math.Max(8 * anchors, (4 * anchors) + (32 * largestGroup));
    }

    /// <summary>The largest group of anchors that fits a budget: the most <c>k</c> with <c>StateBytes(anchors, k) &lt;= budgetBytes</c>.</summary>
    /// <param name="anchors">The number of anchors, 0 to 2^31 - 1.</param>
    /// <param name="budgetBytes">The budget in bytes, at least 0.</param>
    /// <returns>The size of the largest group, or -1 when even the grouping of <paramref name="anchors"/> does not fit.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is outside its range.</exception>
    public static long MaxGroupAnchors(long anchors, long budgetBytes)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(anchors);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(anchors, int.MaxValue);
        ArgumentOutOfRangeException.ThrowIfNegative(budgetBytes);
        if (8 * anchors > budgetBytes) return -1;
        return Math.Min(anchors, (budgetBytes - (4 * anchors)) / 32);
    }

    /// <summary>The start of each document in the pooled text (a separator after each document) and, at the end, the length of the pooled text.</summary>
    private static long[] PooledStarts(ReadOnlySpan<long> documentLengths)
    {
        var starts = new long[documentLengths.Length + 1];
        long at = 0;
        for (int d = 0; d < documentLengths.Length; d++)
        {
            long length = documentLengths[d];
            if (length < 0) throw new ArgumentException($"The length of the document at index {d.ToString(CultureInfo.InvariantCulture)} is negative.", nameof(documentLengths));
            if (length >= long.MaxValue - at) throw new ArgumentException("The documents with their separators are longer than long.MaxValue letters.", nameof(documentLengths));
            starts[d] = at;
            at += length + 1;
        }

        starts[documentLengths.Length] = at;
        return starts;
    }

    /// <summary>The anchors as a span: an array or a list in place, any other enumerable buffered within the budget.</summary>
    private static ReadOnlySpan<Anchor> Read(IEnumerable<Anchor> anchors, ChainOptions options, CancellationToken cancellationToken)
    {
        if (anchors is Anchor[] array) return array;
        if (anchors is List<Anchor> list) return CollectionsMarshal.AsSpan(list);
        // the count of a collection is a hint, not a promise: it never sizes the buffer above what the budget allows (a refusal by name comes from the loop below, not from an allocation of the size of the hint)
        long room = Math.Min(Array.MaxLength, options.StateBudgetBytes / AnchorBytes);
        var buffer = new List<Anchor>(anchors.TryGetNonEnumeratedCount(out int known) ? (int)Math.Min(known, room) : 0);
        foreach (Anchor anchor in anchors)
        {
            if ((buffer.Count & 0xFFFF) == 0) cancellationToken.ThrowIfCancellationRequested();
            long bytes = ((long)buffer.Count + 1) * AnchorBytes;
            if (buffer.Count >= Array.MaxLength || bytes > options.StateBudgetBytes)
            {
                throw new NotSupportedException(
                    $"The anchors are an enumerable that must be buffered, and {(buffer.Count + 1L).ToString(CultureInfo.InvariantCulture)} anchors need {bytes.ToString(CultureInfo.InvariantCulture)} bytes (40 bytes an anchor), more than the budget of {options.StateBudgetBytes.ToString(CultureInfo.InvariantCulture)} bytes "
                    + "or the largest array. Pass an array or a list of the anchors of one document or of a chunk, or use the span form.");
            }

            buffer.Add(anchor);
        }

        return CollectionsMarshal.AsSpan(buffer);
    }

    /// <summary>The sink of the materialised forms: one <see cref="ChainCluster"/> per cluster.</summary>
    private readonly struct ListSink(List<ChainCluster> into) : IChainSink
    {
        public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches) => into.Add(new ChainCluster(documentId, strand, matches.ToArray()));
    }
}
