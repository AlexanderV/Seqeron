using System.Globalization;
using System.Runtime.InteropServices;

namespace SuffixTree.Esa;

/// <summary>One anchor in the clusterer: the start in the reference (in the pooled text for the pooled model), the start in the query and the length. 24 bytes.</summary>
[StructLayout(LayoutKind.Sequential)]
internal struct ChainRec
{
    internal long Start1;
    internal long Start2;
    internal long Len;
}

/// <summary>The order of <c>mgaps</c>: by the query start, then by the reference start; the length decides between equal pairs so that the order is total (an equal pair merges into the longer match, so the choice cannot change a result).</summary>
internal readonly struct ChainRecOrder : IComparer<ChainRec>
{
    /// <inheritdoc />
    public int Compare(ChainRec x, ChainRec y)
    {
        if (x.Start2 != y.Start2) return x.Start2 < y.Start2 ? -1 : 1;
        if (x.Start1 != y.Start1) return x.Start1 < y.Start1 ? -1 : 1;
        return x.Len.CompareTo(y.Len);
    }
}

/// <summary>
/// The clusterer of one call (work package S3.9): the arrays of the largest group are allocated once and reused by every group, so that the state is that of <see cref="MatchChaining.StateBytes"/>: 24 + 4 + 4 bytes an anchor of the largest group
/// (the records, the union-find, the member links) and 73 bytes an anchor of the largest cluster (the member list, scores, overlaps, links, flags and the matches of the cluster that is handed to the sink).
/// The code of this class is the port of the three phases of <c>mgaps</c> (<c>Filter_Matches</c>, <c>Cluster_each</c>, <c>Process_Cluster</c>) over records instead of objects; the three files of the class are the phases.
/// </summary>
internal sealed partial class ChainEngine
{
    /// <summary>The bytes of the clusterer's own scratch per anchor of the largest cluster: the member list (4), the scores (8), the overlaps (8), the links (4), the flags (1) and the matches (48).</summary>
    internal const long ScratchBytesPerMember = 73;

    /// <summary>The bytes that the state formula charges per anchor of the largest cluster (73 rounded up).</summary>
    internal const long ClusterBytesPerMember = 80;

    private readonly long _minCluster;
    private readonly long _maxGap;
    private readonly long _diagonalDifference;
    private readonly double _diagonalFactor;
    private readonly long _budget;
    private readonly long _anchors;
    private readonly long _largestGroup;
    private readonly int _groups;
    private readonly long[]? _starts;
    private readonly CancellationToken _cancellation;
    private readonly ChainRec[] _recs;
    private readonly int[] _uf;
    private readonly int[] _next;

    private ChainEngine(ChainOptions options, long anchors, int groups, int largestGroup, long[]? starts, CancellationToken cancellationToken)
    {
        _minCluster = options.MinClusterLength;
        _maxGap = options.MaxGap;
        _diagonalDifference = options.DiagonalDifference;
        _diagonalFactor = options.DiagonalFactor;
        _budget = options.StateBudgetBytes;
        _anchors = anchors;
        _largestGroup = largestGroup;
        _groups = groups;
        _starts = starts;
        _cancellation = cancellationToken;
        _recs = new ChainRec[largestGroup];
        _uf = new int[largestGroup];
        _next = new int[largestGroup];
    }

    private static string Number(long value) => value.ToString(CultureInfo.InvariantCulture);

    /// <summary>The check of the budget on the grouping: before any array of the pass.</summary>
    internal static void CheckGroups(long anchors, long largestGroup, long budget)
    {
        long need = MatchChaining.StateBytes(anchors, largestGroup);
        if (need <= budget) return;
        long fits = MatchChaining.MaxGroupAnchors(anchors, budget);
        string fitting = fits >= 0
            ? $"the largest group that fits is {Number(fits)} anchors"
            : $"no group fits, the grouping of {Number(anchors)} anchors alone needs {Number(MatchChaining.StateBytes(anchors, 0))} bytes";
        throw new NotSupportedException(
            $"{Number(anchors)} anchors with a largest group of {Number(largestGroup)} anchors need {Number(need)} bytes of state (8 bytes an anchor to group them, 32 bytes an anchor of the largest group), and the budget is {Number(budget)} bytes: {fitting}. "
            + $"Cluster the anchors per document or in chunks of at most {Number(Math.Max(fits, 0))} anchors, or raise ChainOptions.StateBudgetBytes.");
    }

    /// <summary>The run of a call: the plan was made by <see cref="ChainPlan.Create"/>.</summary>
    internal static void Run<TSink>(ReadOnlySpan<Anchor> anchors, long[]? starts, ChainOptions options, ref TSink sink, CancellationToken cancellationToken)
        where TSink : struct, IChainSink
    {
        ArgumentNullException.ThrowIfNull(options);
        cancellationToken.ThrowIfCancellationRequested();
        ChainPlan plan = ChainPlan.Create(anchors, starts, cancellationToken);
        if (plan.GroupCount == 0) return;
        CheckGroups(anchors.Length, plan.Largest, options.StateBudgetBytes);
        var engine = new ChainEngine(options, anchors.Length, plan.GroupCount, plan.Largest, starts, cancellationToken);
        for (int g = 0; g < plan.GroupCount; g++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            int low = plan.GroupStart[g];
            int count = plan.GroupStart[g + 1] - low;
            engine.Fill(anchors, plan.Permutation, low, count);
            engine.ClusterGroup(count, plan.GroupStrand[g], plan.GroupDocument[g], ref sink);
        }
    }

    /// <summary>Writes the records of one group: the anchors in their own order, or by the permutation.</summary>
    private void Fill(ReadOnlySpan<Anchor> anchors, int[]? permutation, int low, int count)
    {
        Span<ChainRec> recs = _recs.AsSpan(0, count);
        for (int t = 0; t < recs.Length; t++)
        {
            ref readonly Anchor a = ref anchors[permutation is null ? low + t : permutation[low + t]];
            long start = _starts is null ? 0 : _starts[a.DocumentId];
            recs[t] = new ChainRec { Start1 = a.ReferenceOffset + start, Start2 = a.QueryOffset, Len = a.Length };
        }
    }
}
