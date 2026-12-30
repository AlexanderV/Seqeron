using System.Globalization;

namespace SuffixTree.Esa;

/// <summary>
/// The grouping of the anchors of one call (work package S3.9): the anchors are validated in one pass that also counts the groups, a group being the anchors of one (strand, document) of the per-document model and of one strand of the pooled model;
/// a second pass writes the indices of the anchors by group (a counting sort) when there is more than one group. The groups come out forward strand first and, within a strand, by the document ascending. Nothing of size O(anchors) is allocated
/// before the whole input is known to be valid and the largest group is known (the budget is checked on it), and a single group needs no index array at all.
/// </summary>
internal sealed class ChainPlan
{
    private ChainPlan(int groupCount, int largest, int[] groupStart, long[] groupDocument, Strand[] groupStrand, int[]? permutation)
    {
        GroupCount = groupCount;
        Largest = largest;
        GroupStart = groupStart;
        GroupDocument = groupDocument;
        GroupStrand = groupStrand;
        Permutation = permutation;
    }

    /// <summary>The number of groups.</summary>
    internal int GroupCount { get; }

    /// <summary>The number of anchors of the largest group.</summary>
    internal int Largest { get; }

    /// <summary>The first position of each group in the (permuted) order, and the total at the end.</summary>
    internal int[] GroupStart { get; }

    /// <summary>The document of each group (0 for the pooled model).</summary>
    internal long[] GroupDocument { get; }

    /// <summary>The strand of each group.</summary>
    internal Strand[] GroupStrand { get; }

    /// <summary>The indices of the anchors by group, or null when there is one group (the anchors in their own order).</summary>
    internal int[]? Permutation { get; }

    private static string Number(long value) => value.ToString(CultureInfo.InvariantCulture);

    /// <summary>The exception of an anchor that is refused: names its index and its document.</summary>
    private static ArgumentException Refusal(ReadOnlySpan<Anchor> anchors, int index, string what)
        => new($"The anchor at index {Number(index)} (document {Number(anchors[index].DocumentId)}) is refused: {what}.", nameof(anchors));

    /// <summary>Checks one anchor.</summary>
    /// <param name="anchors">The anchors.</param>
    /// <param name="index">The index of the anchor to check.</param>
    /// <param name="starts">The pooled starts of the documents (the model of one pooled reference), or null for the per-document model.</param>
    private static void Validate(ReadOnlySpan<Anchor> anchors, int index, long[]? starts)
    {
        ref readonly Anchor anchor = ref anchors[index];
        if (anchor.Length < 1) throw Refusal(anchors, index, $"its length {Number(anchor.Length)} is below 1");
        if (anchor.DocumentId < 0) throw Refusal(anchors, index, "its document is negative");
        if (anchor.ReferenceOffset < 0) throw Refusal(anchors, index, $"its reference offset {Number(anchor.ReferenceOffset)} is negative");
        if (anchor.QueryOffset < 0) throw Refusal(anchors, index, $"its query offset {Number(anchor.QueryOffset)} is negative");
        if ((uint)anchor.Strand > 1u) throw Refusal(anchors, index, $"its strand {Number((long)anchor.Strand)} is not Forward or Reverse");
        if (anchor.ReferenceOffset > long.MaxValue - anchor.Length) throw Refusal(anchors, index, "its reference offset plus its length is above long.MaxValue");
        if (anchor.QueryOffset > long.MaxValue - anchor.Length) throw Refusal(anchors, index, "its query offset plus its length is above long.MaxValue");
        if (starts is null) return;
        if (anchor.DocumentId >= starts.Length - 1) throw Refusal(anchors, index, $"the document is not one of the {Number(starts.Length - 1)} documents of the lengths");
        long length = starts[anchor.DocumentId + 1] - starts[anchor.DocumentId] - 1;
        if (anchor.ReferenceOffset + anchor.Length > length) throw Refusal(anchors, index, $"its interval ends at {Number(anchor.ReferenceOffset + anchor.Length)}, beyond the {Number(length)} letters of its document");
    }

    /// <summary>Validates the anchors and groups them.</summary>
    /// <param name="anchors">The anchors.</param>
    /// <param name="starts">The pooled starts of the documents, or null for the per-document model.</param>
    /// <param name="cancellationToken">Read every 65,536 anchors.</param>
    /// <exception cref="ArgumentException">An anchor is refused; <c>ParamName</c> is <c>anchors</c> and the message names its index and its document.</exception>
    internal static ChainPlan Create(ReadOnlySpan<Anchor> anchors, long[]? starts, CancellationToken cancellationToken)
    {
        var table = new SlotTable();
        bool pooled = starts is not null;
        int lastSlot = -1;
        for (int i = 0; i < anchors.Length; i++)
        {
            if ((i & 0xFFFF) == 0) cancellationToken.ThrowIfCancellationRequested();
            Validate(anchors, i, starts);
            ref readonly Anchor a = ref anchors[i];
            lastSlot = table.Slot(a.Strand, pooled ? 0 : a.DocumentId, lastSlot);
            table.Increment(lastSlot);
        }

        return table.Finish(anchors, pooled, cancellationToken);
    }

    /// <summary>The slots of the (strand, document) pairs seen, with their counts.</summary>
    private sealed class SlotTable
    {
        private readonly Dictionary<long, int>[] _slotOf = [new Dictionary<long, int>(), new Dictionary<long, int>()];
        private long[] _documents = new long[16];
        private byte[] _strands = new byte[16];
        private int[] _counts = new int[16];
        private int _slots;
        private long _lastDocument;
        private int _lastStrand = -1;

        /// <summary>The slot of a pair; <paramref name="previous"/> is the slot of the previous anchor (the same pair is the common case).</summary>
        internal int Slot(Strand strand, long document, int previous)
        {
            int s = (int)strand;
            if (previous >= 0 && s == _lastStrand && document == _lastDocument) return previous;
            _lastStrand = s;
            _lastDocument = document;
            Dictionary<long, int> map = _slotOf[s];
            if (map.TryGetValue(document, out int slot)) return slot;
            if (_slots == _counts.Length)
            {
                int size = _slots * 2;
                Array.Resize(ref _documents, size);
                Array.Resize(ref _strands, size);
                Array.Resize(ref _counts, size);
            }

            slot = _slots++;
            _documents[slot] = document;
            _strands[slot] = (byte)s;
            map.Add(document, slot);
            return slot;
        }

        internal void Increment(int slot) => _counts[slot]++;

        /// <summary>Orders the slots (strand, then document), writes the permutation when there is more than one group.</summary>
        internal ChainPlan Finish(ReadOnlySpan<Anchor> anchors, bool pooled, CancellationToken cancellationToken)
        {
            int groups = _slots;
            if (groups == 0) return new ChainPlan(0, 0, [0], [], [], null);
            var order = new int[groups];
            for (int g = 0; g < groups; g++) order[g] = g;
            Array.Sort(order, (x, y) => _strands[x] != _strands[y] ? _strands[x].CompareTo(_strands[y]) : _documents[x].CompareTo(_documents[y]));
            var start = new int[groups + 1];
            var document = new long[groups];
            var strand = new Strand[groups];
            var rank = new int[groups];
            int largest = 0;
            for (int r = 0; r < groups; r++)
            {
                int slot = order[r];
                rank[slot] = r;
                document[r] = _documents[slot];
                strand[r] = (Strand)_strands[slot];
                start[r + 1] = start[r] + _counts[slot];
                largest = Math.Max(largest, _counts[slot]);
            }

            if (groups == 1) return new ChainPlan(1, largest, start, document, strand, null);
            return new ChainPlan(groups, largest, start, document, strand, Permute(anchors, pooled, rank, start, cancellationToken));
        }

        private int[] Permute(ReadOnlySpan<Anchor> anchors, bool pooled, int[] rank, int[] start, CancellationToken cancellationToken)
        {
            var permutation = new int[anchors.Length];
            var cursor = new int[rank.Length];
            Array.Copy(start, cursor, rank.Length);
            int slot = -1;
            _lastStrand = -1;
            for (int i = 0; i < anchors.Length; i++)
            {
                if ((i & 0xFFFF) == 0) cancellationToken.ThrowIfCancellationRequested();
                ref readonly Anchor a = ref anchors[i];
                slot = Slot(a.Strand, pooled ? 0 : a.DocumentId, slot);
                permutation[cursor[rank[slot]]++] = i;
            }

            return permutation;
        }
    }
}
