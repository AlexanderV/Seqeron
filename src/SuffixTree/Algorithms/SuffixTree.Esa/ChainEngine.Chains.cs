namespace SuffixTree.Esa;

/// <summary>The third phase of <c>mgaps</c>, <c>Process_Cluster</c>, and the hand-over of the clusters: the best chain of a set of joined matches is taken, reported when its total length reaches <c>-c</c>, removed, and the rest is processed again.</summary>
internal sealed partial class ChainEngine
{
    private int[] _mem = [];
    private long[] _score = [];
    private long[] _adjust = [];
    private int[] _from = [];
    private bool[] _good = [];
    private ChainMatch[] _chain = [];

    /// <summary>Clusters the records of one group (already written to <c>_recs</c>) and hands the clusters to the sink.</summary>
    private void ClusterGroup<TSink>(int count, Strand strand, long document, ref TSink sink)
        where TSink : struct, IChainSink
    {
        Order(_recs.AsSpan(0, count));
        _cancellation.ThrowIfCancellationRequested();
        int kept = Filter(_recs.AsSpan(0, count), _uf.AsSpan(0, count));
        Link(_recs.AsSpan(0, kept), _uf);
        EnsureScratch(ListMembers(kept));
        for (int root = 0; root < kept; root++)
        {
            int entry = _uf[root];
            if (entry >= 0) continue;
            _cancellation.ThrowIfCancellationRequested();
            ProcessSet(~entry, strand, document, ref sink);
        }
    }

    /// <summary>
    /// The scratch for the largest set of the group; refused by name when the budget does not hold it. What is alive while a set is processed: 4 bytes an anchor of the call when there is more than one group (the grouping), 32 bytes an anchor of the largest group
    /// and 80 bytes (73, rounded up) an anchor of the set; with one group the grouping does not exist, so a group at the edge of <see cref="MatchChaining.MaxGroupAnchors"/> can still have its sets processed.
    /// </summary>
    private void EnsureScratch(int largest)
    {
        if (_mem.Length >= largest) return;
        long groupState = ((_groups > 1 ? 4 : 0) * _anchors) + (32 * _largestGroup);
        long need = groupState + (ClusterBytesPerMember * largest);
        if (need > _budget)
        {
            throw new NotSupportedException(
                $"A cluster of {Number(largest)} joined anchors needs {Number(ClusterBytesPerMember * largest)} bytes for its dynamic program on top of the {Number(groupState)} bytes of the state of the call that are alive then, {Number(need)} bytes in all, and the budget is {Number(_budget)} bytes. "
                + "Raise ChainOptions.StateBudgetBytes, or lower the maximum gap or the diagonal difference so that fewer anchors are joined.");
        }

        _mem = new int[largest];
        _score = new long[largest];
        _adjust = new long[largest];
        _from = new int[largest];
        _good = new bool[largest];
        _chain = new ChainMatch[largest];
    }

    /// <summary><c>Process_Cluster</c> for one set of joined matches, <paramref name="head"/> being its first member.</summary>
    private void ProcessSet<TSink>(int head, Strand strand, long document, ref TSink sink)
        where TSink : struct, IChainSink
    {
        int count = 0;
        for (int member = head; member >= 0; member = _next[member]) _mem[count++] = member;
        while (count > 0)
        {
            Score(count);
            int best = 0;
            for (int i = 1; i < count; i++)
            {
                if (_score[i] > _score[best]) best = i;
            }

            if (Mark(best) >= _minCluster) Deliver(Build(count), strand, document, ref sink);
            count = Compact(count);
        }
    }

    /// <summary>
    /// The scores of the dynamic program: the best chain that ends in each member of the set (sorted by the query start). A chain extends to <c>i</c> from <c>j</c> when <c>score(j) + len(i) - penalty > score(i)</c>, the penalty being the overlap (the larger of the two,
    /// at least 0) plus the difference of the diagonals; the first best <c>j</c> wins. Every sum is exact in 64 bits: the penalty is compared with <c>score(j)</c> first (a chain that does not stay positive cannot win over the match alone), and a score never exceeds the
    /// end of its match in the query.
    /// </summary>
    private void Score(int count)
    {
        ChainRec[] recs = _recs;
        int[] mem = _mem;
        long[] score = _score;
        for (int i = 0; i < count; i++)
        {
            _cancellation.ThrowIfCancellationRequested();
            ref readonly ChainRec ri = ref recs[mem[i]];
            long start1 = ri.Start1;
            long start2 = ri.Start2;
            long length = ri.Len;
            long diagonal = start2 - start1;
            long best = length;
            long bestOverlap = 0;
            int bestFrom = -1;
            for (int j = 0; j < i; j++)
            {
                ref readonly ChainRec rj = ref recs[mem[j]];
                long overlap = Math.Max(Math.Max(0, rj.Start1 + rj.Len - start1), rj.Start2 + rj.Len - start2);
                ulong distance = Distance(rj.Start2 - rj.Start1, diagonal);
                ulong penalty = distance + (ulong)overlap;
                if (penalty < distance) penalty = ulong.MaxValue;
                long previous = score[j];
                if (penalty >= (ulong)previous) continue;
                long candidate = (previous - (long)penalty) + length;
                if (candidate <= best) continue;
                best = candidate;
                bestOverlap = overlap;
                bestFrom = j;
            }

            score[i] = best;
            _adjust[i] = bestOverlap;
            _from[i] = bestFrom;
        }
    }

    /// <summary>Marks the chain that ends in <paramref name="best"/>; returns its total length before the overlaps are cut (saturated).</summary>
    private long Mark(int best)
    {
        long total = 0;
        for (int i = best; i >= 0; i = _from[i])
        {
            _good[i] = true;
            long length = _recs[_mem[i]].Len;
            total = total > long.MaxValue - length ? long.MaxValue : total + length;
        }

        return total;
    }

    /// <summary>
    /// The matches of the marked chain as <c>mgaps</c> prints them: start and length after the overlap is cut off the front, the overlap, and the gaps to the end of the previous match. Returns the number of matches in <c>_chain</c>.
    /// </summary>
    /// <remarks>The cut is less than the length of the match (a member of a chain is taken only when its length exceeds the penalty of its predecessor, which is at least the overlap), so the moved start stays inside the match and cannot overflow; <c>checked</c> states it.</remarks>
    private int Build(int count)
    {
        int n = 0;
        long previousEnd1 = 0;
        long previousEnd2 = 0;
        for (int i = 0; i < count; i++)
        {
            if (!_good[i]) continue;
            ref readonly ChainRec r = ref _recs[_mem[i]];
            long cut = _adjust[i];
            long start1 = checked(r.Start1 + cut);
            long start2 = checked(r.Start2 + cut);
            _chain[n] = new ChainMatch(start1, start2, r.Len - cut, cut, n == 0 ? 0 : start1 - previousEnd1, n == 0 ? 0 : start2 - previousEnd2);
            previousEnd1 = r.Start1 + r.Len;
            previousEnd2 = r.Start2 + r.Len;
            n++;
        }

        return n;
    }

    /// <summary>Removes the matches of the chain that was taken; returns the number that remain.</summary>
    private int Compact(int count)
    {
        int w = 0;
        for (int i = 0; i < count; i++)
        {
            if (_good[i]) _good[i] = false;
            else _mem[w++] = _mem[i];
        }

        return w;
    }

    /// <summary>
    /// Hands a chain to the sink. In the pooled model the chain is cut where the (trimmed) start of a match lies in another document, as <c>nucmer</c> does (<c>append_cluster</c>): one cluster per run of matches of one document, the offsets made relative
    /// to the document and the gaps of the first match of a run set to 0.
    /// </summary>
    private void Deliver<TSink>(int n, Strand strand, long document, ref TSink sink)
        where TSink : struct, IChainSink
    {
        if (_starts is null)
        {
            sink.Add(document, strand, _chain.AsSpan(0, n));
            return;
        }

        int from = 0;
        while (from < n)
        {
            int record = RecordOf(_chain[from].ReferenceOffset);
            int to = from + 1;
            while (to < n && RecordOf(_chain[to].ReferenceOffset) == record) to++;
            long offset = _starts[record];
            for (int t = from; t < to; t++) _chain[t] = _chain[t] with { ReferenceOffset = _chain[t].ReferenceOffset - offset };
            _chain[from] = _chain[from] with { ReferenceGap = 0, QueryGap = 0 };
            sink.Add(record, strand, _chain.AsSpan(from, to - from));
            from = to;
        }
    }

    /// <summary>The document of a pooled position: the last start that is not above it.</summary>
    private int RecordOf(long position)
    {
        int index = Array.BinarySearch(_starts!, 0, _starts!.Length - 1, position);
        return index >= 0 ? index : ~index - 1;
    }
}
