namespace SuffixTree.Esa;

/// <summary>The first two phases of <c>mgaps</c> over the records of a group: the order, <c>Filter_Matches</c> and the union-find of <c>Cluster_each</c>.</summary>
internal sealed partial class ChainEngine
{
    private const int Removed = 1;
    private const int Tentative = 2;

    /// <summary>Sorts the records of a group by (query start, reference start, length); a sorted group is left alone.</summary>
    private static void Order(Span<ChainRec> recs)
    {
        var order = default(ChainRecOrder);
        for (int t = 1; t < recs.Length; t++)
        {
            if (order.Compare(recs[t - 1], recs[t]) > 0)
            {
                recs.Sort(order);
                return;
            }
        }
    }

    /// <summary>
    /// <c>Filter_Matches</c>: drops the matches inside a repeat and merges the overlapping matches of one diagonal (the first of them takes the extent of the others). The flags of a record (removed, tentative) live in <paramref name="flags"/>, which the union-find
    /// takes over afterwards. Returns the number of the records that stay, compacted to the front.
    /// </summary>
    private int Filter(Span<ChainRec> recs, Span<int> flags)
    {
        int n = recs.Length;
        flags.Clear();
        for (int i = 0; i < n - 1; i++)
        {
            if ((i & 0x3FF) == 0) _cancellation.ThrowIfCancellationRequested();
            if ((flags[i] & Removed) != 0) continue;
            FilterAgainstLater(recs, flags, i);
        }

        int w = 0;
        for (int i = 0; i < n; i++)
        {
            if ((flags[i] & Removed) == 0) recs[w++] = recs[i];
        }

        return w;
    }

    private static void FilterAgainstLater(Span<ChainRec> recs, Span<int> flags, int i)
    {
        int n = recs.Length;
        ref ChainRec ri = ref recs[i];
        long iDiagonal = ri.Start2 - ri.Start1;
        long iEnd = ri.Start2 + ri.Len;
        for (int j = i + 1; j < n && recs[j].Start2 <= iEnd; j++)
        {
            if ((flags[j] & Removed) != 0) continue;
            ref ChainRec rj = ref recs[j];
            if (rj.Start2 - rj.Start1 == iDiagonal)
            {
                long extent = rj.Len + rj.Start2 - ri.Start2;
                if (extent > ri.Len)
                {
                    ri.Len = extent;
                    iEnd = ri.Start2 + extent;
                }

                flags[j] |= Removed;
            }
            else if (ri.Start1 == rj.Start1)
            {
                if (ResolveRepeat(ref ri, ref rj, flags, i, j, ri.Start2 + ri.Len - rj.Start2)) break;
            }
            else if (ri.Start2 == rj.Start2 && ResolveRepeat(ref ri, ref rj, flags, i, j, ri.Start1 + ri.Len - rj.Start1))
            {
                break;
            }
        }
    }

    /// <summary>The body shared by the two repeat branches of <c>Filter_Matches</c> (equal reference start, equal query start): true when the match <paramref name="i"/> is dropped and the loop over the later matches ends.</summary>
    private static bool ResolveRepeat(ref ChainRec ri, ref ChainRec rj, Span<int> flags, int i, int j, long overlap)
    {
        if (ri.Len < rj.Len)
        {
            if (overlap < ri.Len / 2) return false;
            flags[i] |= Removed;
            return true;
        }

        if (rj.Len < ri.Len)
        {
            if (overlap >= rj.Len / 2) flags[j] |= Removed;
            return false;
        }

        if (overlap < ri.Len / 2) return false;
        flags[j] |= Tentative;
        if ((flags[i] & Tentative) == 0) return false;
        flags[i] |= Removed;
        return true;
    }

    /// <summary>The root of a set, with the path compressed. A root holds the negative of the size of its set (or, after <see cref="ListMembers"/>, the negative of its head); any other entry holds its parent.</summary>
    private static int Find(int[] uf, int a)
    {
        if (uf[a] < 0) return a;
        int root = a;
        while (uf[root] >= 0) root = uf[root];
        int j = a;
        while (uf[j] != root)
        {
            int k = uf[j];
            uf[j] = root;
            j = k;
        }

        return root;
    }

    /// <summary>The union of <c>mgaps</c>: by size, and the second root when the sizes are equal (the choice of the root fixes the order of the clusters).</summary>
    private static void Union(int[] uf, int a, int b)
    {
        if (a == b) return;
        if (uf[a] < uf[b])
        {
            uf[a] += uf[b];
            uf[b] = a;
        }
        else
        {
            uf[b] += uf[a];
            uf[a] = b;
        }
    }

    /// <summary>The largest difference of diagonals that joins two matches at the gap <paramref name="gap"/>: <c>max(D, (long)(d x gap))</c>, the product saturated at <see cref="long.MaxValue"/>.</summary>
    private long Threshold(long gap)
    {
        if (gap <= 0) return _diagonalDifference;
        double product = _diagonalFactor * gap;
        long scaled = product >= 9.2233720368547758E18 ? long.MaxValue : (long)product;
        return Math.Max(_diagonalDifference, scaled);
    }

    /// <summary>The distance of two diagonals, exact in 64 bits (the difference of two longs can need 64 bits).</summary>
    private static ulong Distance(long a, long b) => a >= b ? unchecked((ulong)a - (ulong)b) : unchecked((ulong)b - (ulong)a);

    /// <summary>The union-find of <c>Cluster_each</c>: matches are joined when the gap along the query is at most <c>-g</c> and the diagonals differ by at most the threshold. The same calls of <see cref="Union"/> in the same order as <c>mgaps</c>, so the same roots.</summary>
    private void Link(ReadOnlySpan<ChainRec> recs, int[] uf)
    {
        int n = recs.Length;
        Array.Fill(uf, -1, 0, n);
        for (int i = 0; i < n - 1; i++)
        {
            if ((i & 0x3FF) == 0) _cancellation.ThrowIfCancellationRequested();
            long iEnd = recs[i].Start2 + recs[i].Len;
            long iDiagonal = recs[i].Start2 - recs[i].Start1;
            for (int j = i + 1; j < n; j++)
            {
                long gap = recs[j].Start2 - iEnd;
                if (gap > _maxGap) break;
                if (Distance(recs[j].Start2 - recs[j].Start1, iDiagonal) <= (ulong)Threshold(gap)) Union(uf, Find(uf, i), Find(uf, j));
            }
        }
    }

    /// <summary>
    /// Lists the members of every set in ascending order of their index (the order of <c>mgaps</c>: by the query start, then the reference start): the entry of a root becomes the negative of the first member (<c>~head</c>) and <c>_next</c> links the members.
    /// Returns the size of the largest set. No <see cref="Union"/> follows.
    /// </summary>
    private int ListMembers(int count)
    {
        int largest = 0;
        for (int i = 0; i < count; i++)
        {
            if (_uf[i] >= 0) continue;
            largest = Math.Max(largest, -_uf[i]);
            _uf[i] = int.MinValue;
        }

        for (int i = count - 1; i >= 0; i--)
        {
            int root = Find(_uf, i);
            int head = _uf[root];
            _next[i] = head == int.MinValue ? -1 : ~head;
            _uf[root] = ~i;
        }

        return largest;
    }
}
