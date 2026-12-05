using SuffixTree.Indexing;

namespace SuffixTree.Esa;

public sealed partial class EsaSuffixTree
{
    /// <inheritdoc />
    public string Engine
    {
        get
        {
            using ReadScope scope = Enter();
            return _contract.Engine;
        }
    }

    /// <inheritdoc />
    public long TextLength
    {
        get
        {
            using ReadScope scope = Enter();
            return _contract.TextLength;
        }
    }

    /// <remarks>The 64-bit view of the text; <see cref="Text"/> is the <see cref="ITextSource"/> view of the same string.</remarks>
    IIndexText ISuffixIndex.Text
    {
        get
        {
            using ReadScope scope = Enter();
            return _guardedIndexText ?? _contract.Text;
        }
    }

    /// <inheritdoc />
    public IndexLocus Root
    {
        get
        {
            using ReadScope scope = Enter();
            return _contract.Root;
        }
    }

    /// <inheritdoc />
    public IndexSupport Support(IndexOperation operation)
    {
        using ReadScope scope = Enter();
        return _contract.Support(operation);
    }

    /// <inheritdoc />
    public string? SupportNote(IndexOperation operation)
    {
        using ReadScope scope = Enter();
        return _contract.SupportNote(operation);
    }

    /// <inheritdoc />
    public long Count(in IndexLocus locus)
    {
        using ReadScope scope = Enter();
        return _contract.Count(in locus);
    }

    /// <inheritdoc />
    public bool TryExtendRight(in IndexLocus locus, int symbol, out IndexLocus result)
    {
        using ReadScope scope = Enter();
        return _contract.TryExtendRight(in locus, symbol, out result);
    }

    /// <inheritdoc />
    public bool TryExtendRight(in IndexLocus locus, ReadOnlySpan<char> pattern, out IndexLocus result)
    {
        using ReadScope scope = Enter();
        return _contract.TryExtendRight(in locus, pattern, out result);
    }

    /// <inheritdoc />
    public bool TryExtendLeft(in IndexLocus locus, int symbol, out IndexLocus result)
    {
        using ReadScope scope = Enter();
        return _contract.TryExtendLeft(in locus, symbol, out result);
    }

    /// <inheritdoc />
    public int Locate(in IndexLocus locus, long skip, Span<long> positions)
    {
        using ReadScope scope = Enter();
        return _contract.Locate(in locus, skip, positions);
    }

    /// <inheritdoc />
    public bool IsExplicitNode(in IndexLocus locus)
    {
        using ReadScope scope = Enter();
        return _contract.IsExplicitNode(in locus);
    }

    /// <inheritdoc />
    public bool TryParent(in IndexLocus locus, out IndexLocus parent)
    {
        using ReadScope scope = Enter();
        return _contract.TryParent(in locus, out parent);
    }

    /// <inheritdoc />
    public bool TryChild(in IndexLocus node, int firstSymbol, out IndexLocus child)
    {
        using ReadScope scope = Enter();
        return _contract.TryChild(in node, firstSymbol, out child);
    }

    /// <inheritdoc />
    public int GetChildren(in IndexLocus node, Span<IndexLocus> children)
    {
        using ReadScope scope = Enter();
        return _contract.GetChildren(in node, children);
    }

    /// <inheritdoc />
    public bool TrySuffixLink(in IndexLocus node, out IndexLocus link)
    {
        using ReadScope scope = Enter();
        return _contract.TrySuffixLink(in node, out link);
    }

    /// <inheritdoc />
    public int EdgeSymbol(in IndexLocus node, long offset)
    {
        using ReadScope scope = Enter();
        return _contract.EdgeSymbol(in node, offset);
    }

    /// <inheritdoc />
    public long SuffixAt(long rank)
    {
        using ReadScope scope = Enter();
        return _contract.SuffixAt(rank);
    }

    /// <inheritdoc />
    public long RankOf(long position)
    {
        using ReadScope scope = Enter();
        return _contract.RankOf(position);
    }

    /// <inheritdoc />
    public long LcpAt(long rank)
    {
        using ReadScope scope = Enter();
        return _contract.LcpAt(rank);
    }

    /// <inheritdoc />
    public long Lcp(long rankA, long rankB)
    {
        using ReadScope scope = Enter();
        return _contract.Lcp(rankA, rankB);
    }

    /// <inheritdoc />
    public IndexLocus Lca(long rankA, long rankB)
    {
        using ReadScope scope = Enter();
        return _contract.Lca(rankA, rankB);
    }

    // ------------------------------------------------------------------ ISuffixIndexSearch (S2.6)

    private const int OccurrencePage = 256;

    /// <inheritdoc />
    public long LongCount(ReadOnlySpan<char> pattern)
    {
        using ReadScope scope = Enter();
        return _index.LongCount(pattern);
    }

    /// <inheritdoc />
    public bool TryFind(ReadOnlySpan<char> pattern, out IndexLocus locus)
    {
        using ReadScope scope = Enter();
        return _contract.TryExtendRight(_contract.Root, pattern, out locus);
    }

    /// <inheritdoc />
    public int Locate(ReadOnlySpan<char> pattern, long skip, Span<long> positions)
    {
        using ReadScope scope = Enter();
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        return TryInterval(pattern, out long lo, out long hi) ? _index.Locate(lo, hi, skip, positions) : 0;
    }

    /// <inheritdoc />
    /// <remarks>The pattern is resolved at the call; the sequence of a tree over a container reads the mapping at every step, and every step is a call of the tree (it throws <see cref="ObjectDisposedException"/> after <see cref="Dispose"/>).</remarks>
    public IEnumerable<long> EnumerateOccurrences(string pattern)
    {
        using ReadScope scope = Enter();
        SuffixTreeSearchContracts.EnsureNotNull(pattern, nameof(pattern));
        if (!TryInterval(pattern, out long lo, out long hi)) return [];
        IEnumerable<long> sequence = Occurrences(lo, hi);
        return _file is null ? sequence : new GuardedSequence<long>(this, sequence);
    }

    private IEnumerable<long> Occurrences(long lo, long hi)
    {
        var page = new long[OccurrencePage];
        long skip = 0;
        while (true)
        {
            int got = _index.Locate(lo, hi, skip, page);
            for (int i = 0; i < got; i++) yield return page[i];
            if (got < page.Length) yield break;
            skip += got;
        }
    }

    /// <summary>The ranks <c>[lo..hi]</c> of the suffixes that start with <paramref name="pattern"/>; the empty pattern is every suffix of the text (ranks 1 to n). False when there is none.</summary>
    private bool TryInterval(ReadOnlySpan<char> pattern, out long lo, out long hi)
    {
        if (!pattern.IsEmpty) return _index.TryMatch(pattern, out lo, out hi);
        lo = 1;
        hi = _index.TextLength;
        return hi >= 1;
    }

    /// <summary>
    /// The positions of <paramref name="pattern"/> as an array of <see cref="int"/>, for a tree beyond the 32-bit surface: an answer of more than <see cref="Array.MaxLength"/> positions, or one with a position above <see cref="int.MaxValue"/>, is
    /// no answer of this surface and is refused by name (never an <see cref="OutOfMemoryException"/> and never a wrapped number).
    /// </summary>
    private int[] FindAllBeyond32(ReadOnlySpan<char> pattern)
    {
        if (pattern.IsEmpty)
        {
            // the empty pattern is every position of the text in ascending order, as the other route and the other trees list it
            var all = new int[IntBridge.ArrayLength(_index.TextLength, "EsaSuffixTree.FindAllOccurrences (the list of every position of the text; Locate pages through them and EnumerateOccurrences is lazy)")];
            for (int i = 0; i < all.Length; i++) all[i] = i;
            return all;
        }
        if (!TryInterval(pattern, out long lo, out long hi)) return [];
        int length = IntBridge.ArrayLength(hi - lo + 1, "EsaSuffixTree.FindAllOccurrences (the list of positions of the pattern; Locate pages through them and EnumerateOccurrences is lazy)");
        var positions = new int[length];
        var page = new long[OccurrencePage];
        for (int done = 0; done < length;)
        {
            int got = _index.Locate(lo, hi, done, page);
            for (int i = 0; i < got; i++) positions[done + i] = IntBridge.Length(page[i], "EsaSuffixTree.FindAllOccurrences (a position of the pattern; Locate and EnumerateOccurrences return 64-bit positions)");
            done += got;
        }
        return positions;
    }
}
