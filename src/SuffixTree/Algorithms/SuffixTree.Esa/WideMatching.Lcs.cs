namespace SuffixTree.Esa;

/// <summary>The longest-common-substring family of the 64-bit copies (work package S3.3): the walk runs twice over the query (the length, then the occurrences), so that nothing grows with the number of ends. (A part of <see cref="WideMatching"/>.)</summary>
public static partial class WideMatching
{
    /// <summary>
    /// The longest common substrings of the text and <paramref name="other"/>: for each end in <paramref name="other"/> at which a longest common substring ends, in the order of the ends, <see cref="ILcsSink.QueryOccurrence"/> and
    /// then its occurrences in the text (<see cref="ILcsSink.TextOccurrence"/>, suffix-array order). Nothing when the text and <paramref name="other"/> share no letter. Memory: O(1) beyond the sink.
    /// </summary>
    /// <typeparam name="TSink">The sink, a struct.</typeparam>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="other">The query, at most 2^31 - 1 symbols.</param>
    /// <param name="sink">Receives the occurrences.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static void FindLongestCommonSubstrings<TSink>(EsaSuffixTree tree, ReadOnlySpan<char> other, ref TSink sink)
        where TSink : struct, ILcsSink
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        _ = Run(tree.Index, other, ref sink, occurrences: true);
    }

    /// <summary>The longest common substring of the text and <paramref name="other"/> (on a length tie the one that occurs first in <paramref name="other"/>); empty when they share no letter.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="other">The query.</param>
    /// <returns>The substring.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static string LongestCommonSubstring(EsaSuffixTree tree, ReadOnlySpan<char> other) => LongestCommonSubstringInfo(tree, other).Substring;

    /// <summary>The longest common substring with its positions: <c>PositionInOther</c> is its first occurrence in <paramref name="other"/>, <c>PositionInText</c> one occurrence in the text; <c>("", -1, -1)</c> when there is none.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="other">The query.</param>
    /// <returns>The substring and its positions.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static (string Substring, long PositionInText, long PositionInOther) LongestCommonSubstringInfo(EsaSuffixTree tree, ReadOnlySpan<char> other)
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        var none = new NoSink();
        LcsSummary first = Run(tree.Index, other, ref none, occurrences: false);
        return first.Length == 0 ? (string.Empty, -1, -1) : (other.Slice((int)first.QueryStart, (int)first.Length).ToString(), first.TextPosition, first.QueryStart);
    }

    /// <summary>All positions of the canonical longest common substring (the first one, as <see cref="LongestCommonSubstringInfo"/>) in the text and in <paramref name="other"/>, both ascending and duplicate-free (the whole answer is kept).</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="other">The query.</param>
    /// <returns>The substring and its positions.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static (string Substring, IReadOnlyList<long> PositionsInText, IReadOnlyList<long> PositionsInOther) FindAllLongestCommonSubstrings(EsaSuffixTree tree, ReadOnlySpan<char> other)
    {
        (LcsSummary first, Collector ends) = Collect(tree, other);
        if (first.Length == 0) return (string.Empty, new List<long>(), new List<long>());
        int length = (int)first.Length;
        string substring = other.Slice((int)first.QueryStart, length).ToString();
        var inText = new List<long>();
        var inOther = new List<long>();
        for (int e = 0; e < ends.Starts.Count; e++)
        {
            long start = ends.Starts[e];
            if (!other.Slice((int)start, length).SequenceEqual(substring.AsSpan())) continue;
            inOther.Add(start);
            ends.AddTextPositions(e, inText);
        }

        SortAndDeduplicate(inText);
        SortAndDeduplicate(inOther);
        return (substring, inText, inOther);
    }

    /// <summary>Every distinct longest common substring (all length ties) with all its positions, ordered by first occurrence in <paramref name="other"/> (the whole answer is kept).</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="other">The query.</param>
    /// <returns>The substrings with their positions.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static IReadOnlyList<(string Substring, IReadOnlyList<long> PositionsInText, IReadOnlyList<long> PositionsInOther)> FindAllDistinctLongestCommonSubstrings(EsaSuffixTree tree, ReadOnlySpan<char> other)
    {
        (LcsSummary first, Collector ends) = Collect(tree, other);
        var results = new List<(string Substring, IReadOnlyList<long> PositionsInText, IReadOnlyList<long> PositionsInOther)>();
        if (first.Length == 0) return results;
        int length = (int)first.Length;
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int e = 0; e < ends.Starts.Count; e++)
        {
            long start = ends.Starts[e];
            string substring = other.Slice((int)start, length).ToString();
            if (index.TryGetValue(substring, out int slot))
            {
                ((List<long>)results[slot].PositionsInOther).Add(start);
                continue;
            }

            var inText = new List<long>();
            ends.AddTextPositions(e, inText);
            SortAndDeduplicate(inText);
            index[substring] = results.Count;
            results.Add((substring, inText, new List<long> { start }));
        }

        return results;
    }

    private static (LcsSummary First, Collector Ends) Collect(EsaSuffixTree tree, ReadOnlySpan<char> other)
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        var ends = new Collector();
        var sink = new CollectSink(ends);
        LcsSummary first = Run(tree.Index, other, ref sink, occurrences: true);
        return (first, ends);
    }

    private static LcsSummary Run<TSink>(EsaIndex index, ReadOnlySpan<char> other, ref TSink sink, bool occurrences)
        where TSink : struct, ILcsSink
    {
        if (WideNavigators.UsesNarrow(index))
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(index);
            LcsSummary first = WideEngine.LcsFirst<EsaNode, NarrowWideNavigator, SpanQuery>(ref nav, new SpanQuery(other));
            if (occurrences && first.Length > 0) WideEngine.LcsOccurrences<EsaNode, NarrowWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(other), first.Length, ref sink);
            return first;
        }
        else
        {
            LongWideNavigator nav = WideNavigators.Long(index);
            LcsSummary first = WideEngine.LcsFirst<EsaNode64, LongWideNavigator, SpanQuery>(ref nav, new SpanQuery(other));
            if (occurrences && first.Length > 0) WideEngine.LcsOccurrences<EsaNode64, LongWideNavigator, SpanQuery, TSink>(ref nav, new SpanQuery(other), first.Length, ref sink);
            return first;
        }
    }

    private static void SortAndDeduplicate(List<long> values)
    {
        if (values.Count < 2) return;
        values.Sort();
        int write = 1;
        for (int read = 1; read < values.Count; read++)
        {
            if (values[read] != values[write - 1]) values[write++] = values[read];
        }

        if (write < values.Count) values.RemoveRange(write, values.Count - write);
    }

    private readonly struct NoSink : ILcsSink
    {
        public void QueryOccurrence(long queryPosition, long length, long textOccurrences)
        {
        }

        public void TextOccurrence(long textPosition)
        {
        }
    }

    /// <summary>The ends and their text positions that the list-returning members keep.</summary>
    private sealed class Collector
    {
        private readonly List<int> _from = [];
        private readonly List<long> _texts = [];

        internal List<long> Starts { get; } = [];

        internal void Begin(long start)
        {
            Starts.Add(start);
            _from.Add(_texts.Count);
        }

        internal void Add(long position) => _texts.Add(position);

        internal void AddTextPositions(int end, List<long> into)
        {
            int to = end + 1 < _from.Count ? _from[end + 1] : _texts.Count;
            for (int i = _from[end]; i < to; i++) into.Add(_texts[i]);
        }
    }

    private readonly struct CollectSink(Collector collector) : ILcsSink
    {
        public void QueryOccurrence(long queryPosition, long length, long textOccurrences) => collector.Begin(queryPosition);

        public void TextOccurrence(long textPosition) => collector.Add(textPosition);
    }
}
