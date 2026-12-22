using SuffixTree.Esa.Tests.External;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>Which instantiation of the 64-bit engine a comparison runs: the public path (it chooses by the index, as the 32-bit members do), the engine over the widened 32-bit navigator, the engine over the long navigator.</summary>
internal enum WideVariant
{
    Public,
    Narrow,
    Long,
}

/// <summary>A sink that keeps the matches in a list.</summary>
internal readonly struct ListSink(List<WideMatch> list) : IMatchSink
{
    internal List<WideMatch> List => list;

    public void Add(long textPosition, long queryPosition, long length) => list.Add(new WideMatch(textPosition, queryPosition, length));
}

/// <summary>A sink that keeps the strand matches in a list.</summary>
internal readonly struct StrandListSink(List<ProductMatch> list) : IStrandMatchSink
{
    internal List<ProductMatch> List => list;

    public void Add(in ProductMatch match) => list.Add(match);
}

/// <summary>A sink that keeps the longest-common-substring events: the occurrences in the query (start, length, number of text occurrences announced) and the text positions that follow them.</summary>
internal readonly struct LcsListSink(List<(long Query, long Length, long Announced)> ends, List<List<long>> texts) : ILcsSink
{
    internal List<(long Query, long Length, long Announced)> Ends => ends;

    internal List<List<long>> Texts => texts;

    public void QueryOccurrence(long queryPosition, long length, long textOccurrences)
    {
        ends.Add((queryPosition, length, textOccurrences));
        texts.Add([]);
    }

    public void TextOccurrence(long textPosition) => texts[^1].Add(textPosition);
}

/// <summary>A sink that counts and sums (what the matches at 2^31 symbols are compared by): the count, the sums of the three fields, the first and the last 16 matches. A struct over a state object, so that it is a sink like the others.</summary>
internal readonly struct SummarySink : IMatchSink
{
    private readonly State _state;

    public SummarySink() => _state = new State();

    internal long Count => _state.Count;

    internal Int128 SumText => _state.SumText;

    internal Int128 SumQuery => _state.SumQuery;

    internal Int128 SumLength => _state.SumLength;

    internal List<WideMatch> First => _state.First;

    internal IReadOnlyCollection<WideMatch> Last => _state.Last;

    public void Add(long textPosition, long queryPosition, long length) => _state.Add(textPosition, queryPosition, length);

    public override string ToString() => _state.ToString();

    private sealed class State
    {
        private readonly Queue<WideMatch> _last = new();

        internal long Count { get; private set; }

        internal Int128 SumText { get; private set; }

        internal Int128 SumQuery { get; private set; }

        internal Int128 SumLength { get; private set; }

        internal List<WideMatch> First { get; } = [];

        internal IReadOnlyCollection<WideMatch> Last => _last;

        internal void Add(long textPosition, long queryPosition, long length)
        {
            Count++;
            SumText += textPosition;
            SumQuery += queryPosition;
            SumLength += length;
            var m = new WideMatch(textPosition, queryPosition, length);
            if (First.Count < 16) First.Add(m);
            _last.Enqueue(m);
            if (_last.Count > 16) _last.Dequeue();
        }

        public override string ToString() => $"count={Count} sumText={SumText} sumQuery={SumQuery} sumLength={SumLength} first={string.Join(' ', First)} last={string.Join(' ', _last)}";
    }
}

/// <summary>The glue of the tests of work package S3.3: the `int` code and the three instantiations of the 64-bit code behind one signature each, the stream, the streams of cases, the printed line of the registered rows (<c>S33-REPORT</c>).</summary>
internal static class WideRun
{
    /// <summary>Every <see cref="ContainerStride"/>-th case of the default stage is also run over an opened container.</summary>
    internal const int ContainerStride = 12;

    internal static readonly WideVariant[] Variants = [WideVariant.Public, WideVariant.Narrow, WideVariant.Long];

    internal static List<WideMatch> Of(IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> matches)
        => [.. matches.Select(m => new WideMatch(m.PositionInText, m.PositionInQuery, m.Length))];

    internal static EsaSuffixTree Memory(string text) => EsaSuffixTree.Build(text);

    /// <summary>The same text through a container written and opened by the long entry (null for a text that a container cannot hold).</summary>
    internal static EsaSuffixTree? Container(string text) => SesaTestFile.IsByteText(text) ? SesaTestFile.FileTree(text, longEntry: true) : null;

    internal static void Report(string definition, string stage, string backing, Tally tally)
        => TestContext.Out.WriteLine($"S33-REPORT definition={definition} stage={stage} backing={backing} cases={tally.Cases} queries={tally.Queries} values={tally.Positions} differences={tally.Differences}");

    // ------------------------------------------------------------------------------------------------------------------------ the int code

    internal static List<WideMatch> IntMem(EsaSuffixTree tree, string query, int min) => Of(tree.FindMaximalExactMatches(query, min));

    internal static List<WideMatch> IntMum(EsaSuffixTree tree, string query, int min, MumUniqueness u) => Of(tree.FindMaximalUniqueMatches(query, min, u));

    internal static List<WideMatch> IntAnchors(EsaSuffixTree tree, string query, int min) => Of(tree.FindExactMatchAnchors(query, min));

    // ------------------------------------------------------------------------------------------------------------------------ the 64-bit code

    internal static List<WideMatch> Mem(EsaSuffixTree tree, ReadOnlySpan<char> query, long min, WideVariant v, MatchOrder order = MatchOrder.TextPosition)
    {
        var sink = new ListSink([]);
        switch (v)
        {
            case WideVariant.Public:
                WideMatching.FindMaximalExactMatches(tree, query, min, ref sink, order);
                break;
            case WideVariant.Narrow:
                NarrowWideNavigator narrow = WideNavigators.Narrow(tree.Index);
                WideEngine.Mem<EsaNode, NarrowWideNavigator, SpanQuery, ListSink>(ref narrow, new SpanQuery(query), min, order, ref sink);
                break;
            default:
                LongWideNavigator wide = WideNavigators.Long(tree.Index);
                WideEngine.Mem<EsaNode64, LongWideNavigator, SpanQuery, ListSink>(ref wide, new SpanQuery(query), min, order, ref sink);
                break;
        }

        return sink.List;
    }

    internal static List<WideMatch> Mum(EsaSuffixTree tree, ReadOnlySpan<char> query, long min, MumUniqueness u, WideVariant v)
    {
        var sink = new ListSink([]);
        switch (v)
        {
            case WideVariant.Public:
                WideMatching.FindMaximalUniqueMatches(tree, query, min, u, ref sink);
                break;
            case WideVariant.Narrow:
                NarrowWideNavigator narrow = WideNavigators.Narrow(tree.Index);
                WideEngine.Mum<EsaNode, NarrowWideNavigator, SpanQuery, ListSink>(ref narrow, new SpanQuery(query), min, u, ref sink);
                break;
            default:
                LongWideNavigator wide = WideNavigators.Long(tree.Index);
                WideEngine.Mum<EsaNode64, LongWideNavigator, SpanQuery, ListSink>(ref wide, new SpanQuery(query), min, u, ref sink);
                break;
        }

        return sink.List;
    }

    internal static List<WideMatch> Anchors(EsaSuffixTree tree, ReadOnlySpan<char> query, long min, WideVariant v)
    {
        var sink = new ListSink([]);
        switch (v)
        {
            case WideVariant.Public:
                WideMatching.FindExactMatchAnchors(tree, query, min, ref sink);
                break;
            case WideVariant.Narrow:
                NarrowWideNavigator narrow = WideNavigators.Narrow(tree.Index);
                WideEngine.Anchors<EsaNode, NarrowWideNavigator, SpanQuery, ListSink>(ref narrow, new SpanQuery(query), min, ref sink);
                break;
            default:
                LongWideNavigator wide = WideNavigators.Long(tree.Index);
                WideEngine.Anchors<EsaNode64, LongWideNavigator, SpanQuery, ListSink>(ref wide, new SpanQuery(query), min, ref sink);
                break;
        }

        return sink.List;
    }

    /// <summary>The first longest common substring (length, start in the query, one text position) and every occurrence of the longest ones, by the engine's two passes over one instantiation.</summary>
    internal static (LcsSummary First, LcsListSink Sink) Lcs(EsaSuffixTree tree, ReadOnlySpan<char> query, WideVariant v)
    {
        var sink = new LcsListSink([], []);
        LcsSummary first;
        if (v == WideVariant.Long)
        {
            LongWideNavigator wide = WideNavigators.Long(tree.Index);
            first = WideEngine.LcsFirst<EsaNode64, LongWideNavigator, SpanQuery>(ref wide, new SpanQuery(query));
            if (first.Length > 0) WideEngine.LcsOccurrences<EsaNode64, LongWideNavigator, SpanQuery, LcsListSink>(ref wide, new SpanQuery(query), first.Length, ref sink);
        }
        else
        {
            NarrowWideNavigator narrow = WideNavigators.Narrow(tree.Index);
            first = WideEngine.LcsFirst<EsaNode, NarrowWideNavigator, SpanQuery>(ref narrow, new SpanQuery(query));
            if (first.Length > 0) WideEngine.LcsOccurrences<EsaNode, NarrowWideNavigator, SpanQuery, LcsListSink>(ref narrow, new SpanQuery(query), first.Length, ref sink);
        }

        return (first, sink);
    }

    // ------------------------------------------------------------------------------------------------------------------------ the stream

    /// <summary>Runs a stream over <paramref name="query"/> cut in chunks of <paramref name="chunk"/> symbols (the last chunk first for the reverse strand) and returns what it emitted, in order.</summary>
    internal static List<WideMatch> Stream(EsaSuffixTree tree, MatchKind kind, string query, long min, int chunk, MumUniqueness u = MumUniqueness.Both, MatchOrder order = MatchOrder.TextPosition, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0, long[]? retained = null)
    {
        var sink = new ListSink([]);
        using MatchStream stream = MatchStream.Create(tree, kind, min, u, order, strand, alphabet, queryOffset);
        int count = query.Length == 0 ? 0 : (query.Length + chunk - 1) / chunk;
        for (int i = 0; i < count; i++)
        {
            int index = strand == Strand.Forward ? i : count - 1 - i;
            int from = index * chunk;
            stream.Feed(query.AsSpan(from, Math.Min(chunk, query.Length - from)), ref sink);
            if (retained is not null) retained[0] = Math.Max(retained[0], stream.RetainedSymbols);
        }

        stream.Finish(ref sink);
        return sink.List;
    }

    internal static List<WideMatch> Of(IEnumerable<ProductMatch> matches, Strand strand)
        => [.. matches.Where(m => m.Strand == strand).Select(m => new WideMatch(m.TextStart, m.QueryStart, m.Length))];

    /// <summary>The first difference between two match lists, or null.</summary>
    internal static string? Diff(IReadOnlyList<WideMatch> expected, IReadOnlyList<WideMatch> actual)
    {
        if (expected.SequenceEqual(actual)) return null;
        int i = 0;
        while (i < expected.Count && i < actual.Count && expected[i] == actual[i]) i++;
        return $"{actual.Count} matches against {expected.Count}; first difference at {i}: {(i < actual.Count ? actual[i].ToString() : "(end)")} against {(i < expected.Count ? expected[i].ToString() : "(end)")}";
    }

    /// <summary>The set of distinct longest-common-substring strings and positions of the `int` code in the form of the sink: (query start, text positions) per end, ascending by end.</summary>
    internal static List<(long Query, List<long> Text)> IntLcsEnds(EsaSuffixTree tree, string query)
    {
        var ends = new List<(long Query, List<long> Text)>();
        foreach ((string _, IReadOnlyList<int> inText, IReadOnlyList<int> inOther) in tree.FindAllDistinctLongestCommonSubstrings(query))
        {
            foreach (int q in inOther) ends.Add((q, [.. inText.Select(p => (long)p)]));
        }

        ends.Sort(static (a, b) => a.Query.CompareTo(b.Query));
        return ends;
    }
}
