using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.S3.Wide;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>Which instantiation of the one loop a comparison runs: the public path (it chooses by the index), the loop over the 32-bit views, the loop over the long views.</summary>
internal enum MsVariant
{
    Public,
    Narrow,
    Long,
}

/// <summary>One event of the matching-statistics walk: the query start, the length and the suffix-array interval (an empty match is <c>(start, 0, 0, -1)</c>).</summary>
internal readonly record struct MsEvent(long QueryStart, long Length, long Lo, long Hi)
{
    /// <summary>The number of occurrences, <c>hi - lo + 1</c> (0 for the empty interval of an empty match).</summary>
    internal long Count => Hi - Lo + 1;
}

/// <summary>A sink that keeps the events in a list.</summary>
internal readonly struct MsListSink(List<MsEvent> list) : IMatchingStatisticsSink
{
    internal List<MsEvent> List => list;

    public void Add(long queryStart, long length, long lo, long hi) => list.Add(new MsEvent(queryStart, length, lo, hi));
}

/// <summary>A sink that keeps the strand events in a list.</summary>
internal readonly struct MsStrandListSink(List<StrandMatchingStatistic> list) : IStrandMatchingStatisticsSink
{
    internal List<StrandMatchingStatistic> List => list;

    public void Add(in StrandMatchingStatistic value) => list.Add(value);
}

/// <summary>A sink that sums what a timed walk produces (so that the work is not removed): the lengths and the counts.</summary>
internal struct MsSumSink : IMatchingStatisticsSink
{
    internal long Starts;
    internal long SumLength;
    internal long SumCount;

    public void Add(long queryStart, long length, long lo, long hi)
    {
        Starts++;
        SumLength += length;
        SumCount += hi - lo + 1;
    }
}

/// <summary>The glue of the tests of work package S3.4: the instantiations of the one loop behind one signature, the chunked stream, the comparisons with the S3.1 oracle (they call it, they do not copy it) and the printed line of the registered rows (<c>S34-REPORT</c>).</summary>
internal static class MsRun
{
    /// <summary>Every <see cref="ContainerStride"/>-th case of the default stage is also run over an opened container (the rest in memory only).</summary>
    internal const int ContainerStride = 12;

    internal static readonly MsVariant[] Variants = [MsVariant.Public, MsVariant.Narrow, MsVariant.Long];

    internal static EsaSuffixTree Memory(string text) => EsaSuffixTree.Build(text);

    /// <summary>The same text through a container written and opened by the long entry (null for a text that a container cannot hold: a code unit above 255).</summary>
    internal static EsaSuffixTree? Container(string text)
    {
        if (!SesaTestFile.IsByteText(text)) return null;
        // three kinds by the length of the text: the container read through the inverse suffix array that the pack builds below 2^25 symbols (the policy of the product for every text of these tests),
        // PSI read in place and verified against the suffix array (the path that a container of 2^25 symbols or more takes: NavigationInPlaceFrom 0 forces it), and PSI in place with the RMQ section beside it
        int kind = text.Length % 3;
        if (kind == 0) return StrandSupport.Container(text);
        string path = Path.Combine(Path.GetTempPath(), "ms-ct-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.WriteAllBytes(path, SesaTestFile.Image(LcpChildCase.Of(text), psi: true, rmq: kind == 2));
        try
        {
            return SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 });
        }
        finally
        {
            File.Delete(path);
        }
    }

    /// <summary>True when the instantiation applies to the index: the 32-bit loop serves only an index that the 32-bit forms hold.</summary>
    internal static bool Applies(EsaSuffixTree tree, MsVariant v) => v != MsVariant.Narrow || MsNavigators.UsesNarrow(tree.Index);

    internal static void Report(string definition, string stage, string backing, Tally tally)
        => TestContext.Out.WriteLine($"S34-REPORT definition={definition} stage={stage} backing={backing} cases={tally.Cases} queries={tally.Queries} values={tally.Positions} differences={tally.Differences}");

    /// <summary>The events of one call over the instantiation <paramref name="v"/>.</summary>
    internal static List<MsEvent> Events(EsaSuffixTree tree, ReadOnlySpan<char> query, MsVariant v)
    {
        var sink = new MsListSink([]);
        switch (v)
        {
            case MsVariant.Public:
                MatchingStatistics.Stream(tree, query, ref sink);
                break;
            case MsVariant.Narrow:
                NarrowMsNavigator narrow = MsNavigators.Narrow(tree.Index);
                MsEngine.Run<NarrowMsNavigator, SpanQuery, MsListSink>(ref narrow, new SpanQuery(query), ref sink);
                break;
            default:
                LongMsNavigator wide = MsNavigators.Long(tree.Index);
                MsEngine.Run<LongMsNavigator, SpanQuery, MsListSink>(ref wide, new SpanQuery(query), ref sink);
                break;
        }

        return sink.List;
    }

    /// <summary>The events of the chunked stream: the chunks of <paramref name="chunk"/> symbols in order (the reverse strand from the last chunk to the first), then <c>Finish</c>.</summary>
    internal static List<MsEvent> Chunked(EsaSuffixTree tree, ReadOnlySpan<char> query, int chunk, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0)
    {
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree, strand, alphabet, queryOffset);
        var sink = new MsListSink([]);
        if (strand == Strand.Forward)
        {
            for (int from = 0; from < query.Length; from += chunk) stream.Feed(query.Slice(from, Math.Min(chunk, query.Length - from)), ref sink);
        }
        else
        {
            for (int end = query.Length; end > 0; end -= chunk) stream.Feed(query[Math.Max(0, end - chunk)..end], ref sink);
        }

        stream.Finish(ref sink);
        return sink.List;
    }

    /// <summary>The first difference between the events and the S3.1 oracle (lengths, counts, and the positions of the interval read through the suffix array), or null.</summary>
    internal static string? Diff(MsResult oracle, List<MsEvent> events, EsaSuffixTree tree, bool positions = true, long queryOffset = 0)
    {
        if (events.Count != oracle.Lengths.Length) return $"{events.Count} events against {oracle.Lengths.Length} values";
        long n = tree.Index.TextLength;
        for (int i = 0; i < events.Count; i++)
        {
            MsEvent e = events[i];
            if (e.QueryStart != queryOffset + i) return $"event {i}: query start {e.QueryStart}";
            if (e.Length != oracle.Lengths[i]) return $"event {i}: length {e.Length} against {oracle.Lengths[i]}";
            if (e.Length == 0)
            {
                if ((e.Lo, e.Hi) != (0, -1)) return $"event {i}: the empty match has the interval [{e.Lo}, {e.Hi}], expected [0, -1]";
                continue;
            }

            if (e.Count != oracle.Counts[i]) return $"event {i}: count {e.Count} against {oracle.Counts[i]}";
            if (e.Lo < 1 || e.Hi > n) return $"event {i}: the interval [{e.Lo}, {e.Hi}] is outside the ranks 1 .. {n}";
            if (!positions || !oracle.HasPositions) continue;
            var found = new long[e.Count];
            long written = MatchingStatistics.Locate(tree, e.Lo, e.Hi, 0, found);
            if (written != e.Count) return $"event {i}: Locate wrote {written} of {e.Count}";
            Array.Sort(found);
            if (!found.SequenceEqual(oracle.Positions[i].Select(p => (long)p))) return $"event {i}: positions [{string.Join(',', found)}] against [{string.Join(',', oracle.Positions[i])}]";
        }

        return null;
    }

    /// <summary>The events as the arrays that <c>Fill</c> writes: the lengths and the counts.</summary>
    internal static (long[] Lengths, long[] Counts) Arrays(List<MsEvent> events) => ([.. events.Select(e => e.Length)], [.. events.Select(e => e.Length == 0 ? 0 : e.Count)]);

    /// <summary>The oracle of the reverse strand: the matching statistics of the text against the reverse complement of the query.</summary>
    internal static MsResult ReverseOracle(string text, string query, OracleAlphabet alphabet, bool positions = true)
        => MatchingStatisticsByDefinition.Compute(text, StrandsByDefinition.ReverseComplement(query, alphabet), positions);
}
