using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>The tallies of one run, one per definition (the lines <c>S34-REPORT</c> print them).</summary>
internal sealed class MsTallies
{
    private readonly Dictionary<string, Tally> _byDefinition = new(StringComparer.Ordinal);

    internal Tally Of(string definition)
    {
        if (!_byDefinition.TryGetValue(definition, out Tally? t)) _byDefinition[definition] = t = new Tally();
        return t;
    }

    internal long Differences => _byDefinition.Values.Sum(t => t.Differences);

    internal string? First => _byDefinition.Values.Select(t => t.First).FirstOrDefault(f => f is not null);

    internal void Report(string stage, string backing)
    {
        foreach ((string definition, Tally t) in _byDefinition.OrderBy(p => p.Key, StringComparer.Ordinal)) MsRun.Report(definition, stage, backing, t);
    }
}

/// <summary>The comparisons that the default stage and the <c>Exhaustive</c> category share: the product against the S3.1 oracle, its twin, and the pattern search of the index.</summary>
internal static class MsChecks
{
    /// <summary>One case on the forward strand: every instantiation, the three <c>Fill</c> forms, against <c>MatchingStatisticsByDefinition</c> (lengths, counts, positions) and <c>SuffixAutomatonMs</c>.</summary>
    internal static void Forward(MsTallies tallies, QueryCase c, EsaSuffixTree tree, string where, bool positions = true)
    {
        string label = $"{c} {where}";
        MsResult oracle = MatchingStatisticsByDefinition.Compute(c.Text, c.Query, positions);
        foreach (MsVariant v in MsRun.Variants)
        {
            if (!MsRun.Applies(tree, v)) continue;
            Tally tally = tallies.Of($"ms-{v}".ToLowerInvariant());
            List<MsEvent> events = MsRun.Events(tree, c.Query, v);
            tally.Count(1, 1, events.Count);
            if (MsRun.Diff(oracle, events, tree, positions) is { } d) tally.Differ($"{label} [{v}]: {d}");
        }

        Fill(tallies.Of("fill"), c, tree, oracle, label);
        Tally twin = tallies.Of("twin");
        MsResult automaton = SuffixAutomatonMs.Compute(c.Text, c.Query, positions);
        twin.Count(1, 1, c.Query.Length);
        if (MsRun.Diff(automaton, MsRun.Events(tree, c.Query, MsVariant.Public), tree, positions) is { } t) twin.Differ($"{label} [twin]: {t}");
    }

    /// <summary>The three <c>Fill</c> forms against the oracle.</summary>
    internal static void Fill(Tally tally, QueryCase c, EsaSuffixTree tree, MsResult oracle, string label)
    {
        int length = c.Query.Length;
        tally.Count(1, 1, length);
        var ints = new int[length];
        MatchingStatistics.Fill(tree, c.Query, ints);
        var longs = new long[length];
        MatchingStatistics.Fill(tree, c.Query, longs);
        var lengths = new long[length];
        var counts = new long[length];
        MatchingStatistics.Fill(tree, c.Query, Strand.Forward, null, lengths, counts);
        for (int i = 0; i < length; i++)
        {
            if (ints[i] != oracle.Lengths[i]) tally.Differ($"{label}: Fill(int)[{i}] = {ints[i]} against {oracle.Lengths[i]}");
            if (longs[i] != oracle.Lengths[i]) tally.Differ($"{label}: Fill(long)[{i}] = {longs[i]} against {oracle.Lengths[i]}");
            if (lengths[i] != oracle.Lengths[i]) tally.Differ($"{label}: Fill(lengths)[{i}] = {lengths[i]} against {oracle.Lengths[i]}");
            if (counts[i] != oracle.Counts[i]) tally.Differ($"{label}: Fill(counts)[{i}] = {counts[i]} against {oracle.Counts[i]}");
        }
    }

    /// <summary>The interval of every event is the suffix-array interval of the matched string: the positions that <c>Locate</c> reads from it, in suffix-array order, are those that the pattern search of the index returns for the string.</summary>
    internal static void Intervals(Tally tally, QueryCase c, EsaSuffixTree tree, string label)
    {
        List<MsEvent> events = MsRun.Events(tree, c.Query, MsVariant.Public);
        foreach (MsEvent e in events)
        {
            if (e.Length == 0) continue;
            tally.Count(1, 1, e.Count);
            ReadOnlySpan<char> matched = c.Query.AsSpan((int)e.QueryStart, (int)e.Length);
            var fromInterval = new long[e.Count];
            long written = MatchingStatistics.Locate(tree, e.Lo, e.Hi, 0, fromInterval);
            var fromSearch = new long[e.Count + 1];
            long found = tree.Locate(matched, 0, fromSearch);
            if (written != e.Count || found != e.Count || !fromInterval.AsSpan().SequenceEqual(fromSearch.AsSpan(0, (int)e.Count)))
                tally.Differ($"{label}: the interval [{e.Lo}, {e.Hi}] of start {e.QueryStart} length {e.Length} reads {written} positions, the pattern search {found}");
        }
    }

    /// <summary>One strand case on the three modes against the oracle (the forward oracle, the oracle of the reverse complement of the query).</summary>
    internal static void Strands(MsTallies tallies, StrandCase c, EsaSuffixTree tree, string where)
    {
        string label = $"{c} {where}";
        StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
        Tally tally = tallies.Of("strands");
        int refused = StrandSupport.FirstRefused(c.Alphabet, c.Query);
        MsResult forward = MatchingStatisticsByDefinition.Compute(c.Text, c.Query);
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            tally.Count(1, 1, c.Query.Length);
            var sink = new MsStrandListSink([]);
            if (mode != StrandMode.Forward && refused >= 0)
            {
                ArgumentException e = Assert.Throws<ArgumentException>(() => MatchingStatistics.Stream(tree, c.Query, mode, alphabet, ref sink))!;
                if (!StrandSupport.NamesTheLetter(e.Message, c.Query, refused)) tally.Differ($"{label} [{mode}]: the refusal does not name the letter: {e.Message}");
                if (sink.List.Count != 0) tally.Differ($"{label} [{mode}]: {sink.List.Count} events before the refusal");
                continue;
            }

            MatchingStatistics.Stream(tree, c.Query, mode, alphabet, ref sink);
            List<StrandMatchingStatistic> events = sink.List;
            int forwardCount = mode == StrandMode.Reverse ? 0 : c.Query.Length;
            int reverseCount = mode == StrandMode.Forward ? 0 : c.Query.Length;
            if (events.Count != forwardCount + reverseCount)
            {
                tally.Differ($"{label} [{mode}]: {events.Count} events, expected {forwardCount + reverseCount}");
                continue;
            }

            if (forwardCount > 0) CompareStrand(tally, label, mode, [.. events.Take(forwardCount)], forward, Strand.Forward, c.Query.Length);
            if (reverseCount > 0) CompareStrand(tally, label, mode, [.. events.Skip(forwardCount)], MsRun.ReverseOracle(c.Text, c.Query, c.Alphabet), Strand.Reverse, c.Query.Length);
        }
    }

    private static void CompareStrand(Tally tally, string label, StrandMode mode, List<StrandMatchingStatistic> events, MsResult oracle, Strand strand, int queryLength)
    {
        for (int i = 0; i < events.Count; i++)
        {
            StrandMatchingStatistic e = events[i];
            long expectedForward = strand == Strand.Forward ? i : queryLength - (i + oracle.Lengths[i]);
            if (e.Strand != strand || e.QueryStart != i || e.Length != oracle.Lengths[i] || e.ForwardQueryStart != expectedForward || e.Count != oracle.Counts[i])
            {
                tally.Differ($"{label} [{mode}] {strand} #{i}: {e} against length {oracle.Lengths[i]} count {oracle.Counts[i]} forward start {expectedForward}");
                return;
            }

            if (e.Length == 0 && (e.Lo, e.Hi) != (0, -1)) tally.Differ($"{label} [{mode}] {strand} #{i}: the empty match has the interval [{e.Lo}, {e.Hi}]");
        }
    }
}
