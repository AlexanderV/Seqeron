using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, registered row R3, first half: the closed forms of <see cref="PeriodicOracle"/> against the by-definition code and against the 64-bit walk over a real index, at n up to a few hundred, for the three families and queries of every kind.</summary>
[TestFixture]
public class WideLargeSelfTests
{
    internal static IEnumerable<PeriodicText> Texts()
    {
        foreach (long n in new long[] { 1, 2, 5, 12, 40, 97, 300 })
        {
            yield return PeriodicText.APower(n);
            yield return PeriodicText.Ab(n - (n % 2));
            foreach (long k in new long[] { 2, 3, 7, 20 }) yield return PeriodicText.AkB(n, k);
        }
    }

    /// <summary>The queries that the large cells use, as functions of the text (the closed forms are tested on the same shapes).</summary>
    internal static IEnumerable<(string Name, string Query)> Queries(PeriodicText t, int length = 60)
    {
        long p = t.P;
        long phase = p > 3 ? 3 : 0;
        yield return ("factor", t.Word(phase, length));
        yield return ("tail-then-head", t.Word(Math.Max(0, t.N - (length / 2)), Math.Min(length / 2, t.N)) + "c" + t.Word(0, Math.Min(length / 2, t.N)));
        var rng = new SplitMix64((ulong)(t.N + (t.P * 31)));
        yield return ("random-ab", new string(Enumerable.Range(0, length).Select(_ => rng.Next() % 5 == 0 ? 'b' : 'a').ToArray()));
        yield return ("with-c", t.Word(phase, length / 2) + "c" + t.Word(phase + 1, length / 2));
    }

    /// <summary>The queries of the Large MEM and LCS cells, with the minimum length that keeps the walk short (only the starts whose match is nearly the whole piece visit the leaves of a subtree of up to n leaves): a factor, the end of the text then a symbol that is not in it then the start, two factors apart a symbol that is not in the text.</summary>
    internal static IEnumerable<(string Name, string Query, long Min)> CellQueries(PeriodicText t, int length)
    {
        long phase = t.P > 3 ? 3 : 0;
        int half = length / 2;
        yield return ("factor", t.Word(phase, length), length - 3);
        yield return ("tail-then-head", t.Word(Math.Max(0, t.N - half), Math.Min(half, t.N)) + "c" + t.Word(0, Math.Min(half, t.N)), half - 3);
        yield return ("with-c", t.Word(phase, half) + "c" + t.Word(phase + 1, half), half - 3);
    }

    [Test]
    public void TheCellQueriesOfTheLargeTests_EqualTheDefinition_AtSmallN()
    {
        var tallies = new Tallies();
        foreach (PeriodicText t in new[] { PeriodicText.APower(700), PeriodicText.Ab(700), PeriodicText.AkB(1500, 7), PeriodicText.AkB(1500, 30) })
        {
            string text = t.Materialize();
            using EsaSuffixTree tree = WideRun.Memory(text);
            foreach ((string name, string q, long min) in CellQueries(t, 120))
            {
                Tally tm = tallies.Of("closed-form-cells-mem");
                List<WideMatch> definition = WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), q, (int)min));
                tm.Count(1, 1, definition.Count);
                if (WideRun.Diff(definition, PeriodicOracle.Explicit(t, q, min)) is { } d) tm.Differ($"{t} {name} min {min}: {d}");
                MemSummary summary = PeriodicOracle.Summary(PeriodicOracle.MemGroups(t, q, min));
                if (summary.Count != definition.Count) tm.Differ($"{t} {name}: the count of the summary");
                foreach (WideVariant v in WideRun.Variants)
                {
                    if (WideRun.Diff(definition, WideRun.Mem(tree, q, min, v)) is { } e) tm.Differ($"{t} {name} [{v}]: {e}");
                }

                Assert.That(definition, Is.Not.Empty, $"{t} {name}: the cell must have matches to be a check");
            }
        }

        tallies.Report("default", "closed-form");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void TheClosedFormMatches_EqualTheDefinition_AtSmallN()
    {
        var tallies = new Tallies();
        foreach (PeriodicText t in Texts())
        {
            if (t.N == 0) continue;
            string text = t.Materialize();
            foreach ((string name, string q) in Queries(t))
            {
                foreach (long min in new long[] { 1, 2, 5, t.P + 1 })
                {
                    Tally tm = tallies.Of("closed-form-mem");
                    List<WideMatch> definition = WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), q, (int)min));
                    List<MemGroup> groups = PeriodicOracle.MemGroups(t, q, min);
                    List<WideMatch> closed = PeriodicOracle.Explicit(t, q, min);
                    tm.Count(1, 1, definition.Count);
                    if (WideRun.Diff(definition, closed) is { } d) tm.Differ($"{t} {name} min {min}: {d}");
                    MemSummary s = PeriodicOracle.Summary(groups);
                    if (s.Count != definition.Count || s.SumText != definition.Aggregate((Int128)0, (a, m) => a + m.PositionInText) || s.SumQuery != definition.Aggregate((Int128)0, (a, m) => a + m.PositionInQuery) || s.SumLength != definition.Aggregate((Int128)0, (a, m) => a + m.Length)
                        || !s.First.SequenceEqual(definition.Take(16)) || !s.Last.SequenceEqual(definition.TakeLast(16)))
                        tm.Differ($"{t} {name} min {min}: the summary of the groups differs from the definition's list");
                }

                Tally tl = tallies.Of("closed-form-lcs");
                using EsaSuffixTree tree = WideRun.Memory(text);
                (long length, List<LcsGroup> ends) = PeriodicOracle.Lcs(t, q);
                (string s2, IReadOnlyList<long> inText, IReadOnlyList<long> inOther) = WideMatching.FindAllLongestCommonSubstrings(tree, q.AsSpan());
                var distinct = WideMatching.FindAllDistinctLongestCommonSubstrings(tree, q.AsSpan());
                tl.Count(1, 1, ends.Count);
                if (length != s2.Length) tl.Differ($"{t} {name}: length {length} against {s2.Length}");
                List<long> starts = [.. distinct.SelectMany(g => g.PositionsInOther).Order()];
                if (!starts.SequenceEqual(ends.Select(e => e.Query))) tl.Differ($"{t} {name}: the ends");
                foreach (LcsGroup e in ends)
                {
                    var group = distinct.FirstOrDefault(g => g.PositionsInOther.Contains(e.Query));
                    if (group.PositionsInText is null || group.PositionsInText.Count != e.Count || group.PositionsInText.Aggregate((Int128)0, (a, p) => a + p) != e.SumText || group.PositionsInText.Min() != e.MinText || group.PositionsInText.Max() != e.MaxText)
                        tl.Differ($"{t} {name}: the text positions of the end {e.Query}");
                }
            }
        }

        tallies.Report("default", "closed-form");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("closed-form-mem").Cases, Is.GreaterThan(400));
    }

    /// <summary>The queries of the Large anchor cells: the cell queries (a factor, the end of the text then a symbol that is not in it then the start, a symbol that is not in the text between two factors) with the minimum of the MEM cells and with a minimum of 10, and a random word over a and b (many short runs).</summary>
    internal static IEnumerable<(string Name, string Query, long Min)> AnchorQueries(PeriodicText t, int length)
    {
        foreach ((string name, string query, long min) in CellQueries(t, length))
        {
            yield return (name, query, min);
            yield return (name + "-min10", query, 10);
        }

        var rng = new SplitMix64((ulong)(t.N + (t.P * 31)));
        yield return ("random-ab", new string(Enumerable.Range(0, length).Select(_ => rng.Next() % 5 == 0 ? 'b' : 'a').ToArray()), 6);
    }

    [Test]
    public void TheClosedFormAnchors_EqualTheIntCode_AtSmallN()
    {
        var tallies = new Tallies();
        var cases = new List<(PeriodicText T, string Name, string Query, long Min)>();
        foreach (PeriodicText t in Texts())
        {
            if (t.N == 0) continue;
            foreach ((string name, string q) in Queries(t))
            {
                foreach (long min in new long[] { 1, 2, 5, t.P + 1 }) cases.Add((t, name, q, min));
            }
        }

        foreach (PeriodicText t in new[] { PeriodicText.APower(700), PeriodicText.Ab(700), PeriodicText.AkB(1500, 7), PeriodicText.AkB(1500, 30) })
        {
            foreach ((string name, string q, long min) in AnchorQueries(t, 120)) cases.Add((t, name, q, min));
        }

        foreach (IGrouping<PeriodicText, (PeriodicText T, string Name, string Query, long Min)> group in cases.GroupBy(c => c.T))
        {
            string text = group.Key.Materialize();
            using EsaSuffixTree tree = WideRun.Memory(text);
            foreach ((PeriodicText t, string name, string q, long min) in group)
            {
                Tally ta = tallies.Of("closed-form-anchors");
                List<WideMatch> integer = WideRun.IntAnchors(tree, q, (int)min);
                List<(long Query, long Length)> closed = PeriodicOracle.Anchors(t, q, min);
                ta.Count(1, 1, integer.Count);
                if (!integer.Select(m => (m.PositionInQuery, m.Length)).SequenceEqual(closed)) ta.Differ($"{t} {name} min {min}: the anchors {integer.Count} against {closed.Count}");
                foreach (WideVariant v in WideRun.Variants)
                {
                    List<WideMatch> wide = WideRun.Anchors(tree, q, min, v);
                    if (WideRun.Diff(integer, wide) is { } d) ta.Differ($"{t} {name} min {min} [{v}]: {d}");
                    foreach (WideMatch m in wide)
                    {
                        if (!PeriodicOracle.OccursAt(t, m.PositionInText, q, m.PositionInQuery, m.Length)) ta.Differ($"{t} {name} min {min} [{v}]: the text position {m.PositionInText} of the anchor at {m.PositionInQuery}");
                    }
                }
            }
        }

        tallies.Report("default", "closed-form");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("closed-form-anchors").Cases, Is.GreaterThan(300));
    }

    [Test]
    public void TheClosedFormMatches_EqualTheWideWalkOverARealIndex_AtSmallN()
    {
        var tallies = new Tallies();
        foreach (PeriodicText t in Texts())
        {
            string text = t.Materialize();
            using EsaSuffixTree tree = WideRun.Memory(text);
            foreach ((string name, string q) in Queries(t))
            {
                Tally tm = tallies.Of("closed-form-vs-wide-mem");
                tm.Count(1, 1, 1);
                foreach (WideVariant v in WideRun.Variants)
                {
                    if (WideRun.Diff(PeriodicOracle.Explicit(t, q, 3), WideRun.Mem(tree, q, 3, v)) is { } d) tm.Differ($"{t} {name} [{v}]: {d}");
                }
            }
        }

        tallies.Report("default", "closed-form");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    /// <summary>The hand-derived expectations of the long queries of the MUM cells (no query is built: at 2^31 symbols there is none): the query is the text, the text extended, the text with its last symbol changed.</summary>
    internal static (string Name, List<WideMatch> Reference, List<WideMatch> Both) MumExpected(PeriodicText t, int which)
    {
        long n = t.N, p = t.P;
        switch (which)
        {
            case 0:
                return ("text", [new WideMatch(0, 0, n)], [new WideMatch(0, 0, n)]);
            case 1:
            {
                // (0, q, min(n, n + e - q)) for the multiples q of the period below e + p: the string occurs once in the text exactly when n - len < p
                long e = (2 * p) + 3;
                var reference = new List<WideMatch>();
                for (long q = 0; q < e + p; q += p) reference.Add(new WideMatch(0, q, Math.Min(n, n + e - q)));
                return ("text-extended", reference, []);
            }

            default:
            {
                List<WideMatch> unique = p >= 2 ? [new WideMatch(0, 0, n - 1)] : [];
                return ("last-symbol-changed", unique, unique);
            }
        }
    }

    /// <summary>The query of the case <paramref name="which"/> as a string (small n only).</summary>
    internal static string MumQuery(PeriodicText t, int which) => which switch
    {
        0 => t.Materialize(),
        1 => t.Word(0, t.N + (2 * t.P) + 3),
        _ => t.Word(0, t.N - 1) + "c",
    };

    internal static (string Name, string Query, List<WideMatch> Reference, List<WideMatch> Both) MumCase(PeriodicText t, int which, long min)
    {
        (string name, List<WideMatch> reference, List<WideMatch> both) = MumExpected(t, which);
        return (name, MumQuery(t, which), reference, both);
    }

    [Test]
    public void TheHandDerivedMumSets_EqualTheDefinition_AtSmallN()
    {
        var tallies = new Tallies();
        foreach (long n in new long[] { 12, 40, 97, 200 })
        {
            foreach (PeriodicText t in new[] { PeriodicText.APower(n), PeriodicText.Ab(n - (n % 2)), PeriodicText.AkB(n, 5) })
            {
                string text = t.Materialize();
                long min = t.P + 1;
                if (min > t.N - 2) continue;
                for (int which = 0; which < 3; which++)
                {
                    (string name, string q, List<WideMatch> reference, List<WideMatch> both) = MumCase(t, which, min);
                    Tally tt = tallies.Of("closed-form-mum");
                    tt.Count(1, 1, reference.Count + both.Count);
                    var source = new StringTextSource(text);
                    if (WideRun.Diff(WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, q, (int)min, MumUniqueness.Reference)), reference) is { } d1) tt.Differ($"{t} {name} reference: {d1}");
                    if (WideRun.Diff(WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, q, (int)min, MumUniqueness.Both)), both) is { } d2) tt.Differ($"{t} {name} both: {d2}");
                }
            }
        }

        tallies.Report("default", "closed-form");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("closed-form-mum").Cases, Is.GreaterThan(20));
    }
}
