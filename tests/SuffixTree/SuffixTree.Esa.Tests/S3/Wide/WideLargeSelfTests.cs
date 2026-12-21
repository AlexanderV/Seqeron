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

    /// <summary>The hand-derived expectations of the three long queries of the MUM cells, at a size where the definition can run: the query is the text, the text extended, the text with its last symbol changed.</summary>
    internal static (string Name, string Query, List<WideMatch> Reference, List<WideMatch> Both) MumCase(PeriodicText t, int which, long min)
    {
        long n = t.N, p = t.P;
        switch (which)
        {
            case 0:
                return ("text", t.Materialize(), [new WideMatch(0, 0, n)], [new WideMatch(0, 0, n)]);
            case 1:
            {
                // (0, q, min(n, n + e - q)) for the multiples q of the period below e + p: the string occurs once in the text exactly when n - len < p
                long e = (2 * p) + 3;
                var reference = new List<WideMatch>();
                for (long q = 0; q < e + p; q += p) reference.Add(new WideMatch(0, q, Math.Min(n, n + e - q)));
                return ("text-extended", t.Word(0, n + e), reference, []);
            }

            default:
            {
                string q = t.Word(0, n - 1) + "c";
                List<WideMatch> unique = p >= 2 ? [new WideMatch(0, 0, n - 1)] : [];
                return ("last-symbol-changed", q, unique, unique);
            }
        }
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
