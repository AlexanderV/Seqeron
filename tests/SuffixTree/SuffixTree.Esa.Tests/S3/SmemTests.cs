using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, D2: the three definitions of the supermaximal exact matches (Li's definition over all occurring query intervals, the rule on ms[], the MEM
/// containment rule over <c>FindMaximalExactMatchesByDefinition</c>) against the known answers and against each other.
/// </summary>
[TestFixture]
public class SmemTests
{
    private static string Show(IReadOnlyList<QueryInterval> l) => string.Join(' ', l.Select(x => $"({x.Start},{x.Length})"));

    [Test]
    public void KnownAnswer_Banana_Bandana()
    {
        IReadOnlyList<SmemHit> hits = SmemByDefinition.Hits("banana", "bandana", 1);
        Assert.That(hits, Has.Count.EqualTo(2));
        Assert.That((hits[0].QueryStart, hits[0].Length, hits[0].Count, hits[0].Positions), Is.EqualTo((0, 3, 1, new[] { 0 })));
        Assert.That((hits[1].QueryStart, hits[1].Length, hits[1].Count, hits[1].Positions), Is.EqualTo((4, 3, 2, new[] { 1, 3 })));
    }

    [Test]
    public void AMemThatIsNotASmem_IsDropped_ByAllThreeDefinitions()
    {
        const string text = "abcdxbcx", query = "abcd";
        IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> mems = SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), query, 1);
        Assert.That(mems.Any(m => m is { PositionInText: 5, PositionInQuery: 1, Length: 2 }), Is.True, "the MEM (5, 1, 2) is in the MEM list");
        Assert.That(Show(SmemByDefinition.ByLiDefinition(text, query, 1)), Is.EqualTo("(0,4)"));
        Assert.That(Show(SmemByDefinition.ByRuleOnMs(MatchingStatisticsByDefinition.Compute(text, query).Lengths, 1)), Is.EqualTo("(0,4)"));
        Assert.That(Show(SmemByDefinition.ByMemContainment(text, query, 1)), Is.EqualTo("(0,4)"));
    }

    [Test]
    public void TheEmptyQuery_AndAnEmptyText_GiveNoSmem()
    {
        Assert.That(SmemByDefinition.ByLiDefinition("banana", "", 1), Is.Empty);
        Assert.That(SmemByDefinition.ByRuleOnMs([], 1), Is.Empty);
        Assert.That(SmemByDefinition.ByMemContainment("banana", "", 1), Is.Empty);
        Assert.That(SmemByDefinition.ByLiDefinition("", "abc", 1), Is.Empty);
        Assert.That(SmemByDefinition.ByMemContainment("", "abc", 1), Is.Empty);
    }

    [Test]
    public void AMinimumLengthBelowOne_IsRefused()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => SmemByDefinition.ByLiDefinition("ab", "ab", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SmemByDefinition.ByRuleOnMs([1], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SmemByDefinition.ByMemContainment("ab", "ab", 0));
    }

    [Test]
    public void TheMinimumLength_FiltersWithoutChangingTheRest()
    {
        const string text = "banana", query = "bandana";
        Assert.That(Show(SmemByDefinition.ByLiDefinition(text, query, 3)), Is.EqualTo("(0,3) (4,3)"));
        Assert.That(Show(SmemByDefinition.ByLiDefinition(text, query, 4)), Is.Empty);
    }

    [Test]
    public void TheThreeDefinitions_Agree_OnTheGeneratedCases()
    {
        var tally = new Tally();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckCase(tally, c);
        }

        S31Report.Print("D2 smem", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    /// <summary>One case: the three sets, the rule on the automaton's ms[], the hits against the ms[] positions, and the commutation with the minimum length.</summary>
    internal static void CheckCase(Tally tally, QueryCase c)
    {
        IReadOnlyList<QueryInterval> li = SmemByDefinition.ByLiDefinition(c.Text, c.Query, c.MinLength);
        MsResult ms = MatchingStatisticsByDefinition.Compute(c.Text, c.Query, true);
        IReadOnlyList<QueryInterval> rule = SmemByDefinition.ByRuleOnMs(ms.Lengths, c.MinLength);
        IReadOnlyList<QueryInterval> ruleAutomaton = SmemByDefinition.ByRuleOnMs(SuffixAutomatonMs.Compute(c.Text, c.Query, false).Lengths, c.MinLength);
        IReadOnlyList<QueryInterval> mem = SmemByDefinition.ByMemContainment(c.Text, c.Query, c.MinLength);
        tally.Count(1, 1, li.Count + rule.Count + mem.Count + ms.Lengths.Length);
        if (!li.SequenceEqual(rule)) tally.Differ($"{c}: Li {Show(li)} against the rule on ms {Show(rule)}");
        if (!li.SequenceEqual(ruleAutomaton)) tally.Differ($"{c}: Li {Show(li)} against the rule on the automaton's ms {Show(ruleAutomaton)}");
        if (!li.SequenceEqual(mem)) tally.Differ($"{c}: Li {Show(li)} against the MEM containment {Show(mem)}");
        IReadOnlyList<SmemHit> hits = SmemByDefinition.Hits(c.Text, c.Query, c.MinLength);
        if (hits.Count != li.Count) tally.Differ($"{c}: {hits.Count} hits for {li.Count} intervals");
        else
        {
            for (int k = 0; k < hits.Count; k++)
            {
                SmemHit h = hits[k];
                if (h.QueryStart != li[k].Start || h.Length != li[k].Length || h.Count != ms.Counts[h.QueryStart] || !h.Positions.SequenceEqual(ms.Positions[h.QueryStart]))
                    tally.Differ($"{c}: the hit {k} (start {h.QueryStart}, length {h.Length}) does not match ms[]");
            }
        }

        if (c.MinLength > 1)
        {
            QueryInterval[] all = [.. SmemByDefinition.ByLiDefinition(c.Text, c.Query, 1).Where(x => x.Length >= c.MinLength)];
            if (!all.SequenceEqual(li)) tally.Differ($"{c}: the minimum length {c.MinLength} does not commute with the filter");
        }
    }
}
