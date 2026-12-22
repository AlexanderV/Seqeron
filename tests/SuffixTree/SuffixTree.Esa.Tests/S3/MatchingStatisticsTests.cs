namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, D1: the matching statistics by definition (<see cref="MatchingStatisticsByDefinition"/>) against their hand-computed known answers, the seven
/// edge cases of DEFINITIONS.md that concern ms[], and the twin (a suffix automaton of the reversed text, <see cref="SuffixAutomatonMs"/>) on the
/// generated cases of the default stage. The twin shares no code with the definition and none with the ESA or the Ukkonen tree.
/// </summary>
[TestFixture]
public class MatchingStatisticsTests
{
    [Test]
    public void KnownAnswer_Banana_Bandana()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("banana", "bandana");
        Assert.That(r.Lengths, Is.EqualTo(new[] { 3, 2, 1, 0, 3, 2, 1 }));
        Assert.That(r.Counts, Is.EqualTo(new[] { 1, 2, 2, 0, 2, 2, 3 }));
        Assert.That(r.Positions, Is.EqualTo(new[] { new[] { 0 }, new[] { 1, 3 }, new[] { 2, 4 }, Array.Empty<int>(), new[] { 1, 3 }, new[] { 2, 4 }, new[] { 1, 3, 5 } }));
    }

    [Test]
    public void EdgeCase_TheEmptyQuery_GivesEmptyArrays()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("banana", "");
        Assert.That(r.Lengths, Is.Empty);
        Assert.That(r.Counts, Is.Empty);
        Assert.That(r.Positions, Is.Empty);
    }

    [Test]
    public void EdgeCase_AQueryLongerThanTheText_IsAllowed()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("ab", "ababab");
        Assert.That(r.Lengths, Is.EqualTo(new[] { 2, 1, 2, 1, 2, 1 }));
        Assert.That(r.Counts, Is.EqualTo(new[] { 1, 1, 1, 1, 1, 1 }));
    }

    [Test]
    public void EdgeCase_ALengthOfZero_HasCountZeroAndNoPositions()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("banana", "bandana");
        Assert.That(r.Lengths[3], Is.Zero);
        Assert.That(r.Counts[3], Is.Zero);
        Assert.That(r.Positions[3], Is.Empty);
    }

    [Test]
    public void EmptyText_GivesZeroEverywhere()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("", "abc");
        Assert.That(r.Lengths, Is.EqualTo(new[] { 0, 0, 0 }));
        Assert.That(r.Counts, Is.EqualTo(new[] { 0, 0, 0 }));
    }

    [Test]
    public void OverlappingOccurrences_AreAllCounted()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("aaaa", "aaa");
        Assert.That(r.Lengths, Is.EqualTo(new[] { 3, 2, 1 }));
        Assert.That(r.Counts, Is.EqualTo(new[] { 2, 3, 4 }));
        Assert.That(r.Positions[1], Is.EqualTo(new[] { 0, 1, 2 }));
    }

    [Test]
    public void Letters_AreNotCaseFolded_AndNAndIupacAreOrdinary()
    {
        MsResult r = MatchingStatisticsByDefinition.Compute("ACNGT", "aNRGT");
        Assert.That(r.Lengths, Is.EqualTo(new[] { 0, 1, 0, 2, 1 }));
        Assert.That(r.Positions[1], Is.EqualTo(new[] { 2 }));
    }

    [TestCase("banana", "bandana")]
    [TestCase("ab", "ababab")]
    [TestCase("", "abc")]
    [TestCase("banana", "")]
    [TestCase("aaaa", "aaa")]
    [TestCase("mississippi", "missouri")]
    public void TheAutomaton_GivesTheKnownAnswersToo(string text, string query)
    {
        MsResult a = MatchingStatisticsByDefinition.Compute(text, query);
        MsResult b = SuffixAutomatonMs.Compute(text, query, true);
        Assert.That(a.FirstDifference(b), Is.Null);
    }

    [Test]
    public void TheAutomaton_EqualsTheDefinition_OnTheGeneratedCases()
    {
        var tally = new Tally();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            MsResult a = MatchingStatisticsByDefinition.Compute(c.Text, c.Query);
            MsResult b = SuffixAutomatonMs.Compute(c.Text, c.Query, true);
            tally.Count(1, 1, a.PositionTotal + (3L * a.Lengths.Length));
            string? d = a.FirstDifference(b);
            if (d is not null) tally.Differ($"{c}: {d}");
        }

        S31Report.Print("D1 ms", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    [Test]
    public void TheAutomaton_EqualsTheDefinition_OnTheLargerFamily_LengthsAndCounts()
    {
        var tally = new Tally();
        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 24))
        {
            MsResult a = MatchingStatisticsByDefinition.Compute(c.Text, c.Query, false);
            MsResult b = SuffixAutomatonMs.Compute(c.Text, c.Query, false);
            tally.Count(1, 1, 2L * a.Lengths.Length);
            string? d = a.FirstDifference(b);
            if (d is not null) tally.Differ($"{c}: {d}");
        }

        S31Report.Print("D1 ms (larger)", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(0));
    }
}
