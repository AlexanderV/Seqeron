namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, row R2 in the <c>Exhaustive</c> category: every definition against its twin on at least 10^5 cases each (all strings of two and three letters up to small
/// lengths, then generated cases of the families of <see cref="S3Cases"/>, then a larger family). The counts of cases, texts, queries and positions are printed
/// per definition (lines <c>S31-REPORT</c>). Heavy; explicit, category <c>Exhaustive</c>.
/// </summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: at least 10^5 cases per definition (work package S3.1); run with --filter Category=Exhaustive")]
public class S3ExhaustiveTests
{
    private const int Cases = 100_000;

    private static void Finish(string definition, Tally tally, int minimum = Cases)
    {
        S31Report.Print(definition, "exhaustive", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(minimum), definition);
    }

    private static IEnumerable<QueryCase> QueryStream()
    {
        foreach (QueryCase c in S3Cases.Enumerated(2, 7, 6)) yield return c;
        foreach (QueryCase c in S3Cases.Enumerated(3, 4, 4)) yield return c;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases)) yield return c;
    }

    [Test]
    public void D1_MatchingStatistics_EqualTheSuffixAutomaton()
    {
        var tally = new Tally();
        foreach (QueryCase c in QueryStream())
        {
            MsResult a = MatchingStatisticsByDefinition.Compute(c.Text, c.Query);
            MsResult b = SuffixAutomatonMs.Compute(c.Text, c.Query, true);
            tally.Count(1, 1, a.PositionTotal + (3L * a.Lengths.Length));
            string? d = a.FirstDifference(b);
            if (d is not null) tally.Differ($"{c}: {d}");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Exhaustive, 120))
        {
            MsResult a = MatchingStatisticsByDefinition.Compute(c.Text, c.Query, false);
            MsResult b = SuffixAutomatonMs.Compute(c.Text, c.Query, false);
            tally.Count(1, 1, 2L * a.Lengths.Length);
            string? d = a.FirstDifference(b);
            if (d is not null) tally.Differ($"{c}: {d}");
        }

        Finish("D1 ms", tally);
    }

    [Test]
    public void D2_TheThreeSmemDefinitions_Agree()
    {
        var tally = new Tally();
        foreach (QueryCase c in QueryStream()) SmemTests.CheckCase(tally, c);
        Finish("D2 smem", tally);
    }

    [Test]
    public void D3a_ComplementTablesAndReverseComplement_EqualTheirTwin()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Exhaustive, Cases))
        {
            foreach (string s in new[] { c.Text, c.Pattern })
            {
                bool refused = !StrandsByDefinition.TryReverseComplement(s, c.Alphabet, out string? rc);
                string? twin = IupacTwin.TryReverseComplement(s, c.Alphabet.Name == "Rna");
                tally.Count(1, 0, s.Length);
                if (refused != (twin is null)) tally.Differ($"{c}: refusal differs for '{s}'");
                else if (!refused && !string.Equals(rc, twin, StringComparison.Ordinal)) tally.Differ($"{c}: rc of '{s}' is '{rc}' against '{twin}'");
            }
        }

        Finish("D3a complement / rc", tally, 2 * Cases);
    }

    [Test]
    public void D3b_StrandHits_EqualTheScanOfTheReverseText()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Exhaustive, Cases)) StrandTests.CheckHits(tally, c);
        Finish("D3b strand hits", tally, 3 * Cases);
    }

    [Test]
    public void D3c_StrandMatches_EqualTheDiagonalRunTwin()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Exhaustive, Cases)) StrandTests.CheckMatches(tally, c);
        Finish("D3c strand matches", tally, 9 * Cases);
    }

    [Test]
    public void D4a_TheDocumentMap_EqualsTheBinarySearch()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Exhaustive, Cases))
        {
            CollectionTests.CheckMap(tally, c, '#');
            CollectionTests.CheckMap(tally, c, null);
        }

        Finish("D4a layout / DocumentOf", tally, 2 * Cases);
    }

    [Test]
    public void D4b_HitsListingAndCounting_EqualTheirTwins()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Exhaustive, Cases)) CollectionTests.CheckHits(tally, c);
        Finish("D4b hits / listing / counting", tally);
    }

    [Test]
    public void D4c_TheBorderFilter_EqualsTheScanOfEachDocument()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Exhaustive, Cases)) CollectionTests.CheckBorder(tally, c);
        Finish("D4c border filter", tally);
    }

    [Test]
    public void D4d_KCommonSubstrings_EqualTheByLengthTraversal()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Exhaustive, Cases)) CollectionTests.CheckKCommon(tally, c);
        Finish("D4d k-common", tally);
    }
}
