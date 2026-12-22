using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, D4: the collection oracles of ADR-006 section 6 against hand-computed answers and their twins: the builder and the document map (a linear scan
/// against a binary search), the hits per document, the listing and counting of the distinct documents (a set against a stamp array), the border filter of
/// the legacy form (a filtered scan against the scan of each document) and the k-common substrings (all substrings against a by-length traversal, with
/// <c>FindLongestCommonSubstrings</c> of the Ukkonen-based code as a differential).
/// </summary>
[TestFixture]
public class CollectionTests
{
    private static readonly string[] Sample = ["ab", "", "c", "bab"];

    private static string Pos(CollectionLayout c)
        => string.Join(' ', Enumerable.Range(0, c.Text.Length).Select(p => CollectionsByDefinition.TryDocumentOf(c, p, out int d, out long o) ? $"({d},{o})" : "none"));

    // ---------------------------------------------------------------------------------------------------------------------------- the layout

    [Test]
    public void KnownAnswer_TheSeparatedLayout()
    {
        CollectionLayout c = CollectionsByDefinition.Build(Sample, '#');
        Assert.That(c.Text, Is.EqualTo("ab##c#bab"));
        Assert.That(c.Starts, Is.EqualTo(new long[] { 0, 3, 4, 6 }));
        Assert.That(c.Lengths, Is.EqualTo(new[] { 2, 0, 1, 3 }));
        Assert.That(Pos(c), Is.EqualTo("(0,0) (0,1) none none (2,0) none (3,0) (3,1) (3,2)"));
    }

    [Test]
    public void KnownAnswer_TheSeparatorFreeLayout()
    {
        CollectionLayout c = CollectionsByDefinition.Build(Sample, null);
        Assert.That(c.Text, Is.EqualTo("abcbab"));
        Assert.That(c.Starts, Is.EqualTo(new long[] { 0, 2, 2, 3 }));
        Assert.That(Pos(c), Is.EqualTo("(0,0) (0,1) (2,0) (3,0) (3,1) (3,2)"));
    }

    [Test]
    public void EdgeCase_ASeparatorPosition_HasNoDocument()
    {
        CollectionLayout c = CollectionsByDefinition.Build(Sample, '#');
        Assert.That(CollectionsByDefinition.TryDocumentOf(c, 2, out _, out _), Is.False);
        Assert.That(CollectionsByDefinition.TryDocumentOf(c, 3, out _, out _), Is.False, "position 3 is a separator, although the empty document 1 starts there");
        Assert.That(CollectionsByDefinition.TryDocumentOf(c, 5, out _, out _), Is.False);
        Assert.That(CollectionsTwin.TryDocumentOfByBinarySearch(CollectionsTwin.Starts(Sample, '#'), c.Lengths, 3, out _, out _), Is.False);
    }

    [Test]
    public void TheEmptyCollection_AndASingleDocument()
    {
        Assert.That(CollectionsByDefinition.Build([], '#').Text, Is.Empty);
        CollectionLayout one = CollectionsByDefinition.Build(["abc"], '#');
        Assert.That(one.Text, Is.EqualTo("abc"), "no separator after the last document, none for a single one");
        CollectionLayout empties = CollectionsByDefinition.Build(["", ""], '#');
        Assert.That(empties.Text, Is.EqualTo("#"));
        Assert.That(CollectionsByDefinition.TryDocumentOf(empties, 0, out _, out _), Is.False);
    }

    [Test]
    public void PositionsOutsideTheText_AndOffsetsOutsideADocument_AreRefused()
    {
        CollectionLayout c = CollectionsByDefinition.Build(Sample, '#');
        Assert.Throws<ArgumentOutOfRangeException>(() => CollectionsByDefinition.TryDocumentOf(c, -1, out _, out _));
        Assert.Throws<ArgumentOutOfRangeException>(() => CollectionsByDefinition.TryDocumentOf(c, 9, out _, out _));
        Assert.Throws<ArgumentOutOfRangeException>(() => CollectionsByDefinition.PositionOf(c, 0, 2), "the offset equal to the length is the separator");
        Assert.Throws<ArgumentOutOfRangeException>(() => CollectionsByDefinition.PositionOf(c, 1, 0), "an empty document has no offset");
        Assert.Throws<ArgumentOutOfRangeException>(() => CollectionsByDefinition.PositionOf(c, 4, 0));
        Assert.That(CollectionsByDefinition.PositionOf(c, 3, 2), Is.EqualTo(8));
    }

    [Test]
    public void ADocumentThatHoldsTheSeparator_IsRefusedByName()
    {
        var ex = Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Build(["ab", "c#d"], '#'));
        Assert.That(ex!.Message, Does.Contain("document 1").And.Contain("offset 1").And.Contain("'#'"));
        Assert.That(CollectionsByDefinition.Build(["ab", "c#d"], null).Text, Is.EqualTo("abc#d"), "the separator-free form has no separator to protect");
        Assert.That(CollectionsByDefinition.Build(["ab", "c#d"], '|').Text, Is.EqualTo("ab|c#d"), "the separator is a parameter");
    }

    // added by the orchestrator's verification of S3.1: a mutant that refused the separator only from offset 1 on survived the package's own audit
    [TestCase("#ab", 0)]
    [TestCase("a#b", 1)]
    [TestCase("ab#", 2)]
    [TestCase("#", 0)]
    public void ASeparatorAtAnyOffsetOfADocument_IsRefusedWithItsOffset(string document, int offset)
    {
        var inside = Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Build(["x", document, "y"], '#'));
        Assert.That(inside!.Message, Does.Contain("document 1").And.Contain($"offset {offset}"));
        var alone = Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Build([document], '#'));
        Assert.That(alone!.Message, Does.Contain("document 0").And.Contain($"offset {offset}"));
    }

    [Test]
    public void TheDocumentMap_EqualsItsTwin_AndRoundTrips_OnTheGeneratedCollections()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            foreach (char? sep in new char?[] { '#', null })
            {
                CheckMap(tally, c, sep);
            }
        }

        S31Report.Print("D4a layout / DocumentOf", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    internal static void CheckMap(Tally tally, CollectionCase c, char? separator)
    {
        CollectionLayout layout = CollectionsByDefinition.Build(c.Documents, separator);
        long[] twinStarts = CollectionsTwin.Starts(c.Documents, separator);
        if (!twinStarts.SequenceEqual(layout.Starts)) tally.Differ($"{c}: the starts {string.Join(',', layout.Starts)} against the twin {string.Join(',', twinStarts)}");
        string joined = separator is { } s ? string.Join(s, c.Documents) : string.Concat(c.Documents);
        tally.Count(1, 0, layout.Text.Length);
        if (!string.Equals(layout.Text, joined, StringComparison.Ordinal)) tally.Differ($"{c}: the text is not the join");
        for (int p = 0; p < layout.Text.Length; p++)
        {
            bool a = CollectionsByDefinition.TryDocumentOf(layout, p, out int da, out long oa);
            bool b = CollectionsTwin.TryDocumentOfByBinarySearch(twinStarts, layout.Lengths, p, out int db, out long ob);
            if (a != b || (a && (da != db || oa != ob))) { tally.Differ($"{c} separator {separator}: position {p}: ({da},{oa}) against the binary search ({db},{ob})"); break; }
            if (a)
            {
                if (CollectionsByDefinition.PositionOf(layout, da, oa) != p) { tally.Differ($"{c}: PositionOf(DocumentOf({p})) is not {p}"); break; }
                if (layout.Text[p] != c.Documents[da][(int)oa]) { tally.Differ($"{c}: the letter at {p} is not the letter of its document"); break; }
            }
            else if (separator is { } sep && layout.Text[p] != sep) { tally.Differ($"{c}: position {p} has no document and is not a separator"); break; }
        }

        for (int k = 0; k < layout.Count; k++)
        {
            foreach (long o in new[] { 0L, layout.Lengths[k] - 1L, layout.Lengths[k], layout.Lengths[k] + 1L })
            {
                bool twinValid = CollectionsTwin.IsLetterOfDocument(twinStarts, layout.Lengths, k, o);
                bool defValid = !Refuses(() => CollectionsByDefinition.PositionOf(layout, k, o));
                if (twinValid != defValid) tally.Differ($"{c}: PositionOf({k}, {o}) is {(defValid ? "accepted" : "refused")} and the binary search says {(twinValid ? "a letter" : "no letter")}");
            }
        }

        string[]? back = separator is { } s2 ? CollectionsTwin.SplitAtSeparator(layout.Text, s2, layout.Count) : null;
        if (back is not null && !back.SequenceEqual(c.Documents)) tally.Differ($"{c}: the text does not split back into the documents");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- hits, listing, counting

    private static string Hits(IReadOnlyList<DocHit> l) => string.Join(' ', l.Select(h => $"{(h.Strand == OracleStrand.Forward ? 'F' : 'R')}({h.Document},{h.Offset}/{h.StrandOffset})"));

    [Test]
    public void KnownAnswer_TheHitsPerDocument_TheListing_AndTheCount()
    {
        CollectionLayout c = CollectionsByDefinition.Build(Sample, '#');
        Assert.That(Hits(CollectionsByDefinition.Hits(c, "b", OracleStrandMode.Forward, null)), Is.EqualTo("F(0,1/1) F(3,0/0) F(3,2/2)"));
        Assert.That(CollectionsByDefinition.ListDocuments(c, "b", OracleStrandMode.Forward, null), Is.EqualTo(new[] { 0, 3 }));
        Assert.That(CollectionsByDefinition.CountDocuments(c, "b", OracleStrandMode.Forward, null), Is.EqualTo(2));
        Assert.That(Hits(CollectionsByDefinition.Hits(c, "ab", OracleStrandMode.Forward, null)), Is.EqualTo("F(0,0/0) F(3,1/1)"));
    }

    [Test]
    public void TheReverseOffset_IsTheDocumentLengthMinusOffsetPlusLength()
    {
        CollectionLayout c = CollectionsByDefinition.Build(["AACGTT", "GG", "CGTA"], '#');
        Assert.That(Hits(CollectionsByDefinition.Hits(c, "ACG", OracleStrandMode.Both, OracleAlphabet.Dna)), Is.EqualTo("F(0,1/1) R(0,2/1) R(2,0/1)"));
    }

    [Test]
    public void EdgeCase_TheSeparatorInAPattern_IsRefusedByName()
    {
        CollectionLayout c = CollectionsByDefinition.Build(["ab", "cd"], '#');
        var ex = Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Hits(c, "b#c", OracleStrandMode.Forward, null));
        Assert.That(ex!.Message, Does.Contain("'#'"));
        Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Hits(c, "b#c", OracleStrandMode.Both, OracleAlphabet.Dna), "the separator is named before the complement is looked at");
        Assert.Throws<ArgumentException>(() => CollectionsByDefinition.Hits(c, "", OracleStrandMode.Forward, null), "an empty pattern is refused");
        CollectionLayout legacy = CollectionsByDefinition.Build(["ab", "cd"], null);
        Assert.That(CollectionsByDefinition.Hits(legacy, "b#c", OracleStrandMode.Forward, null), Is.Empty, "the separator-free form has no separator letter");
    }

    [Test]
    public void TheHits_ListingAndCounting_EqualTheirTwins_OnTheGeneratedCollections()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckHits(tally, c);
        }

        S31Report.Print("D4b hits / listing / counting", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    private static bool Refuses(Action action)
    {
        try
        {
            action();
            return false;
        }
        catch (ArgumentException)
        {
            return true;
        }
    }

    internal static void CheckHits(Tally tally, CollectionCase c)
    {
        CollectionLayout layout = CollectionsByDefinition.Build(c.Documents, '#');
        foreach (string pattern in c.Patterns)
        {
            string withSeparator = pattern + '#';
            if (!Refuses(() => CollectionsByDefinition.Hits(layout, withSeparator, OracleStrandMode.Forward, null))
                || !Refuses(() => CollectionsTwin.HitsByTheSeparatedText(layout, withSeparator, OracleStrandMode.Forward, OracleAlphabet.Dna)))
                tally.Differ($"{c} '{withSeparator}': a pattern that holds the separator is not refused by both");

            foreach (OracleStrandMode mode in Enum.GetValues<OracleStrandMode>())
            {
                IReadOnlyList<DocHit> a = CollectionsByDefinition.Hits(layout, pattern, mode, OracleAlphabet.Dna);
                IReadOnlyList<DocHit> b = CollectionsTwin.HitsByTheSeparatedText(layout, pattern, mode, OracleAlphabet.Dna);
                IReadOnlyList<int> listing = CollectionsByDefinition.ListDocuments(layout, pattern, mode, OracleAlphabet.Dna);
                IReadOnlyList<int> stamps = CollectionsTwin.ListDocumentsByStampArray(layout, a);
                int count = CollectionsByDefinition.CountDocuments(layout, pattern, mode, OracleAlphabet.Dna);
                tally.Count(1, 1, (a.Count * 4L) + listing.Count);
                if (!a.SequenceEqual(b)) tally.Differ($"{c} '{pattern}' {mode}: {Hits(a)} against the separated text {Hits(b)}");
                if (!listing.SequenceEqual(stamps)) tally.Differ($"{c} '{pattern}' {mode}: the listing {string.Join(',', listing)} against the stamp array {string.Join(',', stamps)}");
                if (count != listing.Count || count != CollectionsTwin.CountDocumentsByStampArray(layout, a)) tally.Differ($"{c} '{pattern}' {mode}: the count {count}");
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the border filter

    [Test]
    public void KnownAnswer_TheBorderFilter()
    {
        CollectionLayout legacy = CollectionsByDefinition.Build(Sample, null);
        Assert.That(CollectionsByDefinition.BorderFilteredCount(legacy, "bc"), Is.Zero, "bc crosses the border of the documents 0 and 2");
        Assert.That(CollectionsByDefinition.BorderFilteredCount(legacy, "cb"), Is.Zero);
        Assert.That(CollectionsByDefinition.BorderFilteredLocate(legacy, "b").Select(h => h.Position), Is.EqualTo(new long[] { 1, 3, 5 }));
        Assert.That(CollectionsByDefinition.BorderFilteredLocate(legacy, "ab").Select(h => (h.Document, h.Offset)), Is.EqualTo(new[] { (0, 0L), (3, 1L) }));
        Assert.That(CollectionsByDefinition.UnfilteredOccurrences(legacy, "bc"), Is.EqualTo(new long[] { 1 }));
    }

    [Test]
    public void TheBorderFilter_RefusesAnEmptyPattern_AndASeparatedLayout()
    {
        Assert.Throws<ArgumentException>(() => CollectionsByDefinition.BorderFilteredCount(CollectionsByDefinition.Build(Sample, null), ""));
        Assert.Throws<ArgumentException>(() => CollectionsByDefinition.BorderFilteredCount(CollectionsByDefinition.Build(Sample, '#'), "a"));
    }

    [Test]
    public void TheBorderFilter_EqualsTheScanOfEachDocument_OnTheGeneratedCollections()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckBorder(tally, c);
        }

        S31Report.Print("D4c border filter", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    internal static void CheckBorder(Tally tally, CollectionCase c)
    {
        CollectionLayout legacy = CollectionsByDefinition.Build(c.Documents, null);
        foreach (string pattern in c.Patterns)
        {
            IReadOnlyList<BorderHit> a = CollectionsByDefinition.BorderFilteredLocate(legacy, pattern);
            IReadOnlyList<BorderHit> b = CollectionsTwin.BorderFilteredByDocumentScan(legacy, pattern);
            long count = CollectionsByDefinition.BorderFilteredCount(legacy, pattern);
            tally.Count(1, 1, (a.Count * 3L) + CollectionsByDefinition.UnfilteredOccurrences(legacy, pattern).Count);
            if (!a.SequenceEqual(b)) tally.Differ($"{c} '{pattern}': {string.Join(' ', a)} against the document scan {string.Join(' ', b)}");
            if (count != a.Count) tally.Differ($"{c} '{pattern}': the count {count} of {a.Count} hits");
            if (CollectionsByDefinition.UnfilteredOccurrences(legacy, pattern).Count < a.Count) tally.Differ($"{c} '{pattern}': the filter added an occurrence");
        }
    }

    // ---------------------------------------------------------------------------------------------------------------------------- k-common substrings

    private static string Show(KCommonResult r) => string.Join(" | ", Enumerable.Range(1, r.K).Select(q => $"{r.Lengths[q]}:{string.Join(',', r.Substrings[q])}"));

    [Test]
    public void KnownAnswer_KCommon()
    {
        KCommonResult r = CollectionsByDefinition.KCommon(["abcd", "bcde", "cdef"]);
        Assert.That(r.Lengths.Skip(1), Is.EqualTo(new[] { 4, 3, 2 }));
        Assert.That(r.Substrings[1], Is.EqualTo(new[] { "abcd", "bcde", "cdef" }));
        Assert.That(r.Substrings[2], Is.EqualTo(new[] { "bcd", "cde" }));
        Assert.That(r.Substrings[3], Is.EqualTo(new[] { "cd" }));
    }

    [Test]
    public void KCommon_OfEmptyDocuments_AndOfASingleDocument()
    {
        KCommonResult empties = CollectionsByDefinition.KCommon(["", ""]);
        Assert.That(empties.Lengths.Skip(1), Is.EqualTo(new[] { 0, 0 }));
        Assert.That(empties.Substrings[1], Is.Empty);
        KCommonResult one = CollectionsByDefinition.KCommon(["banana"]);
        Assert.That(one.Lengths[1], Is.EqualTo(6));
        Assert.That(one.Substrings[1], Is.EqualTo(new[] { "banana" }));
        KCommonResult mixed = CollectionsByDefinition.KCommon(["aaa", "", "aa"]);
        Assert.That(mixed.Lengths.Skip(1), Is.EqualTo(new[] { 3, 2, 0 }), "the empty document holds no non-empty string, so q = 3 has none");
        Assert.Throws<ArgumentException>(() => CollectionsByDefinition.KCommon([]));
    }

    [Test]
    public void KCommon_SortsTheSubstringsOrdinal_NotByCulture()
    {
        // ordinal: 'B' (66) < 'a' (97), so "Ba" < "aB"; a culture-sensitive comparison puts "aB" first. Added after the first pass of the audit (mutant D36 survived).
        KCommonResult r = CollectionsByDefinition.KCommon(["aB", "Ba"]);
        Assert.That(r.Lengths.Skip(1), Is.EqualTo(new[] { 2, 1 }));
        Assert.That(r.Substrings[1], Is.EqualTo(new[] { "Ba", "aB" }));
        Assert.That(r.Substrings[2], Is.EqualTo(new[] { "B", "a" }));
        Assert.That(CollectionsTwin.KCommonByLength(["aB", "Ba"]).FirstDifference(r), Is.Null);
    }

    [Test]
    public void KCommon_EqualsTheByLengthTwin_OnTheGeneratedCollections()
    {
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckKCommon(tally, c);
        }

        S31Report.Print("D4d k-common", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    internal static void CheckKCommon(Tally tally, CollectionCase c)
    {
        string[] docs = c.KCommonDocuments;
        KCommonResult a = CollectionsByDefinition.KCommon(docs);
        KCommonResult b = CollectionsTwin.KCommonByLength(docs);
        tally.Count(docs.Length, 0, a.Lengths.Length + a.Substrings.Sum(s => (long)s.Length));
        string? d = a.FirstDifference(b);
        if (d is not null) tally.Differ($"{c}: {d}");

        // the same documents with lower-case and upper-case letters mixed (A -> a, G -> g, N -> n): the ordinal order of the substrings differs from the order of any culture
        string[] mixed = [.. docs.Select(x => string.Concat(x.Select(ch => ch switch { 'A' => 'a', 'G' => 'g', 'N' => 'n', _ => ch })))];
        KCommonResult am = CollectionsByDefinition.KCommon(mixed);
        string? dm = am.FirstDifference(CollectionsTwin.KCommonByLength(mixed));
        tally.Count(mixed.Length, 0, am.Lengths.Length + am.Substrings.Sum(x => (long)x.Length));
        if (dm is not null) tally.Differ($"{c} (mixed case): {dm}");
    }

    [Test]
    public void KCommon_EqualsTheExistingTreeBasedCode_OnSmallCollections()
    {
        long compared = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, 500))
        {
            string[] docs = c.KCommonDocuments;
            if (docs.Length > 8) continue;
            KCommonResult a = CollectionsByDefinition.KCommon(docs);
            int[] lengths = global::SuffixTree.SuffixTree.LongestCommonSubstringLengthsBySupport(docs);
            for (int q = 1; q <= docs.Length; q++)
            {
                Assert.That(lengths[q], Is.EqualTo(a.Lengths[q]), $"{c} q={q}");
                IReadOnlyList<string> existing = global::SuffixTree.SuffixTree.FindLongestCommonSubstrings(docs, q);
                Assert.That(existing, Is.EqualTo(a.Substrings[q]), $"{c} q={q}");
                compared++;
            }
        }

        TestContext.Out.WriteLine($"S31-REPORT definition=D4d differential=FindLongestCommonSubstrings stage=default (q, collection) pairs={compared} differences=0");
        Assert.That(compared, Is.GreaterThan(1000));
    }
}
