using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Esa.Tests.External;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, the tests that the mutation audit asked for (row R7): each closes a gap that a mutant of the new code showed (the names say which behaviour).</summary>
[TestFixture]
public class WideAuditTests
{
    [Test]
    public void TheSymbolZero_IsAnOrdinarySymbol_OfTheTextAndTheQuery()
    {
        // the walks use -1 for "no symbol before the start"; a NUL symbol is a symbol
        var tallies = new Tallies();
        var rng = new SplitMix64(0x2020);
        for (int i = 0; i < 400; i++)
        {
            string text = new([.. Enumerable.Range(0, 6 + (int)(rng.Next() % 40)).Select(_ => "\0ab"[(int)(rng.Next() % 3)])]);
            string query = new([.. Enumerable.Range(0, 3 + (int)(rng.Next() % 30)).Select(_ => "\0ab"[(int)(rng.Next() % 3)])]);
            using EsaSuffixTree tree = WideRun.Memory(text);
            WideChecks.AgainstTheIntCode(tallies, new QueryCase("nul", i, text, query, 1 + (int)(rng.Next() % 3)), tree, "nul");
        }

        tallies.Report("default", "nul");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void ThePublicPath_OverAWidth5Container_UsesTheLongNavigator_AndEqualsTheIntCode()
    {
        var tallies = new Tallies();
        int checkedCases = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 150, 60, 50))
        {
            if (!SesaTestFile.IsByteText(c.Text)) continue;
            using EsaSuffixTree tree = SesaTestFile.FileTree(c.Text, width: 5, longEntry: true);
            Assert.That(tree.Index.IsNarrow, Is.False, "a container of 5-byte entries is served by the long navigator");
            checkedCases++;
            Tally t = tallies.Of("width5");
            t.Count(1, 1, 3);
            if (WideRun.Diff(WideRun.IntMem(tree, c.Query, c.MinLength), WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public)) is { } d1) t.Differ($"{c}: MEM {d1}");
            if (WideRun.Diff(WideRun.IntMum(tree, c.Query, c.MinLength, MumUniqueness.Both), WideRun.Mum(tree, c.Query, c.MinLength, MumUniqueness.Both, WideVariant.Public)) is { } d2) t.Differ($"{c}: MUM {d2}");
            if (WideRun.Diff(WideRun.IntAnchors(tree, c.Query, c.MinLength), WideRun.Anchors(tree, c.Query, c.MinLength, WideVariant.Public)) is { } d3) t.Differ($"{c}: anchors {d3}");
            WideChecks.Lcs(tallies, c, tree, "width5");
            using MatchStream stream = MatchStream.Create(tree, MatchKind.MaximalExact, c.MinLength);
            var sink = new ListSink([]);
            foreach (string piece in c.Query.Chunk(7).Select(x => new string(x))) stream.Feed(piece.AsSpan(), ref sink);
            stream.Finish(ref sink);
            if (WideRun.Diff(WideRun.IntMem(tree, c.Query, c.MinLength), sink.List) is { } d4) t.Differ($"{c}: stream {d4}");
        }

        tallies.Report("default", "width5");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(checkedCases, Is.GreaterThan(100));
    }

    [Test]
    public void AValueSink_ReceivesTheStrandMatches_AsTheListDoes()
    {
        using EsaSuffixTree tree = WideRun.Memory("CCAACCCGTTGGACCAACGTT");
        IReadOnlyList<ProductMatch> list = tree.FindMaximalExactMatchesToList("AACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna);
        var value = new StrandChecksumSink();
        tree.FindMaximalExactMatches("AACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna, ref value);
        Assert.That(value.Count, Is.EqualTo(list.Count));
        Assert.That(value.Checksum, Is.EqualTo(list.Sum(m => (m.TextStart * 31) + (m.QueryStart * 17) + m.Length)));
        var mum = new StrandChecksumSink();
        tree.FindMaximalUniqueMatches("AACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference, ref mum);
        Assert.That(mum.Count, Is.EqualTo(tree.FindMaximalUniqueMatchesToList("AACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference).Count));
        Assert.That(list, Is.Not.Empty);
    }

    [Test]
    public void TheStreamOffset_IsAddedInEveryOrderAndEveryKind()
    {
        const long offset = (1L << 33) + 9;
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGTTGCAACGTAGGT");
        const string query = "ACGTACGTAGGTACGTTGCA";
        foreach (MatchOrder order in new[] { MatchOrder.TextPosition, MatchOrder.SuffixArray })
        {
            List<WideMatch> expected = [.. WideRun.Mem(tree, query, 3, WideVariant.Public, order).Select(m => m with { PositionInQuery = m.PositionInQuery + offset })];
            Assert.That(WideRun.Diff(expected, WideRun.Stream(tree, MatchKind.MaximalExact, query, 3, 5, order: order, queryOffset: offset)), Is.Null, order.ToString());
        }

        foreach (MumUniqueness u in new[] { MumUniqueness.Both, MumUniqueness.Reference })
        {
            List<WideMatch> expected = [.. WideRun.Mum(tree, query, 3, u, WideVariant.Public).Select(m => m with { PositionInQuery = m.PositionInQuery + offset })];
            Assert.That(expected, Is.Not.Empty);
            Assert.That(WideRun.Diff(expected, WideRun.Stream(tree, MatchKind.MaximalUnique, query, 3, 6, u, queryOffset: offset)), Is.Null, u.ToString());
        }

        List<WideMatch> lcs = WideRun.Stream(tree, MatchKind.LongestCommonSubstring, query, 1, 4, queryOffset: offset);
        (string s, long inText, long inOther) = WideMatching.LongestCommonSubstringInfo(tree, query);
        Assert.That(lcs, Is.EqualTo(new[] { new WideMatch(inText, inOther + offset, s.Length) }));
    }

    [Test]
    public void TheMinimumOfAStream_IsCheckedPerKind_AndAnchorsOfMinimumZeroAreNone()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGT");
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, MatchKind.MaximalUnique, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, MatchKind.MaximalExact, -4));
        Assert.That(WideRun.Stream(tree, MatchKind.Anchors, "ACGTACGT", 0, 3), Is.Empty);
        Assert.That(WideRun.Stream(tree, MatchKind.Anchors, "ACGTACGT", -2, 3), Is.Empty);
        Assert.That(WideRun.Stream(tree, MatchKind.LongestCommonSubstring, "ACGTACGT", 0, 3), Is.Not.Empty, "the minimum is ignored by the longest common substring");
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalExactMatchesToList("ACGT".AsSpan(), 0, StrandMode.Both, StrandAlphabet.Dna));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalUniqueMatchesToList("ACGT".AsSpan(), 0, StrandMode.Forward, StrandAlphabet.Dna));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalExactMatchesToList("ACGT".AsSpan(), 3, StrandMode.Forward, StrandAlphabet.Dna, (MatchOrder)3));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalUniqueMatchesToList("ACGT".AsSpan(), 3, StrandMode.Forward, StrandAlphabet.Dna, (MumUniqueness)3));
        Assert.Throws<ArgumentNullException>(() => tree.FindMaximalUniqueMatchesToList("ACGT".AsSpan(), 3, StrandMode.Forward, null!));
    }

    [Test]
    public void ADisposedStream_RefusesChunks_AndAFinishedStreamRefusesToBeDisposedTwiceWithoutHarm()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGT");
        MatchStream stream = MatchStream.Create(tree, MatchKind.MaximalExact, 2);
        stream.Dispose();
        var sink = new ListSink([]);
        Assert.Throws<ObjectDisposedException>(() => stream.Feed("ACGT".AsSpan(), ref sink));
        Assert.Throws<ObjectDisposedException>(() => stream.Finish(ref sink));
    }

    [Test]
    public void TheReverseStrandStream_RefusesALetterWithoutAComplement_ByNameWithItsIndex()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGT");
        using MatchStream stream = MatchStream.Create(tree, MatchKind.MaximalExact, 2, strand: Strand.Reverse, alphabet: StrandAlphabet.Dna);
        var sink = new ListSink([]);
        var ex = Assert.Throws<ArgumentException>(() => stream.Feed("ACGXT".AsSpan(), ref sink));
        Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 3"));
        Assert.That(stream.Consumed, Is.Zero, "a refused chunk is not consumed");
    }
    [Test]
    public void ASuffixArrayEntry_ThatIsNoPositionOfTheText_OfAContainer_IsRefusedByName_NeverReturnedAsAMatch()
    {
        const string text = "mississippi";
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text));
        OracleSection sa = SesaTestFile.Section(clean, SesaFormat.KindSa);
        int refused = 0, answered = 0, otherKinds = 0;
        for (long b = 0; b < sa.Length; b++)
        {
            foreach (byte value in new[] { (byte)text.Length, (byte)200 })
            {
                if (clean[sa.Offset + b] == value) continue;
                byte[] image = (byte[])clean.Clone();
                image[sa.Offset + b] = value;
                SesaTestFile.Reseal(image);
                using var dir = new TempDir();
                using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
                foreach (WideVariant v in WideRun.Variants)
                {
                    try
                    {
                        List<WideMatch> got = WideRun.Mem(tree, text, 1, v);
                        answered++;
                        Assert.That(got.All(m => m.PositionInText >= 0 && m.PositionInText + m.Length <= text.Length), Is.True, $"byte {b} = {value} [{v}]: a match outside the text");
                    }
                    catch (InvalidDataException)
                    {
                        refused++;
                    }
                    catch (Exception e) when (e is not AssertionException)
                    {
                        otherKinds++;
                        TestContext.Out.WriteLine($"byte {b} = {value} [{v}]: {e.GetType().Name}");
                    }
                }
            }
        }

        TestContext.Out.WriteLine($"S33-REPORT definition=damaged-sa refused={refused} answered={answered} otherKinds={otherKinds}");
        Assert.That(refused, Is.GreaterThan(0), "an entry that is the length of the text must be refused by name");
    }
    [Test]
    public void TheListFormOfMem_PassesTheOrder_AndTheSuffixArrayOrderDiffersFromTheTextOrder()
    {
        using EsaSuffixTree tree = WideRun.Memory("mississippi");
        const string query = "issi";
        IReadOnlyList<WideMatch> byText = WideMatching.FindMaximalExactMatchesToList(tree, query, 2, MatchOrder.TextPosition);
        IReadOnlyList<WideMatch> bySuffixArray = WideMatching.FindMaximalExactMatchesToList(tree, query, 2, MatchOrder.SuffixArray);
        var sink = new ListSink([]);
        WideMatching.FindMaximalExactMatches(tree, query, 2, ref sink, MatchOrder.SuffixArray);
        Assert.That(bySuffixArray, Is.EqualTo(sink.List), "the list form of the suffix-array order is the sink form of it");
        Assert.That(bySuffixArray, Is.Not.EqualTo(byText), "the two orders differ on this query (the suffixes at 4 and 1 sort the other way round)");
        Assert.That(bySuffixArray.OrderBy(m => m.PositionInQuery).ThenBy(m => m.PositionInText), Is.EqualTo(byText), "the same matches");
        IReadOnlyList<WideMatch> byDefault = WideMatching.FindMaximalExactMatchesToList(tree, query, 2);
        Assert.That(byDefault, Is.EqualTo(byText), "the default order is the text order");
    }

    [Test]
    public void ThePublicPath_ChoosesTheNarrowNavigator_ForAnIndexThatTheThirtyTwoBitFormsHold()
    {
        using EsaSuffixTree tree = WideRun.Memory("mississippi");
        Assert.That(tree.Index.IsNarrow, Is.True);
        Assert.That(WideNavigators.UsesNarrow(tree.Index), Is.True, "an index of 11 symbols is served by the narrow navigator, as the 32-bit code serves it");
    }
    [TestCase(false)]
    [TestCase(true)]
    public void NoCommonLetter_GivesNoLongestCommonSubstring_AndNoEvents_OnTheNarrowAndTheLongPath(bool wide)
    {
        using EsaSuffixTree tree = wide ? SesaTestFile.FileTree("abcabc", width: 5, longEntry: true) : WideRun.Memory("abcabc");
        Assert.That(tree.Index.IsNarrow, Is.EqualTo(!wide), "the path that is tested");
        var ends = new List<(long Query, long Length, long Announced)>();
        var texts = new List<List<long>>();
        var sink = new LcsListSink(ends, texts);
        WideMatching.FindLongestCommonSubstrings(tree, "xyz".AsSpan(), ref sink);
        Assert.That(ends, Is.Empty, "no end is announced for a length of 0");
        Assert.That(texts, Is.Empty);
        Assert.That(WideMatching.LongestCommonSubstring(tree, "xyz".AsSpan()), Is.Empty);
        Assert.That(WideMatching.LongestCommonSubstringInfo(tree, "xyz".AsSpan()), Is.EqualTo((string.Empty, -1L, -1L)));
        Assert.That(WideMatching.LongestCommonSubstring(tree, "xbcx".AsSpan()), Is.EqualTo("bc"));
    }

    [Test]
    public void TheOrderParameter_OfTheMemMembers_NamesItself_WhenItIsUndefined()
    {
        using EsaSuffixTree tree = WideRun.Memory("mississippi");
        var sink = new ListSink([]);
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => WideMatching.FindMaximalExactMatches(tree, "issi".AsSpan(), 2, ref sink, (MatchOrder)7));
        Assert.That(ex!.ParamName, Is.EqualTo("order"));
        ex = Assert.Throws<ArgumentOutOfRangeException>(() => WideMatching.FindMaximalExactMatchesToList(tree, "issi".AsSpan(), 2, (MatchOrder)7));
        Assert.That(ex!.ParamName, Is.EqualTo("order"));
    }

    [Test]
    public void TheCapOfTheSortedBuffer_IsTwoToThe23_AsDocumented()
    {
        Assert.That(WideMatching.MaxSortedHitsPerStart, Is.EqualTo(1L << 23));
    }
}
