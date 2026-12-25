using System.Globalization;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Seeds;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, row R7: the conventions and the edge cases of <see cref="CollectionIndex"/>, each a named test: the empty pattern, a palindrome, a pattern that holds the separator, a pattern longer than every document, a letter that is not in the text, one document, an empty
/// document, both strands and each alone, the offset and the document at each border, the <c>ParamName</c> of every error, a disposed tree for every method, a null argument, concurrent readers, a tree without a record table.
/// </summary>
[TestFixture]
public class CollectionIndexEdgeTests
{
    private static readonly StrandAlphabet Dna = StrandAlphabet.Dna;

    private static MemoryCollection Small() => MemoryCollection.Of(["ACGT", "", "GGAATTCC", "TTT"], '#');

    private static List<CollectionHit> All(CollectionIndex index, string pattern, StrandMode mode) => CollectionChecks.LocateAll(index, pattern, mode, Dna, 3);

    private static string Describe(CollectionHit h) => $"({h.Document},{h.Offset},{h.Strand.ToString()[0]},{h.StrandOffset},{h.Length})";

    // ---------------------------------------------------------------------------------------------------------------------------- the empty pattern, the separator

    [Test]
    public void EmptyPattern_IsRefusedByName_InEveryOperation_AndInEveryMode()
    {
        foreach (char? separator in new char?[] { '#', null })
        {
            using MemoryCollection mc = MemoryCollection.Of(["ACGT", "GGA"], separator);
            CollectionIndex index = mc.Index;
            foreach (StrandMode mode in CollectionChecks.Modes)
            {
                var hits = new CollectionHit[2];
                var documents = new long[2];
                Action[] calls =
                [
                    () => index.LongCount(string.Empty, mode, Dna),
                    () => index.Locate(string.Empty, mode, Dna, 0, hits),
                    () => index.ListDocuments(string.Empty, mode, Dna, 0, documents),
                    () => index.CountDocuments(string.Empty, mode, Dna),
                ];
                foreach (Action call in calls)
                {
                    ArgumentException e = Assert.Throws<ArgumentException>(() => call())!;
                    Assert.That(e.ParamName, Is.EqualTo("pattern"), $"{separator} {mode}");
                    Assert.That(e.Message, Does.Contain("empty"));
                }
            }
        }
    }

    [Test]
    public void PatternThatHoldsTheSeparator_IsRefusedByName_WithTheLetterAndItsIndex_InASeparatedContainer_NotInALegacyOne()
    {
        using MemoryCollection separated = MemoryCollection.Of(["ACGT", "GGA"], '#');
        foreach (StrandMode mode in CollectionChecks.Modes)
        {
            var hits = new CollectionHit[2];
            var documents = new long[2];
            foreach (Action call in new Action[]
            {
                () => separated.Index.LongCount("AC#GT", mode, Dna),
                () => separated.Index.Locate("AC#GT", mode, Dna, 0, hits),
                () => separated.Index.ListDocuments("AC#GT", mode, Dna, 0, documents),
                () => separated.Index.CountDocuments("AC#GT", mode, Dna),
            })
            {
                ArgumentException e = Assert.Throws<ArgumentException>(() => call())!;
                Assert.That(e.ParamName, Is.EqualTo("pattern"));
                Assert.That(e.Message, Does.Contain("'#'").And.Contain("index 2"), "the message names the letter and where it stands");
            }
        }

        foreach ((string pattern, int at) in new[] { ("#", 0), ("#AC", 0), ("AC#", 2), ("A#C#", 1) })
        {
            foreach (StrandMode mode in CollectionChecks.Modes)
            {
                ArgumentException e = Assert.Throws<ArgumentException>(() => separated.Index.LongCount(pattern, mode, Dna))!;
                Assert.That(e.ParamName, Is.EqualTo("pattern"));
                Assert.That(e.Message, Does.Contain("'#'").And.Contain($"index {at}:"), $"{pattern}: the first separator is named, at the start, in the middle and at the end");
            }
        }

        using MemoryCollection other = MemoryCollection.Of(["ACGT", "GGA"], '$');
        Assert.That(other.Index.LongCount("AC#GT", StrandMode.Forward, Dna), Is.Zero, "another letter is an ordinary letter of the pattern");
        Assert.That(Assert.Throws<ArgumentException>(() => other.Index.LongCount("AC$GT", StrandMode.Forward, Dna))!.Message, Does.Contain("'$'"));
        using MemoryCollection legacy = MemoryCollection.Of(["ACGT", "GGA"], null);
        Assert.That(legacy.Index.LongCount("AC#GT", StrandMode.Forward, Dna), Is.Zero, "a legacy container has no separator letter: no refusal");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- strands, palindromes, coordinates

    [Test]
    public void APalindrome_IsCountedTwice_OnceOnEachStrand_AtTheSameInterval()
    {
        using MemoryCollection mc = MemoryCollection.Of(["GAATTCAGAATTC", "TTGAATTCC"], '#');
        Assert.That(mc.Index.LongCount("GAATTC", StrandMode.Forward, Dna), Is.EqualTo(3));
        Assert.That(mc.Index.LongCount("GAATTC", StrandMode.Reverse, Dna), Is.EqualTo(3));
        Assert.That(mc.Index.LongCount("GAATTC", StrandMode.Both, Dna), Is.EqualTo(6));
        List<CollectionHit> both = All(mc.Index, "GAATTC", StrandMode.Both);
        Assert.That(both.Count(h => h.Strand == Strand.Forward), Is.EqualTo(3));
        Assert.That(both.Where(h => h.Strand == Strand.Reverse).Select(h => (h.Document, h.Offset)).Order(), Is.EqualTo(both.Where(h => h.Strand == Strand.Forward).Select(h => (h.Document, h.Offset)).Order()));
        Assert.That(mc.Index.CountDocuments("GAATTC", StrandMode.Both, Dna), Is.EqualTo(2), "the documents are counted once, not twice");
    }

    [Test]
    public void Forward_Reverse_AndBoth_AreTheStrandsOfTheOracle_OnAHandMadeCollection()
    {
        // ACG occurs at 0 of document 0 and at 3 of document 1; its reverse complement CGT at 1 of document 0 and at 1 of document 1
        using MemoryCollection mc = MemoryCollection.Of(["ACGT", "CCGTACG"], '#');
        Assert.That(All(mc.Index, "ACG", StrandMode.Forward).OrderBy(h => h.Document).Select(Describe), Is.EqualTo(new[] { "(0,0,F,0,3)", "(1,4,F,4,3)" }));
        Assert.That(All(mc.Index, "ACG", StrandMode.Reverse).OrderBy(h => h.Document).Select(Describe), Is.EqualTo(new[] { "(0,1,R,0,3)", "(1,1,R,3,3)" }), "the offset is the forward interval's, the strand offset is length - (offset + m)");
        Assert.That(All(mc.Index, "ACG", StrandMode.Both).Select(Describe).Order(), Is.EqualTo(new[] { "(0,0,F,0,3)", "(0,1,R,0,3)", "(1,1,R,3,3)", "(1,4,F,4,3)" }.Order()));
        Assert.That(mc.Index.LongCount("ACG", StrandMode.Both, Dna), Is.EqualTo(4));
    }

    [Test]
    public void TheOffsetAndTheDocument_AtTheFirstAndTheLastLetterOfEveryDocument_AndBesideASeparator()
    {
        string[] docs = ["AC", "", "GTT", "A", "CCA"];
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        for (int k = 0; k < docs.Length; k++)
        {
            if (docs[k].Length == 0) continue;
            string first = docs[k][..1], last = docs[k][^1..];
            Assert.That(All(mc.Index, first, StrandMode.Forward).Any(h => h.Document == k && h.Offset == 0), Is.True, $"the first letter of document {k}");
            Assert.That(All(mc.Index, last, StrandMode.Forward).Any(h => h.Document == k && h.Offset == docs[k].Length - 1), Is.True, $"the last letter of document {k}");
        }

        // a pattern that would need the letters on both sides of a border does not exist: "CG" is not in "AC" + "GTT"
        Assert.That(mc.Index.LongCount("CG", StrandMode.Forward, Dna), Is.Zero);
        Assert.That(mc.Index.LongCount("TA", StrandMode.Forward, Dna), Is.Zero);
        Assert.That(All(mc.Index, "A", StrandMode.Forward).Select(h => (h.Document, h.Offset)).Order(), Is.EqualTo(new[] { (0L, 0L), (3L, 0L), (4L, 2L) }));
    }

    [Test]
    public void ALetterWithoutAComplement_IsRefusedInReverseAndBoth_ByName_AndAnOrdinaryLetterInForward()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGZ", "ZZA"], '#');
        Assert.That(mc.Index.LongCount("Z", StrandMode.Forward, Dna), Is.EqualTo(3), "Forward needs no complement");
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            ArgumentException e = Assert.Throws<ArgumentException>(() => mc.Index.LongCount("ACZ", mode, Dna))!;
            Assert.That(e.Message, Does.Contain("'Z'").And.Contain("index 2"));
            Assert.Throws<ArgumentException>(() => mc.Index.Locate("ACZ", mode, Dna, 0, new CollectionHit[1]));
            Assert.Throws<ArgumentException>(() => mc.Index.ListDocuments("ACZ", mode, Dna, 0, new long[1]));
            Assert.Throws<ArgumentException>(() => mc.Index.CountDocuments("ACZ", mode, Dna));
        }
    }

    [Test]
    public void ALetterThatIsNotInTheText_CountsZero_AndAPatternLongerThanEveryDocumentHasNoHit()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGT", "GGA", "TT"], '#');
        Assert.That(mc.Index.LongCount("N", StrandMode.Both, Dna), Is.Zero);
        Assert.That(mc.Index.LongCount("ACGTT", StrandMode.Forward, Dna), Is.Zero, "the letters of two documents are never one occurrence");
        Assert.That(mc.Index.LongCount("ACGTGGATT", StrandMode.Both, Dna), Is.Zero);
        string longPattern = string.Concat(Enumerable.Repeat("ACGT", 100));
        Assert.That(mc.Index.LongCount(longPattern, StrandMode.Both, Dna), Is.Zero, "a pattern of 400 letters (the pooled buffer of the reverse complement)");
        Assert.That(mc.Index.Locate(longPattern, StrandMode.Both, Dna, 0, new CollectionHit[3]), Is.Zero);
        Assert.That(mc.Index.CountDocuments(longPattern, StrandMode.Both, Dna), Is.Zero);
        Assert.That(mc.Index.ListDocuments(longPattern, StrandMode.Both, Dna, 0, new long[3]), Is.Zero);
    }

    // ---------------------------------------------------------------------------------------------------------------------------- shapes of collections

    [Test]
    public void OneDocument_AndRIsOne_Work_InBothForms()
    {
        foreach (char? separator in new char?[] { '#', null })
        {
            using MemoryCollection mc = MemoryCollection.Of(["ACGTACGT"], separator);
            Assert.That(mc.Index.Documents.Count, Is.EqualTo(1));
            Assert.That(mc.Index.LongCount("ACG", StrandMode.Both, Dna), Is.EqualTo(4));
            Assert.That(mc.Index.CountDocuments("ACG", StrandMode.Both, Dna), Is.EqualTo(1));
            Assert.That(mc.Index.ListDocuments("ACG", StrandMode.Forward, Dna, 0, new long[2]), Is.EqualTo(1));
            Assert.That(mc.Index.CountDocuments("TTT", StrandMode.Both, Dna), Is.Zero);
            if (separator is null) continue;
            KCommonSubstrings kc = mc.Index.KCommon();
            Assert.That((kc.Documents, kc.Length(1), kc.Substrings(1)), Is.EqualTo((1L, 8L, new[] { "ACGTACGT" })));
        }
    }

    [Test]
    public void EmptyDocuments_AtTheStart_InTheMiddle_AndAtTheEnd_OwnNoHit_AndNoDocument()
    {
        string[] docs = ["", "ACG", "", "TTA", ""];
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        Assert.That(mc.Layout.Text, Is.EqualTo("#ACG##TTA#"));
        Assert.That(All(mc.Index, "A", StrandMode.Forward).Select(h => h.Document).Order(), Is.EqualTo(new long[] { 1, 3 }));
        var listed = new long[5];
        int n = mc.Index.ListDocuments("T", StrandMode.Both, Dna, 0, listed);
        Assert.That(listed.Take(n).Order(), Is.EqualTo(new long[] { 1, 3 }));
        Assert.That(mc.Index.CountDocuments("T", StrandMode.Both, Dna), Is.EqualTo(2));
        KCommonSubstrings kc = mc.Index.KCommon();
        Assert.That((kc.Length(1), kc.Length(5), kc.Substrings(5)), Is.EqualTo((3L, 0L, Array.Empty<string>())), "an empty document holds no non-empty string: l(q) is 0 for q above the non-empty documents");
        Assert.That((kc.Length(2), kc.Substrings(2)), Is.EqualTo((1L, new[] { "A" })), "ACG and TTA share the letter A and nothing longer");
        Assert.That(Enumerable.Range(3, 3).Select(q => kc.Length(q)), Is.EqualTo(new long[] { 0, 0, 0 }));
    }

    [Test]
    public void TheSeparatorLetter_OfAnotherCollection_IsAnOrdinaryLetter_AndTheDocumentsAreMapped()
    {
        using MemoryCollection mc = MemoryCollection.Of(["AC#GT", "G#A"], '$');
        Assert.That(mc.Index.Separator, Is.EqualTo('$'));
        Assert.That(mc.Index.LongCount("C#G", StrandMode.Forward, Dna), Is.EqualTo(1));
        Assert.That(mc.Index.LongCount("#", StrandMode.Forward, Dna), Is.EqualTo(2));
        Assert.That(All(mc.Index, "#", StrandMode.Forward).Select(h => (h.Document, h.Offset)).Order(), Is.EqualTo(new[] { (0L, 2L), (1L, 1L) }));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- skip, spans, paging

    [Test]
    public void Skip_Negative_IsOutOfRange_ByName_AndSkipAtOrBeyondTheCount_WritesNothing()
    {
        using MemoryCollection mc = Small();
        var hits = new CollectionHit[8];
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => mc.Index.Locate("A", StrandMode.Forward, Dna, -1, hits))!.ParamName, Is.EqualTo("skip"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => mc.Index.Locate("Q", StrandMode.Forward, Dna, -1, hits))!.ParamName, Is.EqualTo("skip"), "a negative skip is refused also when the pattern does not occur");
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => mc.Index.ListDocuments("A", StrandMode.Forward, Dna, -1, new long[2]))!.ParamName, Is.EqualTo("skip"));
        long count = mc.Index.LongCount("T", StrandMode.Both, Dna);
        Assert.That(mc.Index.Locate("T", StrandMode.Both, Dna, count, hits), Is.Zero);
        Assert.That(mc.Index.Locate("T", StrandMode.Both, Dna, count + 1000, hits), Is.Zero);
        Assert.That(mc.Index.Locate("T", StrandMode.Both, Dna, long.MaxValue, hits), Is.Zero);
        Assert.That(mc.Index.ListDocuments("T", StrandMode.Both, Dna, 50, new long[3]), Is.Zero);
    }

    [Test]
    public void Skip_AcrossTheTwoStrands_PagesEveryHitOnce_AndEmptySpansWriteNothing()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGTTTACGA", "TTACGTT", "CGCG"], '#');
        List<CollectionHit> whole = All(mc.Index, "ACG", StrandMode.Both);
        long count = mc.Index.LongCount("ACG", StrandMode.Both, Dna);
        Assert.That(whole, Has.Count.EqualTo(count));
        for (int page = 1; page <= count + 1; page++)
        {
            Assert.That(CollectionChecks.LocateAll(mc.Index, "ACG", StrandMode.Both, Dna, page), Is.EqualTo(whole), $"pages of {page}");
        }

        Assert.That(mc.Index.Locate("ACG", StrandMode.Both, Dna, 0, Span<CollectionHit>.Empty), Is.Zero);
        Assert.That(mc.Index.ListDocuments("ACG", StrandMode.Both, Dna, 0, Span<long>.Empty), Is.Zero);
        Assert.Throws<ArgumentException>(() => mc.Index.Locate("ACZ", StrandMode.Both, Dna, 0, Span<CollectionHit>.Empty), "an empty span is still refused when the pattern is");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the arguments

    [Test]
    public void EveryRefusedArgument_NamesTheDocumentedParameter()
    {
        using MemoryCollection mc = Small();
        CollectionIndex index = mc.Index;
        var hits = new CollectionHit[2];
        var documents = new long[2];
        var statistic = new StrandMatchingStatistic(Strand.Forward, 0, 0, 1, 1, 1);
        var seed = new Seed(Strand.Forward, 0, 1, 1, 1, 1, false);
        var sink = new MatchCountSink();
        var ms = new MsStrandListSink([]);
        (Action Call, Type Type, string Name)[] table =
        [
            (() => CollectionIndex.Open(null!), typeof(ArgumentNullException), "tree"),
            (() => CollectionIndex.Open(mc.Tree, 0), typeof(ArgumentOutOfRangeException), "countingBudgetBytes"),
            (() => CollectionIndex.Open(mc.Tree, -5), typeof(ArgumentOutOfRangeException), "countingBudgetBytes"),
            (() => index.LongCount("A", StrandMode.Forward, null!), typeof(ArgumentNullException), "alphabet"),
            (() => index.LongCount("A", (StrandMode)7, Dna), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.Locate("A", StrandMode.Forward, null!, 0, hits), typeof(ArgumentNullException), "alphabet"),
            (() => index.Locate("A", (StrandMode)(-1), Dna, 0, hits), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.ListDocuments("A", StrandMode.Both, null!, 0, documents), typeof(ArgumentNullException), "alphabet"),
            (() => index.ListDocuments("A", (StrandMode)3, Dna, 0, documents), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.CountDocuments("A", StrandMode.Both, null!), typeof(ArgumentNullException), "alphabet"),
            (() => index.CountDocuments("A", (StrandMode)9, Dna), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.StreamMatchingStatistics("A", StrandMode.Forward, null!, ref ms), typeof(ArgumentNullException), "alphabet"),
            (() => index.StreamMatchingStatistics("A", (StrandMode)5, Dna, ref ms), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.StreamMatchingStatistics("AZ", StrandMode.Both, Dna, ref ms), typeof(ArgumentException), "query"),
            (() => index.Locate(statistic, -1, hits), typeof(ArgumentOutOfRangeException), "skip"),
            (() => index.Locate(seed, -1, hits), typeof(ArgumentOutOfRangeException), "skip"),
            (() => index.FindMaximalExactMatches("ACGT", 0, StrandMode.Forward, Dna, ref sink), typeof(ArgumentOutOfRangeException), "minLength"),
            (() => index.FindMaximalExactMatches("ACGT", 1, StrandMode.Forward, null!, ref sink), typeof(ArgumentNullException), "alphabet"),
            (() => index.FindMaximalExactMatches("ACGT", 1, (StrandMode)4, Dna, ref sink), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.FindMaximalExactMatches("ACGT", 1, StrandMode.Forward, Dna, ref sink, (MatchOrder)9), typeof(ArgumentOutOfRangeException), "order"),
            (() => index.FindMaximalExactMatches("ACZT", 1, StrandMode.Both, Dna, ref sink), typeof(ArgumentException), "query"),
            (() => index.FindMaximalUniqueMatches("ACGT", -1, StrandMode.Forward, Dna, MumUniqueness.Both, ref sink), typeof(ArgumentOutOfRangeException), "minLength"),
            (() => index.FindMaximalUniqueMatches("ACGT", 1, StrandMode.Forward, null!, MumUniqueness.Both, ref sink), typeof(ArgumentNullException), "alphabet"),
            (() => index.FindMaximalUniqueMatches("ACGT", 1, (StrandMode)4, Dna, MumUniqueness.Both, ref sink), typeof(ArgumentOutOfRangeException), "mode"),
            (() => index.FindMaximalUniqueMatches("ACGT", 1, StrandMode.Forward, Dna, (MumUniqueness)5, ref sink), typeof(ArgumentOutOfRangeException), "uniqueness"),
            (() => index.CreateSeedFinder(null!), typeof(ArgumentNullException), "options"),
            (() => index.KCommon().Length(0), typeof(ArgumentOutOfRangeException), "q"),
            (() => index.KCommon().Length(5), typeof(ArgumentOutOfRangeException), "q"),
            (() => index.KCommon().Substrings(0), typeof(ArgumentOutOfRangeException), "q"),
            (() => index.KCommon().Substrings(5), typeof(ArgumentOutOfRangeException), "q"),
        ];
        foreach ((Action call, Type type, string name) in table)
        {
            Exception e = Assert.Throws(type, () => call(), name)!;
            Assert.That(e is ArgumentException { ParamName: { } p } && p == name, Is.True, $"{type.Name} for {name}: the error names '{(e as ArgumentException)?.ParamName}'");
        }

        Assert.That(MaxBudgetErrorNamesTheParameter(), Is.True);
    }

    private static bool MaxBudgetErrorNamesTheParameter()
        => Assert.Throws<ArgumentOutOfRangeException>(() => CollectionIndex.MaxCountingDocuments(-1))!.ParamName == "textLength"
           && Assert.Throws<ArgumentOutOfRangeException>(() => CollectionIndex.MaxCountingDocuments(10, 0))!.ParamName == "budgetBytes"
           && Assert.Throws<ArgumentOutOfRangeException>(() => CollectionIndex.CountingBytes(-1, 1))!.ParamName == "textLength"
           && Assert.Throws<ArgumentOutOfRangeException>(() => CollectionIndex.CountingBytes(10, 0))!.ParamName == "documents";

    [Test]
    public void TheMessagesOfTheRefusals_NameTheirParts()
    {
        using MemoryCollection mc = Small();
        var e = Assert.Throws<ArgumentException>(() => mc.Index.LongCount("ACGZ", StrandMode.Both, Dna))!;
        Assert.That(e.Message, Does.Contain("'Z'").And.Contain("U+005A").And.Contain("index 3"), "the letter, its code and its index");
        e = Assert.Throws<ArgumentException>(() => mc.Index.LongCount("AC#", StrandMode.Forward, Dna))!;
        Assert.That(e.Message, Does.Contain("'#'").And.Contain("index 2"));
        using var dir = new TempDir();
        string path = CollectionSupport.Build(dir, ["ACGT"], null, tag: "msg").Target;
        using EsaSuffixTree legacyTree = CollectionSupport.Open(path);
        var refused = Assert.Throws<NotSupportedException>(() => CollectionIndex.Open(legacyTree).KCommon())!;
        Assert.That(refused.Message, Does.Contain("FastaOptions.Separator").And.Contain("no separator"));
        using EsaSuffixTree inMemory = EsaSuffixTree.Build("ACGT");
        var noMap = Assert.Throws<ArgumentException>(() => CollectionIndex.Open(inMemory))!;
        Assert.That(noMap.ParamName, Is.EqualTo("tree"));
        Assert.That(noMap.Message, Does.Contain("DOCMAP").And.Contain("RecordTable").And.Contain("FastaOptions.Separator"), "what is missing and the way out");
    }

    [Test]
    public void ATreeWithoutARecordTable_IsRefusedByName_WithTheWayOut()
    {
        using var dir = new TempDir();
        using EsaSuffixTree inMemory = EsaSuffixTree.Build("ACGTACGT");
        Assert.That(Assert.Throws<ArgumentException>(() => CollectionIndex.Open(inMemory))!.ParamName, Is.EqualTo("tree"));
        string plain = CollectionSupport.Build(dir, ["ACGT", "GGA"], null, table: false, tag: "plain").Target;
        using EsaSuffixTree noTable = CollectionSupport.Open(plain);
        Assert.That(DocumentMap.Of(noTable), Is.Null, "S3.6: a container built without the record table has no map");
        var e = Assert.Throws<ArgumentException>(() => CollectionIndex.Open(noTable))!;
        Assert.That(e.ParamName, Is.EqualTo("tree"));
        Assert.That(e.Message, Does.Contain("DOCMAP"));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the tree's life

    [Test]
    public void ADisposedTree_ThrowsObjectDisposed_FromEveryMethod_BeforeAnyArgumentCheck()
    {
        using var dir = new TempDir();
        EsaSuffixTree tree = CollectionSupport.Open(CollectionSupport.Build(dir, ["ACGTACGT", "GGTTAACC", "TTGA"], '#', tag: "dispose").Target);
        CollectionIndex index = CollectionIndex.Open(tree);
        index.PrepareCounting();
        KCommonSubstrings kCommon = index.KCommon();
        var hits = new CollectionHit[2];
        var documents = new long[2];
        var statistic = new StrandMatchingStatistic(Strand.Forward, 0, 0, 1, 1, 1);
        var seed = new Seed(Strand.Forward, 0, 1, 1, 1, 1, false);
        tree.Dispose();
        var ms = new MsStrandListSink([]);
        var sink = new MatchCountSink();
        (string Name, Action Call)[] calls =
        [
            ("LongCount", () => index.LongCount("ACG", StrandMode.Both, Dna)),
            ("LongCount, null alphabet", () => index.LongCount("ACG", StrandMode.Both, null!)),
            ("Locate", () => index.Locate("ACG", StrandMode.Both, Dna, 0, hits)),
            ("Locate, negative skip", () => index.Locate("ACG", StrandMode.Both, Dna, -1, hits)),
            ("ListDocuments", () => index.ListDocuments("ACG", StrandMode.Both, Dna, 0, documents)),
            ("CountDocuments", () => index.CountDocuments("ACG", StrandMode.Both, Dna)),
            ("CountDocuments, empty pattern", () => index.CountDocuments(string.Empty, StrandMode.Both, Dna)),
            ("PrepareCounting", () => index.PrepareCounting()),
            ("StreamMatchingStatistics", () => index.StreamMatchingStatistics("ACGT", StrandMode.Both, Dna, ref ms)),
            ("Locate(statistic)", () => index.Locate(statistic, 0, hits)),
            ("FindMaximalExactMatches", () => index.FindMaximalExactMatches("ACGT", 2, StrandMode.Both, Dna, ref sink)),
            ("FindMaximalUniqueMatches", () => index.FindMaximalUniqueMatches("ACGT", 2, StrandMode.Both, Dna, MumUniqueness.Both, ref sink)),
            ("CreateSeedFinder", () => index.CreateSeedFinder(new SeedOptions(3))),
            ("Locate(seed)", () => index.Locate(seed, 0, hits)),
            ("KCommon", () => index.KCommon()),
            ("Substrings", () => kCommon.Substrings(2)),
            ("Substrings of count 1", () => kCommon.Substrings(1)),
        ];
        foreach ((string name, Action call) in calls) Assert.Throws<ObjectDisposedException>(() => call(), name);
        Assert.Throws<ObjectDisposedException>(() => CollectionIndex.Open(tree));
        Assert.That((index.IsLegacy, index.Separator), Is.EqualTo((false, (char?)'#')), "the properties are fields and do not throw");
        Assert.That(index.Documents, Is.Not.Null);
        Assert.That((kCommon.Documents, kCommon.Length(2)), Is.EqualTo((3L, 2L)), "the lengths are in the object: no read of the tree");
    }

    [Test]
    public void ANullArgument_IsRefusedByName_WhereAnArgumentIsAReferenceType()
    {
        using MemoryCollection mc = Small();
        Assert.That(Assert.Throws<ArgumentNullException>(() => mc.Index.CreateSeedFinder(null!))!.ParamName, Is.EqualTo("options"));
        Assert.That(Assert.Throws<ArgumentNullException>(() => mc.Index.LongCount("A", StrandMode.Forward, null!))!.ParamName, Is.EqualTo("alphabet"));
        Assert.That(Assert.Throws<ArgumentNullException>(() => CollectionIndex.Open(null!))!.ParamName, Is.EqualTo("tree"));
    }

    [Test]
    public void ConcurrentReaders_FourThreads_OverOneCollectionIndex_GiveEqualAnswers_AndThePassIsBuiltOnce()
    {
        var rng = new SplitMix64(0x5337_0777UL);
        var docs = new List<string>();
        for (int k = 0; k < 120; k++) docs.Add(S3Random.Word(rng, "ACGT", rng.NextInt(60)));
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        string[] patterns = [.. Enumerable.Range(0, 40).Select(_ => S3Random.Word(rng, "ACGT", 1 + rng.NextInt(5)))];
        (long Count, long Documents, long Listed)[] expected = [.. patterns.Select(p => (mc.Index.LongCount(p, StrandMode.Both, Dna), CollectionsByDefinition.CountDocuments(mc.Layout, p, OracleStrandMode.Both, OracleAlphabet.Dna), (long)CollectionsByDefinition.ListDocuments(mc.Layout, p, OracleStrandMode.Both, OracleAlphabet.Dna).Count))];
        using MemoryCollection fresh = MemoryCollection.Of(docs, '#');
        var results = new (long, long, long)[4][];
        using var start = new Barrier(4);
        Thread[] threads = [.. Enumerable.Range(0, 4).Select(t => new Thread(() =>
        {
            start.SignalAndWait();
            var answers = new (long, long, long)[patterns.Length];
            var listed = new long[docs.Count + 1];
            for (int rep = 0; rep < 5; rep++)
            {
                for (int i = 0; i < patterns.Length; i++)
                {
                    int p = (i + t * 7) % patterns.Length;
                    answers[p] = (fresh.Index.LongCount(patterns[p], StrandMode.Both, Dna), fresh.Index.CountDocuments(patterns[p], StrandMode.Both, Dna), fresh.Index.ListDocuments(patterns[p], StrandMode.Both, Dna, 0, listed));
                }
            }

            results[t] = answers;
        }))];
        foreach (Thread t in threads) t.Start();
        foreach (Thread t in threads) t.Join();
        for (int t = 0; t < 4; t++) Assert.That(results[t], Is.EqualTo(expected), $"thread {t}");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- k-common

    [Test]
    public void KCommon_OfOneDocument_OfIdenticalDocuments_AndOfAllEmptyDocuments()
    {
        using (MemoryCollection one = MemoryCollection.Of(["ACGTT"], '#'))
        {
            KCommonSubstrings k = one.Index.KCommon();
            Assert.That((k.Documents, k.Length(1), k.Substrings(1)), Is.EqualTo((1L, 5L, new[] { "ACGTT" })));
        }

        using (MemoryCollection same = MemoryCollection.Of(["ACGT", "ACGT", "ACGT"], '#'))
        {
            KCommonSubstrings k = same.Index.KCommon();
            foreach (int q in new[] { 1, 2, 3 }) Assert.That((k.Length(q), k.Substrings(q)), Is.EqualTo((4L, new[] { "ACGT" })), $"q = {q}");
        }

        using (MemoryCollection empty = MemoryCollection.Of(["", "", ""], '#'))
        {
            KCommonSubstrings k = empty.Index.KCommon();
            foreach (int q in new[] { 1, 2, 3 }) Assert.That((k.Length(q), k.Substrings(q)), Is.EqualTo((0L, Array.Empty<string>())), $"q = {q}");
        }

        using MemoryCollection abc = MemoryCollection.Of(["abcd", "bcde", "cdef"], '#');
        KCommonSubstrings three = abc.Index.KCommon();
        Assert.That(Enumerable.Range(1, 3).Select(q => three.Length(q)), Is.EqualTo(new long[] { 4, 3, 2 }), "the worked example of DEFINITIONS section 4");
        Assert.That(three.Substrings(1), Is.EqualTo(new[] { "abcd", "bcde", "cdef" }));
        Assert.That(three.Substrings(2), Is.EqualTo(new[] { "bcd", "cde" }));
        Assert.That(three.Substrings(3), Is.EqualTo(new[] { "cd" }));
    }

    [Test]
    public void TheLongestCommonSubstring_OfAllTheDocuments_IsKCommonAtQEqualToR()
    {
        using MemoryCollection mc = MemoryCollection.Of(["TTACGTT", "GACGTCC", "CACGTA"], '#');
        KCommonSubstrings k = mc.Index.KCommon();
        Assert.That((k.Length(3), k.Substrings(3)), Is.EqualTo((4L, new[] { "ACGT" })));
        Assert.That(Global.FindLongestCommonSubstrings(["TTACGTT", "GACGTCC", "CACGTA"], 3), Is.EqualTo(k.Substrings(3)));
    }

    private static class Global
    {
        internal static IReadOnlyList<string> FindLongestCommonSubstrings(IReadOnlyList<string> texts, int q) => global::SuffixTree.SuffixTree.FindLongestCommonSubstrings(texts, q);
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the walks

    [Test]
    public void TheWalks_OfAQueryThatHoldsNoLetterOfTheCollection_AndOfTheEmptyQuery_GiveNoMatch()
    {
        using MemoryCollection mc = Small();
        var ms = new MsStrandListSink([]);
        mc.Index.StreamMatchingStatistics(string.Empty, StrandMode.Both, Dna, ref ms);
        Assert.That(ms.List, Is.Empty);
        mc.Index.StreamMatchingStatistics("NNN", StrandMode.Forward, Dna, ref ms);
        Assert.That(ms.List.Select(e => (e.Length, e.Count)), Is.EqualTo(new[] { (0L, 0L), (0L, 0L), (0L, 0L) }));
        var matches = new MatchCountSink();
        mc.Index.FindMaximalExactMatches("NNN", 1, StrandMode.Both, Dna, ref matches);
        mc.Index.FindMaximalUniqueMatches(string.Empty, 1, StrandMode.Both, Dna, MumUniqueness.Reference, ref matches);
        Assert.That(matches.Matches, Is.Zero);
        var seeds = new SeedListSink([]);
        mc.Index.CreateSeedFinder(new SeedOptions(2)).Find("NNN", StrandMode.Both, Dna, ref seeds);
        Assert.That(seeds.List, Is.Empty);
    }

    [Test]
    public void AMatch_OfTheWalks_IsGivenItsDocumentAndOffset_AndAMumIsUniqueInTheWholeCollection()
    {
        // ACGTT occurs once in document 0 and once in document 1: a MEM per document, but not a MUM (it is not unique in the collection)
        using MemoryCollection mc = MemoryCollection.Of(["GACGTTA", "CACGTTG", "TTTT"], '#');
        var mems = new List<CollectionMatch>();
        var memSink = new MatchListSink(mems);
        mc.Index.FindMaximalExactMatches("ACGTT", 5, StrandMode.Forward, Dna, ref memSink);
        Assert.That(mems.Select(m => (m.Document, m.Offset, m.QueryStart, m.Length)).Order(), Is.EqualTo(new[] { (0L, 1L, 0L, 5L), (1L, 1L, 0L, 5L) }));
        var mums = new List<CollectionMatch>();
        var mumSink = new MatchListSink(mums);
        mc.Index.FindMaximalUniqueMatches("ACGTT", 5, StrandMode.Forward, Dna, MumUniqueness.Reference, ref mumSink);
        Assert.That(mums, Is.Empty, "unique in the reference means unique in the whole text");
        mc.Index.FindMaximalUniqueMatches("GACGTTA", 7, StrandMode.Forward, Dna, MumUniqueness.Both, ref mumSink);
        Assert.That(mums.Select(m => (m.Document, m.Offset, m.QueryStart, m.Length)), Is.EqualTo(new[] { (0L, 0L, 0L, 7L) }));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the stated values

    [Test]
    public void TheBudgetFormula_IsMonotone_AndMaxCountingDocuments_IsTheLargestRThatFits()
    {
        foreach (long n in new long[] { 1, 100, 10_000, 1_000_000, 100_000_000 })
        {
            long previous = 0;
            foreach (long r in new long[] { 1, 2, 3, 24, 1_000, 100_000, 1_000_000 })
            {
                long bytes = CollectionIndex.CountingBytes(n, r);
                Assert.That(bytes, Is.GreaterThanOrEqualTo(previous), $"n = {n}, r = {r}: more documents never need fewer bytes");
                previous = bytes;
            }

            foreach (long budget in new long[] { 1_000, 100_000, 10_000_000, CollectionIndex.DefaultCountingBudgetBytes })
            {
                long largest = CollectionIndex.MaxCountingDocuments(n, budget);
                if (largest >= 1) Assert.That(CollectionIndex.CountingBytes(n, largest), Is.LessThanOrEqualTo(budget), $"n = {n}, budget {budget}");
                Assert.That(CollectionIndex.CountingBytes(n, largest + 1), Is.GreaterThan(budget), $"n = {n}, budget {budget}: one more document does not fit");
            }
        }

        long stated = CollectionIndex.MaxCountingDocuments(100_000_000);
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-REPORT definition=MaxCountingDocuments n=100000000 largest_r={stated} bytes_at_largest={CollectionIndex.CountingBytes(100_000_000, stated)} budget={CollectionIndex.DefaultCountingBudgetBytes}"));
        Assert.That(stated, Is.GreaterThanOrEqualTo(100_000), "the largest r at n = 10^8 is at least the r of the gate cell");
    }

    [Test]
    public void Locate_WithNoRoomForAHit_WritesNothing_AndRefusesNothingElse_InASeparatedAndInALegacyCollection()
    {
        foreach (char? separator in new char?[] { '#', null })
        {
            using MemoryCollection c = MemoryCollection.Of(["ACGTACGT", "GGTTAACC", "ACGT"], separator);
            foreach (StrandMode mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
            {
                Assert.That(c.Index.Locate("AC", mode, Dna, 0, Span<CollectionHit>.Empty), Is.EqualTo(0), $"separator {separator}, {mode}");
                Assert.That(c.Index.Locate("AC", mode, Dna, 5, Span<CollectionHit>.Empty), Is.EqualTo(0), $"separator {separator}, {mode}, a skip");
                Assert.That(c.Index.ListDocuments("AC", mode, Dna, 0, Span<long>.Empty), Is.EqualTo(0), $"separator {separator}, {mode}");
            }

            Assert.Throws<ArgumentOutOfRangeException>(() => c.Index.Locate("AC", StrandMode.Both, Dna, -1, Span<CollectionHit>.Empty), "a negative skip is refused even when there is no room");
        }
    }

    [Test]
    public void TheRefusalOfAnOutOfRangeQ_CarriesTheValue_AndNamesTheRange()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGT", "GGA", "TTAC"], '#');
        KCommonSubstrings k = mc.Index.KCommon();
        Assert.That(k.Documents, Is.EqualTo(3));
        foreach (long q in new long[] { 0, -3, 4, 100, long.MinValue, long.MaxValue })
        {
            foreach (Action call in new Action[] { () => k.Length(q), () => k.Substrings(q) })
            {
                ArgumentOutOfRangeException e = Assert.Throws<ArgumentOutOfRangeException>(() => call())!;
                Assert.That(e.ParamName, Is.EqualTo("q"));
                Assert.That(e.ActualValue, Is.EqualTo(q));
                Assert.That(e.Message, Does.Contain("1 to 3"), "the range is named");
            }
        }

        for (long q = 1; q <= 3; q++) Assert.That(k.Length(q), Is.GreaterThanOrEqualTo(0), $"q = {q} is in range");
    }

    [Test]
    public void APatternLongerThanTheLastDocument_IsCountedInALegacyCollection_WhereTheSliceIsLargerThanTheBorderZones()
    {
        // the slice of AAAA (10 occurrences) is larger than the zones (3 letters of the one border), so the count subtracts the occurrences that cross the border; the zone reaches
        // the end of the text, where the pattern would run past it
        string[] docs = [new string('A', 10), "AA"];
        using MemoryCollection legacy = MemoryCollection.Of(docs, null);
        foreach (string pattern in new[] { "AAAA", "AAAAA", "AAAAAAAAAAAAA", "AAC", "AAAAAAAAAAAAAAAA", "A", "AA" })
        {
            var expected = new List<(long Document, long Offset)>();
            for (int d = 0; d < docs.Length; d++)
            {
                for (int at = 0; at + pattern.Length <= docs[d].Length; at++)
                {
                    if (string.CompareOrdinal(docs[d], at, pattern, 0, pattern.Length) == 0) expected.Add((d, at));
                }
            }

            Assert.That(legacy.Index.LongCount(pattern, StrandMode.Forward, Dna), Is.EqualTo(expected.Count), pattern);
            List<CollectionHit> located = CollectionChecks.LocateAll(legacy.Index, pattern, StrandMode.Forward, Dna, 3);
            Assert.That(located.Select(h => (h.Document, h.Offset)).Order().ToArray(), Is.EqualTo(expected.ToArray()), pattern);
        }

        Assert.That(legacy.Index.LongCount("AAAA", StrandMode.Forward, Dna), Is.EqualTo(7), "a document of 10 letters holds 7 and the one of 2 letters none");
    }

    [Test]
    public void TheStringsOfKCommon_AreOrderedOrdinally_AndTwoStringsThatDifferInTheCaseAreTwoStrings()
    {
        using MemoryCollection mc = MemoryCollection.Of(["abZAB", "ABYab"], '#');
        KCommonSubstrings k = mc.Index.KCommon();
        Assert.That(k.Length(2), Is.EqualTo(2));
        Assert.That(k.Substrings(2), Is.EqualTo(new[] { "AB", "ab" }), "ordinal order: the capitals come first, and both strings are kept");
    }

    [Test]
    public void AQueryWithALetterThatHasNoComplement_IsRefusedByName_BeforeALegacyContainerIsRefusedTheWalk()
    {
        using MemoryCollection legacy = MemoryCollection.Of(["ACGT", "GGA"], null);
        var ms = new MsStrandListSink([]);
        var sink = new MatchCountSink();
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            Assert.That(Assert.Throws<ArgumentException>(() => legacy.Index.StreamMatchingStatistics("ACZT", mode, Dna, ref ms))!.ParamName, Is.EqualTo("query"), $"{mode}: the argument is refused before the container is");
            Assert.That(Assert.Throws<ArgumentException>(() => legacy.Index.FindMaximalExactMatches("ACZT", 1, mode, Dna, ref sink))!.ParamName, Is.EqualTo("query"), $"{mode}");
            Assert.That(Assert.Throws<ArgumentException>(() => legacy.Index.FindMaximalUniqueMatches("ACZT", 1, mode, Dna, MumUniqueness.Both, ref sink))!.ParamName, Is.EqualTo("query"), $"{mode}");
        }

        Assert.Throws<NotSupportedException>(() => legacy.Index.StreamMatchingStatistics("ACZT", StrandMode.Forward, Dna, ref ms), "Forward needs no complement: the container is what is refused");
        Assert.Throws<NotSupportedException>(() => legacy.Index.StreamMatchingStatistics("ACGT", StrandMode.Both, Dna, ref ms));
        Assert.Throws<NotSupportedException>(() => legacy.Index.FindMaximalExactMatches("ACGT", 1, StrandMode.Both, Dna, ref sink));
        Assert.Throws<NotSupportedException>(() => legacy.Index.FindMaximalUniqueMatches("ACGT", 1, StrandMode.Both, Dna, MumUniqueness.Both, ref sink));
    }

    [Test]
    public void AStructSinkThatHoldsItsStateInItself_ReceivesTheMatches_OfTheMemWalkAndOfTheMumWalk()
    {
        var rng = new SplitMix64(0x5337_2003UL);
        string[] docs = [S3Random.Word(rng, "ACGT", 300), S3Random.Word(rng, "ACGT", 200), S3Random.Word(rng, "ACGT", 250)];
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        string query = string.Concat(docs[1].AsSpan(20, 40), "TTTT", docs[2].AsSpan(100, 30));
        string reverse = new([.. query.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' })]);
        foreach (StrandMode mode in CollectionChecks.Modes)
        {
            string q = mode == StrandMode.Reverse ? reverse : query;
            var mems = new List<CollectionMatch>();
            var memList = new MatchListSink(mems);
            mc.Index.FindMaximalExactMatches(q, 12, mode, Dna, ref memList);
            var memValue = new MatchCountSink();
            mc.Index.FindMaximalExactMatches(q, 12, mode, Dna, ref memValue);
            Assert.That(mems.Count, Is.GreaterThan(0), $"{mode}: the query holds a stretch of document 1 and one of document 2");
            Assert.That((memValue.Matches, memValue.Sum), Is.EqualTo(((long)mems.Count, mems.Sum(m => m.Length + m.Document + m.Offset))), $"{mode}: the MEM sink");
            foreach (MumUniqueness uniqueness in new[] { MumUniqueness.Both, MumUniqueness.Reference })
            {
                var mums = new List<CollectionMatch>();
                var mumList = new MatchListSink(mums);
                mc.Index.FindMaximalUniqueMatches(q, 12, mode, Dna, uniqueness, ref mumList);
                var mumValue = new MatchCountSink();
                mc.Index.FindMaximalUniqueMatches(q, 12, mode, Dna, uniqueness, ref mumValue);
                Assert.That(mums.Count, Is.GreaterThan(0), $"{mode} {uniqueness}: a stretch of 40 random letters is unique");
                Assert.That((mumValue.Matches, mumValue.Sum), Is.EqualTo(((long)mums.Count, mums.Sum(m => m.Length + m.Document + m.Offset))), $"{mode} {uniqueness}: the MUM sink");
            }
        }
    }

    [Test]
    public void AnArgumentError_IsRefusedByName_BeforeALegacyContainerIsRefusedTheWalk()
    {
        using MemoryCollection legacy = MemoryCollection.Of(["ACGT", "GGA"], null);
        var ms = new MsStrandListSink([]);
        var sink = new MatchCountSink();
        var hits = new CollectionHit[2];
        var statistic = new StrandMatchingStatistic(Strand.Forward, 0, 0, 1, 1, 1);
        var seed = new Seed(Strand.Forward, 0, 1, 1, 1, 1, false);
        (Action Call, Type Type, string Name)[] refused =
        [
            (() => legacy.Index.StreamMatchingStatistics("ACGT", (StrandMode)5, Dna, ref ms), typeof(ArgumentOutOfRangeException), "mode"),
            (() => legacy.Index.StreamMatchingStatistics("ACGT", StrandMode.Forward, null!, ref ms), typeof(ArgumentNullException), "alphabet"),
            (() => legacy.Index.Locate(statistic, -1, hits), typeof(ArgumentOutOfRangeException), "skip"),
            (() => legacy.Index.Locate(seed, -1, hits), typeof(ArgumentOutOfRangeException), "skip"),
            (() => legacy.Index.FindMaximalExactMatches("ACGT", 0, StrandMode.Forward, Dna, ref sink), typeof(ArgumentOutOfRangeException), "minLength"),
            (() => legacy.Index.FindMaximalExactMatches("ACGT", 1, StrandMode.Forward, Dna, ref sink, (MatchOrder)9), typeof(ArgumentOutOfRangeException), "order"),
            (() => legacy.Index.FindMaximalUniqueMatches("ACGT", -1, StrandMode.Forward, Dna, MumUniqueness.Both, ref sink), typeof(ArgumentOutOfRangeException), "minLength"),
            (() => legacy.Index.FindMaximalUniqueMatches("ACGT", 0, StrandMode.Forward, Dna, MumUniqueness.Both, ref sink), typeof(ArgumentOutOfRangeException), "minLength"),
            (() => legacy.Index.FindMaximalUniqueMatches("ACGT", 1, StrandMode.Forward, Dna, (MumUniqueness)5, ref sink), typeof(ArgumentOutOfRangeException), "uniqueness"),
            (() => legacy.Index.CreateSeedFinder(null!), typeof(ArgumentNullException), "options"),
        ];
        foreach ((Action call, Type type, string name) in refused)
        {
            Exception e = Assert.Throws(type, () => call(), name)!;
            Assert.That(e is ArgumentException { ParamName: { } p } && p == name, Is.True, $"{type.Name} for {name}: a legacy container is not what is refused first");
        }

        Assert.Throws<NotSupportedException>(() => legacy.Index.Locate(statistic, 0, hits), "with valid arguments the container is refused");
        Assert.Throws<NotSupportedException>(() => legacy.Index.Locate(seed, 0, hits));
        Assert.Throws<NotSupportedException>(() => legacy.Index.CreateSeedFinder(new SeedOptions(3)));
    }
}
