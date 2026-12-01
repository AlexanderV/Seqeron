using SuffixTree.Esa.External;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.6 over sparse containers (category <c>Large</c>, explicit): the long entry <see cref="SuffixIndexFactory.OpenIndex"/> and the 32-bit entries at the limits of the table (<see cref="IndexLimits"/>, review row R10). The shell of
/// <c>a^n</c> (the real ends of every section, the middle a hole) has the closed form <c>count(a^k) = n - k + 1</c>, <c>SA[r] = n - r</c>, so everything at the two ends of the text is checked against a number.
/// <list type="bullet">
/// <item>R10: a container of 2,147,483,591 to 2,147,483,646 symbols (the 56 above <c>Array.MaxLength - 1</c>) is refused by <c>Open</c> and <c>EsaSuffixTreeFactory.Open</c> with <see cref="NotSupportedException"/> that names the table and the long entry, never an
/// <see cref="OutOfMemoryException"/>; the container of exactly <see cref="IndexLimits.MaxFacadeText"/> symbols is opened.</item>
/// <item><c>OpenIndex</c> opens the container of every size that the reader holds (2^31 - 1 .. 2^32 - 4 symbols with 4-byte positions, and from work package S2.7 2^32 - 3 and more with 5-byte positions) and answers the long members; the 32-bit members of that tree answer when the answer is a 32-bit number and are
/// <see cref="NotSupportedException"/> otherwise (an overflow, a wrapped number or an <see cref="OutOfMemoryException"/> is a defect).</item>
/// </list>
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class OpenIndexLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    /// <summary>The sizes of the long entry: the 56 of R10 are tested one by one in their own test; here the first, the last, the borders of the 32-bit numbers and of the 4-byte width, and (S2.7, the gate "OpenIndex answers a^k at 2^32 + k") the first and a later size of the 5-byte width.</summary>
    internal static readonly long[] Sizes = [IndexLimits.MaxFacadeText, IndexLimits.MaxFacadeText + 1, IndexLimits.MaxFacadeText + 2, int.MaxValue - 1L, int.MaxValue, TwoTo31, TwoTo31 + 10, TwoTo32 - 4, TwoTo32 - 3, TwoTo32 + 10];

    private static readonly EsaAccessMode[] Modes = [EsaAccessMode.Checked, EsaAccessMode.Trusted];

    public static IEnumerable<object[]> Cases() => Sizes.SelectMany(n => Modes.Select(m => new object[] { n, m }));

    private static EsaOpenOptions At(EsaAccessMode access = EsaAccessMode.Checked) => new() { Validation = EsaValidationLevel.Header, Access = access };

    private static string A(int k) => new('a', k);

    private string Shell(long n, bool psi = true)
    {
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, psi: psi);
        return WriteContainer("openindex", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
    }

    // ------------------------------------------------------------------------------------------------ R10

    [Test]
    public void R10_EveryContainerOfTheFiftySixAboveTheLimit_IsRefusedByTheFacadeEntries_ByNameAndNeverOutOfMemory()
    {
        for (long n = IndexLimits.MaxFacadeText + 1; n <= int.MaxValue - 1L; n++)
        {
            string path = Shell(n);
            NotSupportedException viaDispatcher = Assert.Throws<NotSupportedException>(() => SuffixIndexFactory.Open(path, At()))!;
            Assert.That(viaDispatcher.Message, Does.Contain($"{n} symbols").And.Contain($"MaxFacadeText = {IndexLimits.MaxFacadeText}").And.Contain("long API").And.Contain("OpenIndex"), $"n = {n}");
            NotSupportedException viaFactory = Assert.Throws<NotSupportedException>(() => EsaSuffixTreeFactory.Open(path, At()))!;
            Assert.That(viaFactory.Message, Is.EqualTo(viaDispatcher.Message), $"n = {n}");
            File.Delete(path);
        }
    }

    [Test]
    public void R10_TheContainerOfExactlyTheLimit_IsOpenedByTheFacadeEntries_AndAnswers()
    {
        string path = Shell(IndexLimits.MaxFacadeText);
        using var tree = (EsaSuffixTree)SuffixIndexFactory.Open(path, At());
        Assert.That(tree.TextLength, Is.EqualTo(IndexLimits.MaxFacadeText));
        Assert.That(tree.CountOccurrences(A(2000)), Is.EqualTo((int)(IndexLimits.MaxFacadeText - 1999)), "the count of a^2000 is a 32-bit number here");
        Assert.That(tree.LeafCount, Is.EqualTo((int)IndexLimits.MaxFacadeText), "n leaves (the terminator-only leaf is not counted, as for the other trees)");
        using EsaSuffixTree again = EsaSuffixTreeFactory.Open(path, At());
        Assert.That(again.IsEmpty, Is.False);
    }

    [Test]
    public void R10_TheStructureLevel_RefusesAboveItsLimit_QuotingTheTable()
    {
        string path = Shell(IndexLimits.MaxStructureLevel + 1);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure }).Dispose())!;
        Assert.That(e.Message, Does.Contain($"MaxStructureLevel = {IndexLimits.MaxStructureLevel}"));
    }

    // ------------------------------------------------------------------------------------------------ the long entry

    [TestCaseSource(nameof(Cases))]
    public void OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(long n, EsaAccessMode access)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(n), At(access));
        Assert.That(tree.TextLength, Is.EqualTo(n));
        Assert.That(tree.NodeCountLong, Is.EqualTo(new PowerOfA(n).NodeCount), "the header's node count, 2n + 1 for a^n, as a 64-bit number");
        Assert.That(tree.Root, Is.EqualTo(new IndexLocus(0, n, 0, 0)));
        Assert.That(tree.LongCount(string.Empty), Is.EqualTo(n));
        foreach (int k in new[] { 1, 2, 3, 4, 40, 1000, 3000 })
            Assert.That(tree.LongCount(A(k)), Is.EqualTo(n - k + 1), $"count of a^{k}");
        Assert.That(tree.LongCount("b"), Is.Zero);
        Assert.That(tree.LongCount("aab"), Is.Zero);
        Assert.That(tree.Contains(A(3000)), Is.True);
        Assert.That(tree.Contains("b"), Is.False);
        Assert.That(tree.TryFind(A(4), out IndexLocus locus), Is.True);
        Assert.That(locus, Is.EqualTo(new IndexLocus(4, n, 4, 4)));
        Assert.That(tree.Count(locus), Is.EqualTo(n - 3));
        Assert.That(tree.TryFind("ab", out IndexLocus none), Is.False);
        Assert.That(none, Is.EqualTo(default(IndexLocus)));
        Assert.That(tree.TryFind(string.Empty, out IndexLocus root), Is.True);
        Assert.That(root, Is.EqualTo(tree.Root));
    }

    [TestCaseSource(nameof(Cases))]
    public void OpenIndex_LocatePagesAcross2To31_AndTheSequenceIsLazy(long n, EsaAccessMode access)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(n), At(access));
        var page = new long[3];
        Assert.That(tree.Locate(A(4), 0, page), Is.EqualTo(3));
        Assert.That(page, Is.EqualTo(new[] { n - 4, n - 5, n - 6 }), "suffix-array order: the longest suffix first");
        Assert.That(tree.Locate(A(4), 5, page), Is.EqualTo(3));
        Assert.That(page, Is.EqualTo(new[] { n - 9, n - 10, n - 11 }));
        long count = n - 3;
        Assert.That(tree.Locate(A(4), count - 2, page), Is.EqualTo(2), "the last page: the two shortest suffixes");
        Assert.That(page.Take(2), Is.EqualTo(new long[] { 1, 0 }));
        Assert.That(tree.Locate(A(4), count - 1, page), Is.EqualTo(1));
        Assert.That(page[0], Is.Zero);
        Assert.That(tree.Locate(A(4), count, page), Is.Zero);
        Assert.That(tree.Locate(A(4), long.MaxValue, page), Is.Zero);
        Assert.That(tree.Locate("b", 0, page), Is.Zero);
        Assert.That(() => tree.Locate(A(4), -1, page), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(tree.EnumerateOccurrences(A(4)).Take(3), Is.EqualTo(new[] { n - 4, n - 5, n - 6 }));
        Assert.That(tree.EnumerateOccurrences("b"), Is.Empty);
        Assert.That(tree.EnumerateOccurrences(A(2000)).Take(1), Is.EqualTo(new[] { n - 2000 }));
        // the positions across the border of the 32-bit numbers: the suffix array entry of the rank 2^31 - 5 or so of a^n (position n - r)
        if (n > TwoTo31 + 8) Assert.That(tree.SuffixAt(TwoTo31 - 1), Is.EqualTo(n - TwoTo31 + 1).Or.EqualTo(0), "the entry in the hole reads 0, a shell is real at its ends only");
    }

    // ------------------------------------------------------------------------------------------------ the 32-bit members of the long tree

    private static T? Outcome<T>(Func<T> call, out Exception? error) where T : class
    {
        try
        {
            error = null;
            return call();
        }
        catch (Exception e)
        {
            error = e;
            return null;
        }
    }

    /// <summary>The call returns a value that <paramref name="check"/> accepts, or throws <see cref="NotSupportedException"/>; any other exception is the defect.</summary>
    private static void AnswerOrRefuse(string what, Action call, Action? check = null, bool mustRefuse = false)
    {
        try
        {
            call();
            if (mustRefuse) Assert.Fail($"{what}: answered, but the answer does not fit the 32-bit surface");
            check?.Invoke();
        }
        catch (NotSupportedException)
        {
            // allowed (and required when mustRefuse): the answer does not fit the 32-bit surface and the message names what to use instead
        }
        catch (Exception e) when (e is not AssertionException and not SuccessException)
        {
            Assert.Fail($"{what}: {e.GetType().Name}: {e.Message} (the 32-bit surface of a long tree answers or refuses with NotSupportedException)");
        }
    }

    [TestCase(IndexLimits.MaxFacadeText + 2, EsaAccessMode.Checked)]
    [TestCase(IndexLimits.MaxFacadeText + 56, EsaAccessMode.Checked)]
    [TestCase(int.MaxValue, EsaAccessMode.Checked)]
    [TestCase(TwoTo31 + 10, EsaAccessMode.Checked)]
    [TestCase(TwoTo31 + 10, EsaAccessMode.Trusted)]
    [TestCase(TwoTo32 - 4, EsaAccessMode.Checked)]
    [TestCase(TwoTo32 - 3, EsaAccessMode.Checked)]
    [TestCase(TwoTo32 + 10, EsaAccessMode.Checked)]
    [TestCase(TwoTo32 + 10, EsaAccessMode.Trusted)]
    public void TheInt32Members_OfATreeAboveTheFacadeLimit_AnswerWhatFitsAndRefuseTheRestByName(long n, EsaAccessMode access)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(n), At(access));
        bool lengthFits = n <= int.MaxValue;
        // the members whose answer is a 32-bit number when it fits
        Assert.That(tree.IsEmpty, Is.False);
        Assert.That(() => tree.NodeCount, Throws.TypeOf<NotSupportedException>(), "a^n has about 2n nodes");
        if (lengthFits) Assert.That(tree.LeafCount, Is.EqualTo((int)n));
        else Assert.That(() => tree.LeafCount, Throws.TypeOf<NotSupportedException>().With.Message.Contain("LeafCount"));
        if (lengthFits) Assert.That(tree.MaxDepth, Is.EqualTo((int)n));
        else Assert.That(() => tree.MaxDepth, Throws.TypeOf<NotSupportedException>());
        Assert.That(tree.Contains(A(3000)), Is.True);
        Assert.That(tree.Contains("b"), Is.False);
        Assert.That(tree.CountOccurrences("b"), Is.Zero);
        Assert.That(tree.CountOccurrences("aab"), Is.Zero);
        if (n - 3 <= int.MaxValue) Assert.That(tree.CountOccurrences(A(4)), Is.EqualTo((int)(n - 3)));
        else Assert.That(() => tree.CountOccurrences(A(4)), Throws.TypeOf<NotSupportedException>().With.Message.Contain("LongCount"));
        // a count that is a 32-bit number in a tree whose ranks are not: the suffixes of a^3000 are the ranks 3000 .. n, so for n above int.MaxValue the 32-bit descent would refuse the rank whatever the count is
        if (n - 2999 <= int.MaxValue) Assert.That(tree.CountOccurrences(A(3000)), Is.EqualTo((int)(n - 2999)), "the count of a^3000 fits an int; the ranks of its interval end above int.MaxValue");
        else Assert.That(() => tree.CountOccurrences(A(3000)), Throws.TypeOf<NotSupportedException>().With.Message.Contain("LongCount"));
        // the span overloads are separate members of the facade: the same answers
        if (n - 2999 <= int.MaxValue) Assert.That(tree.CountOccurrences(A(3000).AsSpan()), Is.EqualTo((int)(n - 2999)), "the span overload");
        else Assert.That(() => tree.CountOccurrences(A(3000).AsSpan()), Throws.TypeOf<NotSupportedException>().With.Message.Contain("LongCount"));
        if (n - 3 <= int.MaxValue) Assert.That(tree.CountOccurrences(A(4).AsSpan()), Is.EqualTo((int)(n - 3)));
        else Assert.That(() => tree.CountOccurrences(A(4).AsSpan()), Throws.TypeOf<NotSupportedException>().With.Message.Contain("LongCount"));
        Assert.That(tree.CountOccurrences("b".AsSpan()), Is.Zero);
        Assert.That(tree.FindAllOccurrences("b".AsSpan()), Is.Empty);
        Assert.That(() => tree.FindAllOccurrences("a".AsSpan()), Throws.TypeOf<NotSupportedException>(), "n occurrences");
        Assert.That(() => tree.FindAllOccurrences(ReadOnlySpan<char>.Empty), Throws.TypeOf<NotSupportedException>(), "the empty pattern: n positions");
        if (lengthFits) Assert.That(tree.CountOccurrences(string.Empty), Is.EqualTo((int)n));
        else Assert.That(() => tree.CountOccurrences(string.Empty), Throws.TypeOf<NotSupportedException>());
        Assert.That(tree.FindAllOccurrences("b"), Is.Empty);
        Assert.That(tree.FindAllOccurrences("aab"), Is.Empty);
        // an answer of more than Array.MaxLength numbers is no answer of the 32-bit surface
        Assert.That(() => tree.FindAllOccurrences("a"), Throws.TypeOf<NotSupportedException>().With.Message.Contain("Locate").Or.Message.Contain("EnumerateOccurrences"), "n occurrences");
        Assert.That(() => tree.FindAllOccurrences(string.Empty), Throws.TypeOf<NotSupportedException>());
        // the text as the 32-bit source: the indices below int.MaxValue read, the length is refused above it
        ITextSource text = tree.Text;
        Assert.That(text[0], Is.EqualTo('a'));
        Assert.That(text[(int)Math.Min(n - 1, int.MaxValue - 10)], Is.EqualTo('a'), "an index below n and below int.MaxValue reads (a shell has only the letter a)");
        Assert.That(text.Substring(0, 5), Is.EqualTo("aaaaa"));
        if (lengthFits) Assert.That(text.Length, Is.EqualTo((int)n));
        else Assert.That(() => text.Length, Throws.TypeOf<NotSupportedException>().With.Message.Contain("IIndexText"));
        Assert.That(() => text.ToString(), Throws.TypeOf<NotSupportedException>(), "a string of more than IndexLimits.MaxString symbols is no string");
        Assert.That(() => text.Substring(0, checked((int)IndexLimits.MaxString) + 1), Throws.TypeOf<NotSupportedException>(), "one more than the longest string");

        // the members that build a string, a list of strings or a table of n numbers
        AnswerOrRefuse("LongestRepeatedSubstring", () => tree.LongestRepeatedSubstring(), mustRefuse: true);
        AnswerOrRefuse("LongestRepeatedSubstringMemory", () => tree.LongestRepeatedSubstringMemory(), mustRefuse: true);
        AnswerOrRefuse("GetAllSuffixes", () => tree.GetAllSuffixes(), mustRefuse: true);
        Assert.That(tree.EnumerateSuffixes().Take(3), Is.EqualTo(new[] { "a", "aa", "aaa" }), "the sequence is lazy: the shortest suffixes first, the long ones are never built");
        AnswerOrRefuse("PrintTree", () => tree.PrintTree(), mustRefuse: true);
        AnswerOrRefuse("Traverse", () => tree.Traverse(new NoVisitor()), mustRefuse: true);
        // the generic algorithms are 32-bit: above int.MaxValue symbols they are refused by name before anything is read (their 64-bit copies are stage S3's); up to it they answer, and the pack that they build over a shell takes seconds
        if (!lengthFits)
        {
            AnswerOrRefuse("LongestCommonSubstring", () => tree.LongestCommonSubstring("aaaa"), mustRefuse: true);
            AnswerOrRefuse("LongestCommonSubstringInfo", () => tree.LongestCommonSubstringInfo("aaaa"), mustRefuse: true);
            AnswerOrRefuse("FindAllLongestCommonSubstrings", () => tree.FindAllLongestCommonSubstrings("aaaa"), mustRefuse: true);
            AnswerOrRefuse("FindAllDistinctLongestCommonSubstrings", () => tree.FindAllDistinctLongestCommonSubstrings("aaaa"), mustRefuse: true);
            AnswerOrRefuse("FindExactMatchAnchors", () => tree.FindExactMatchAnchors("aaaa", 2), mustRefuse: true);
            AnswerOrRefuse("FindMaximalExactMatches", () => tree.FindMaximalExactMatches("aaaa", 2), mustRefuse: true);
            AnswerOrRefuse("FindMaximalUniqueMatches", () => tree.FindMaximalUniqueMatches("aaaa", 2), mustRefuse: true);
            AnswerOrRefuse("FindMaximalRepeatedPairs", () => tree.FindMaximalRepeatedPairs(3), mustRefuse: true);
        }
    }

    /// <summary>The shell of <c>a^(n-1) b</c> (the text <c>(a^k b)*</c> with k = n - 1): real ends, so the pattern <c>b</c> (the last rank) and <c>ab</c> (the one before it) are answered from real entries.</summary>
    private string ShellAkB(long n)
    {
        ClosedFormText f = new PeriodicAkB(n, n - 1);
        SparseSpec spec = SparseSpec.For(f, psi: true);
        return WriteContainer("akb", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
    }

    /// <summary>
    /// The 32-bit list of positions at the border of the 32-bit numbers (no allocation of any size: the patterns occur once): <c>b</c> at the position n - 1 and <c>ab</c> at n - 2 of the text <c>a^(n-1) b</c>. A position up to
    /// <see cref="int.MaxValue"/> is an answer of <c>FindAllOccurrences</c>, one above is <see cref="NotSupportedException"/> that names the 64-bit members; the long members answer at 64 bits in both cases.
    /// </summary>
    [TestCase(TwoTo31)]
    [TestCase(TwoTo31 + 1)]
    [TestCase(TwoTo31 + 10)]
    public void FindAllOccurrences_AtTheBorderOfThe32BitPositions_AnswersTheLastOneThatFits_AndRefusesTheNextByName(long n)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(ShellAkB(n), At());
        Assert.That(tree.LongCount("b"), Is.EqualTo(1));
        Assert.That(tree.LongCount("ab"), Is.EqualTo(1));
        Assert.That(tree.LongCount("aab"), Is.EqualTo(1));
        Assert.That(tree.EnumerateOccurrences("b"), Is.EqualTo(new[] { n - 1 }));
        Assert.That(tree.EnumerateOccurrences("ab"), Is.EqualTo(new[] { n - 2 }));
        var page = new long[2];
        Assert.That(tree.Locate("b", 0, page), Is.EqualTo(1));
        Assert.That(page[0], Is.EqualTo(n - 1));
        Assert.That(tree.CountOccurrences("b"), Is.EqualTo(1), "the count is a 32-bit number whatever the positions are");
        foreach ((string pattern, long position) in new[] { ("b", n - 1), ("ab", n - 2) })
        {
            if (position <= int.MaxValue)
            {
                Assert.That(tree.FindAllOccurrences(pattern), Is.EqualTo(new[] { (int)position }), $"'{pattern}' at {position}: the last position that is a 32-bit number");
                Assert.That(tree.FindAllOccurrences(pattern.AsSpan()), Is.EqualTo(new[] { (int)position }), $"'{pattern}' at {position} (the span overload)");
            }
            else
            {
                Assert.That(() => tree.FindAllOccurrences(pattern), Throws.TypeOf<NotSupportedException>().With.Message.Contain(position.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Message.Contain("64-bit positions"), $"'{pattern}' at {position}");
                Assert.That(() => tree.FindAllOccurrences(pattern.AsSpan()), Throws.TypeOf<NotSupportedException>().With.Message.Contain("64-bit positions"), $"'{pattern}' at {position} (the span overload)");
            }
            Assert.That(tree.CountOccurrences(pattern.AsSpan()), Is.EqualTo(1), $"'{pattern}' (the span overload): the count is a 32-bit number whatever the ranks are");
        }
    }

    [Test]
    public void TheConstructorOfTheFacade_RefusesAContainerAboveTheLimit_AsTheEntryDoes()
    {
        using SesaFile file = SesaFile.Open(Shell(IndexLimits.MaxFacadeText + 1), At());
        Assert.That(() => new EsaSuffixTree(EsaIndex.FromFile(file)), Throws.TypeOf<NotSupportedException>().With.Message.Contain($"MaxFacadeText = {IndexLimits.MaxFacadeText}"));
    }

    [Test]
    public void AStringOfExactlyTheLongestLength_IsMade_AndOneMoreIsRefusedByName()
    {
        // the one test that allocates (a string of 2 GB): the limit of IndexLimits.MaxString is the runtime's, and a text of a container of that many symbols gives the string
        long n = IndexLimits.MaxString + 20;
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(n), At());
        string whole = tree.Text.Substring(0, (int)IndexLimits.MaxString);
        Assert.That(whole, Has.Length.EqualTo((int)IndexLimits.MaxString));
        Assert.That(whole[0], Is.EqualTo('a'));
        Assert.That(() => tree.Text.Substring(0, (int)IndexLimits.MaxString + 1), Throws.TypeOf<NotSupportedException>().With.Message.Contain($"MaxString = {IndexLimits.MaxString}"));
    }

    private sealed class NoVisitor : ISuffixTreeVisitor
    {
        public void VisitNode(int startIndex, int endIndex, int leafCount, int childCount, int depth)
        {
        }

        public void EnterBranch(int key)
        {
        }

        public void ExitBranch()
        {
        }
    }

    [Test]
    public void TheOtherEntries_AreTheSameTreeAboveTheLimit_TheDefectOfR10WasTheOnlyDifference()
    {
        // the long members of the tree that OpenIndex returns are those of the contract: the navigation at the ends of the text (the closed form of a^n: the link of a^k is a^(k-1))
        long n = IndexLimits.MaxFacadeText + 20;
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(n), At());
        Assert.That(tree.TryFind(A(5), out IndexLocus a5), Is.True);
        Assert.That(tree.TryParent(a5, out IndexLocus parent), Is.True);
        Assert.That(parent, Is.EqualTo(new IndexLocus(4, n, 4, 4)));
        Assert.That(tree.SuffixAt(0), Is.EqualTo(n));
        Assert.That(tree.SuffixAt(n), Is.Zero);
        Assert.That(tree.LcpAt(5), Is.EqualTo(4));
        Assert.That(tree.Support(IndexOperation.SuffixLink), Is.Not.EqualTo(IndexSupport.Unsupported));
    }
}
