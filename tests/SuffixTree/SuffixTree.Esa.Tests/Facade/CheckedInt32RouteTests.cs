using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Facade;

/// <summary>
/// The route of the 32-bit members of a tree that is beyond the 32-bit surface (work package S2.6): such a tree cannot be made in memory and the sparse containers of <c>OpenIndexLargeTests</c> have a hole for a middle, so the route is run
/// over small texts through the constructor that forces it, and its answers are compared with those of the ordinary route (the S1 code) for every pattern: the count, the positions in their order, the empty text, the empty pattern, a pattern
/// with more occurrences than a page of the paging loop holds, a container as well as a string. What only a text of that length can show (the refusals at <see cref="int.MaxValue"/> and <see cref="Array.MaxLength"/>) is tested at the bridges
/// (<see cref="IntBridgeTests"/>) and over the shells of <c>OpenIndexLargeTests</c>.
/// </summary>
[TestFixture]
public class CheckedInt32RouteTests
{
    private static string[] Texts =>
    [
        "", "a", "ab", "banana", "mississippi", "abracadabra", new string('a', 1000), string.Concat(Enumerable.Repeat("ab", 700)),
        StringFamilies.Random(600, 3, 0xC41), StringFamilies.RandomDna(3000, 0xC42), StringFamilies.Fibonacci(700),
    ];

    private static IEnumerable<string> Patterns(string text)
    {
        yield return string.Empty;
        yield return "a";
        yield return "b";
        yield return "ab";
        yield return "q";
        yield return text + "a";
        for (int i = 0; i + 3 <= text.Length; i += Math.Max(1, text.Length / 17)) yield return text.Substring(i, 3);
        if (text.Length >= 40) yield return text[5..40];
    }

    [TestCaseSource(nameof(Texts))]
    public void TheCheckedRoute_AnswersAsTheOrdinaryRoute_ForTheStringTree(string text)
    {
        using EsaSuffixTree ordinary = EsaSuffixTree.Build(text);
        using EsaSuffixTree route = EsaSuffixTree.BuildWithCheckedInt32Members(text);
        Compare(ordinary, route, text);
    }

    [TestCaseSource(nameof(Texts))]
    public void TheCheckedRoute_AnswersAsTheOrdinaryRoute_ForTheContainerTree(string text)
    {
        if (!SesaTestFile.IsByteText(text)) return;
        using var dir = new TempDir();
        string path = SesaTestFile.Write(dir, text);
        using EsaSuffixTree ordinary = EsaSuffixTreeFactory.Open(path);
        using EsaSuffixTree route = EsaSuffixTree.FromFileWithCheckedInt32Members(SesaFile.Open(path, new EsaOpenOptions()));
        Compare(ordinary, route, text);
    }

    private static void Compare(EsaSuffixTree ordinary, EsaSuffixTree route, string text)
    {
        Assert.That(route.IsEmpty, Is.EqualTo(text.Length == 0));
        Assert.That(route.TextLength, Is.EqualTo(text.Length));
        foreach (string pattern in Patterns(text))
        {
            Assert.That(route.CountOccurrences(pattern), Is.EqualTo(ordinary.CountOccurrences(pattern)), $"'{pattern}' count (string)");
            Assert.That(route.CountOccurrences(pattern.AsSpan()), Is.EqualTo(ordinary.CountOccurrences(pattern.AsSpan())), $"'{pattern}' count (span)");
            Assert.That(route.FindAllOccurrences(pattern), Is.EqualTo(ordinary.FindAllOccurrences(pattern)), $"'{pattern}' positions (string): the same positions in the same order");
            Assert.That(route.FindAllOccurrences(pattern.AsSpan()), Is.EqualTo(ordinary.FindAllOccurrences(pattern.AsSpan())), $"'{pattern}' positions (span)");
            Assert.That(route.Contains(pattern), Is.EqualTo(ordinary.Contains(pattern)), $"'{pattern}' Contains");
        }
        Assert.That(() => route.FindAllOccurrences((string)null!), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => route.CountOccurrences((string)null!), Throws.TypeOf<ArgumentNullException>());
    }

    [Test]
    public void ThePrintTreeOfATreeBeyondTheSurface_IsRefusedByName_AndTheOrdinaryRouteStillPrints()
    {
        using EsaSuffixTree ordinary = EsaSuffixTree.Build("banana");
        using EsaSuffixTree route = EsaSuffixTree.BuildWithCheckedInt32Members("banana");
        Assert.That(ordinary.PrintTree(), Does.Contain("ROOT"));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => route.PrintTree())!;
        Assert.That(e.Message, Does.Contain("MaxString = 1073741791").And.Contain("6 symbols"));
    }

    [Test]
    public void TheCheckedRoute_RefusesAfterTheDisposal_BeforeAnyArgumentCheck()
    {
        EsaSuffixTree route = EsaSuffixTree.BuildWithCheckedInt32Members("banana");
        route.Dispose();
        Assert.That(() => route.CountOccurrences((string)null!), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => route.FindAllOccurrences((string)null!), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => route.PrintTree(), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => route.IsEmpty, Throws.TypeOf<ObjectDisposedException>());
    }

    [Test]
    public void AManyOccurrencePattern_IsPagedWholeAndUnbroken_AcrossThePagesOfTheLoop()
    {
        string text = new('a', 5000);
        using EsaSuffixTree route = EsaSuffixTree.BuildWithCheckedInt32Members(text);
        IReadOnlyList<int> all = route.FindAllOccurrences("a");
        Assert.That(all, Has.Count.EqualTo(5000));
        Assert.That(all.Order(), Is.EqualTo(Enumerable.Range(0, 5000)));
        Assert.That(route.FindAllOccurrences("aaaa").Order(), Is.EqualTo(Enumerable.Range(0, 4997)));
        Assert.That(route.CountOccurrences("aaaa"), Is.EqualTo(4997));
    }

    [Test]
    public void TheLongMembers_AreTheSameOnEitherRoute()
    {
        using EsaSuffixTree ordinary = EsaSuffixTree.Build("mississippi");
        using EsaSuffixTree route = EsaSuffixTree.BuildWithCheckedInt32Members("mississippi");
        Assert.That(route.LongCount("ss"), Is.EqualTo(ordinary.LongCount("ss")));
        Assert.That(route.EnumerateOccurrences("i"), Is.EqualTo(ordinary.EnumerateOccurrences("i")));
        Assert.That(route.TryFind("issi", out IndexLocus a), Is.EqualTo(ordinary.TryFind("issi", out IndexLocus b)));
        Assert.That(a, Is.EqualTo(b));
    }
}
