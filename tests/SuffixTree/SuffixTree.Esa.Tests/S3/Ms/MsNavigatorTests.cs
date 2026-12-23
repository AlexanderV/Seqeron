using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, the two navigators behind the one loop at their edges (the boundaries that a walk over a valid index never asks about but a damaged or an adversarial one can): the symbol outside the text is -1 on both sides of it and for a negative
/// position, the child of the root by a letter has as many suffixes as the letter occurs, and a letter that the text does not have has no child.
/// </summary>
[TestFixture]
public class MsNavigatorTests
{
    public static IEnumerable<TestCaseData> Texts()
    {
        yield return new TestCaseData("banana").SetArgDisplayNames("banana");
        yield return new TestCaseData("a").SetArgDisplayNames("a");
        yield return new TestCaseData(StringFamilies.RandomDna(300, 3)).SetArgDisplayNames("dna 300");
    }

    private static void Check<TNav>(TNav nav, EsaSuffixTree tree, string text)
        where TNav : struct, IMsNavigator
    {
        long n = text.Length;
        Assert.That(nav.TextLength, Is.EqualTo(n));
        EsaText view = tree.Index.TextView;
        for (int i = 0; i < n; i++) Assert.That(nav.TextAt(i), Is.EqualTo((int)view[i]), $"symbol {i}");
        foreach (long outside in new[] { -1L, -2L, -n - 1, long.MinValue, n, n + 1, n + 1_000_000, long.MaxValue })
        {
            Assert.That(nav.TextAt(outside), Is.EqualTo(-1), $"position {outside} is outside the text of {n} symbols");
        }

        MsLocus root = MsLocus.Root(n);
        var counts = new Dictionary<int, long>();
        for (int i = 0; i < n; i++) counts[(int)view[i]] = counts.GetValueOrDefault((int)view[i]) + 1;
        foreach ((int key, long count) in counts)
        {
            Assert.That(nav.TryChild(in root, key, out MsLocus child), Is.True, $"letter {key}");
            Assert.That(child.Hi - child.Lo + 1, Is.EqualTo(count), $"the suffixes that start with letter {key}");
            Assert.That(child.Depth, Is.GreaterThanOrEqualTo(1));
        }

        Assert.That(nav.TryChild(in root, 1000, out _), Is.False, "a letter that the alphabet does not have");
    }

    [TestCaseSource(nameof(Texts))]
    public void TheNarrowNavigator_AtItsEdges(string text)
    {
        using EsaSuffixTree tree = MsRun.Memory(text);
        Assume.That(MsNavigators.UsesNarrow(tree.Index), Is.True);
        Check(MsNavigators.Narrow(tree.Index), tree, text);
    }

    [TestCaseSource(nameof(Texts))]
    public void TheLongNavigator_AtItsEdges(string text)
    {
        using EsaSuffixTree tree = MsRun.Memory(text);
        Check(MsNavigators.Long(tree.Index), tree, text);
    }
}
