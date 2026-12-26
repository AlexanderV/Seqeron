using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class SortedSearchAndDisjointSets_Tests
{
    [TestCase(0, 0)]
    [TestCase(1, 0)]
    [TestCase(2, 1)]
    [TestCase(3, 1)]
    [TestCase(4, 4)]
    [TestCase(9, 5)]
    public void LowerBound_IsTheNumberOfSmallerEntries(int value, int expected)
    {
        int[] sorted = [1, 3, 3, 3, 8];
        double[] numbers = [1, 3, 3, 3, 8];
        Assert.Multiple(() =>
        {
            Assert.That(SortedSearch.LowerBound(sorted, value), Is.EqualTo(expected));
            Assert.That(SortedSearch.LowerBound(numbers, value), Is.EqualTo(expected));
            Assert.That(SortedSearch.LowerBound(Array.Empty<int>(), value), Is.Zero);
        });
    }

    [TestCase(0, 0)]
    [TestCase(1, 0)]
    [TestCase(2, 1)]
    [TestCase(3, 1)]
    [TestCase(4, 2)]
    [TestCase(8, 2)]
    [TestCase(9, 3)]
    public void LowerBound_OfASortedList_IsTheNumberOfSmallerKeys(int key, int expected)
    {
        var sorted = new SortedList<int, string> { [8] = "c", [1] = "a", [3] = "b" };
        Assert.Multiple(() =>
        {
            Assert.That(SortedSearch.LowerBound(sorted, key), Is.EqualTo(expected));
            Assert.That(SortedSearch.LowerBound(new SortedList<int, string>(), key), Is.Zero);
            Assert.Throws<ArgumentNullException>(() => SortedSearch.LowerBound((SortedList<int, string>)null!, key));
        });
    }

    [Test]
    public void DisjointSets_JoinTransitively_AndKeepTheFirstRepresentative()
    {
        var sets = new DisjointSets(6);
        sets.Union(3, 1);
        sets.Union(1, 5);
        sets.Union(0, 2);
        Assert.That(Enumerable.Range(0, 6).Select(sets.Find), Is.EqualTo(new[] { 0, 3, 0, 3, 4, 3 }));
    }
}
