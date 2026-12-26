namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, rows R4 and R9: the numbers that the package states and refuses by (the budget, the listing limit, the bytes of the counting pass, the largest number of documents at a length) are pinned to the figures that the cost runs
/// of the package measured (<c>analysis/s3/s37/results</c>), so that a change of the formula or of a constant is a failed test and not only a changed figure.
/// </summary>
[TestFixture]
public class CollectionPinTests
{
    [Test]
    public void TheStatedLimits_AreThoseOfTheDesign()
    {
        Assert.That(CollectionIndex.DefaultCountingBudgetBytes, Is.EqualTo(280_000_000L), "40 MB under the gate of 320 MB");
        Assert.That(CollectionIndex.MaxListedDocuments, Is.EqualTo(8_388_608L), "2^23 stamps of 4 bytes: 32 MB");
        Assert.That(CollectionIndex.MaxCountingDocuments(100_000_000), Is.EqualTo(1_048_575L), "the largest r that the registered measurement states at 10^8 letters");
        Assert.That(CollectionIndex.MaxCountingDocuments(10_000_000), Is.EqualTo(30_927_724L));
    }

    [TestCase(100_000_000L, 24L, 75_781_504L)]
    [TestCase(100_000_000L, 1_000L, 138_289_312L)]
    [TestCase(100_000_000L, 100_000L, 226_581_312L)]
    [TestCase(100_000_000L, 1_048_575L, 271_669_912L)]
    [TestCase(10_000_000L, 24L, 7_578_396L)]
    [TestCase(10_000_000L, 1_000L, 13_836_204L)]
    [TestCase(10_000_000L, 100_000L, 23_378_204L)]
    [TestCase(5L, 1_000L, 8_104L)]
    [TestCase(11L, 24L, 296L)]
    [TestCase(20L, 5L, 144L)]
    [TestCase(31L, 2L, 120L)]
    [TestCase(37L, 24L, 312L)]
    [TestCase(500L, 24L, 668L)]
    [TestCase(1_000L, 3L, 504L)]
    [TestCase(511L, 5L, 396L)]
    [TestCase(1_023L, 100L, 1_928L)]
    public void CountingBytes_AreTheBytesOfTheMeasuredCells(long n, long r, long expected)
        => Assert.That(CollectionIndex.CountingBytes(n, r), Is.EqualTo(expected));

    [Test]
    public void CountingBytes_SaturatesAtLongMaxValue_AndMaxCountingDocumentsKnowsTheBounds()
    {
        Assert.That(CollectionIndex.CountingBytes(long.MaxValue, long.MaxValue), Is.EqualTo(long.MaxValue));
        Assert.That(CollectionIndex.CountingBytes(0, 1), Is.GreaterThan(0), "a text of no letters still has its fixed words");
        Assert.That(CollectionIndex.MaxCountingDocuments(0, 1_000_000), Is.GreaterThan(1), "no letters: the documents fill the budget");
        long fixedBytes = CollectionIndex.CountingBytes(1_000, 1);
        Assert.That(CollectionIndex.MaxCountingDocuments(1_000, fixedBytes), Is.GreaterThanOrEqualTo(1), "a budget of exactly one document's bytes holds one document");
        Assert.That(CollectionIndex.MaxCountingDocuments(1_000, fixedBytes - 1), Is.EqualTo(0), "one byte less holds none");
        Assert.That(CollectionIndex.MaxCountingDocuments(1_000, 1), Is.EqualTo(0));
    }
}
