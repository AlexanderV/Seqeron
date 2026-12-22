namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, registered rows R14 and R18 (explicit, listed in <c>skips.tsv</c>): the sorted buffer of the matches of one query start is capped at <see cref="WideMatching.MaxSortedHitsPerStart"/> hits and refused by name above it; the suffix-array order has no buffer.</summary>
[TestFixture]
[Category("Wide")]
[Explicit("Heavy (S3.3): a text of 2^23 + 100 symbols whose one query start has more than 2^23 matches; run with --filter FullyQualifiedName~WideLimitTests")]
public class WideLimitTests
{
    [Test]
    public void TheSortedBuffer_IsCappedAndRefusedByName_AndTheSuffixArrayOrderIsNot()
    {
        long n = WideMatching.MaxSortedHitsPerStart + 100;
        using EsaSuffixTree tree = EsaSuffixTree.Build(new string('a', (int)n));
        const string query = "aaaaaaaa";
        var ex = Assert.Throws<NotSupportedException>(() =>
        {
            var sink = new ChecksumSink();
            WideMatching.FindMaximalExactMatches(tree, query, 8, ref sink);
        });
        Assert.That(ex!.Message, Does.Contain("MatchOrder.SuffixArray").And.Contain(WideMatching.MaxSortedHitsPerStart.ToString(System.Globalization.CultureInfo.InvariantCulture)));
        var unordered = new ChecksumSink();
        long before = GC.GetAllocatedBytesForCurrentThread();
        WideMatching.FindMaximalExactMatches(tree, query, 8, ref unordered, MatchOrder.SuffixArray);
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(unordered.Count, Is.EqualTo(n - 7), "n - 7 matches, all at the query start 0");
        Assert.That(allocated, Is.LessThan(1 << 20), "the suffix-array order buffers nothing: the allocation does not grow with the number of matches");
    }
}
