using System.Collections;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, the orchestrator's verification: the tests of the findings of the verification (an enumerable that reports a count is buffered without taking the count as it is: the buffer is bounded by the budget before any array is allocated).
/// </summary>
[TestFixture]
public class MatchChainingVerificationTests
{
    /// <summary>A collection that is neither an array nor a list and reports a count that is far above what it holds (a hint that cannot be trusted).</summary>
    private sealed class HintedCollection(int count, IReadOnlyList<Anchor> items) : ICollection<Anchor>
    {
        public int Count => count;

        public bool IsReadOnly => true;

        public IEnumerator<Anchor> GetEnumerator() => items.GetEnumerator();

        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();

        public void Add(Anchor item) => throw new NotSupportedException();

        public void Clear() => throw new NotSupportedException();

        public bool Contains(Anchor item) => throw new NotSupportedException();

        public void CopyTo(Anchor[] array, int arrayIndex) => throw new NotSupportedException();

        public bool Remove(Anchor item) => throw new NotSupportedException();
    }

    private static readonly IReadOnlyList<Anchor> Three = [ChainKit.A(0, 1000, 0, 70), ChainKit.A(0, 5000, 4000, 70), ChainKit.A(0, 9000, 8000, 70)];

    [Test]
    public void AnEnumerableThatReportsAHugeCount_IsNotPreSizedBeyondTheBudget()
    {
        // 50,000,000 anchors would be a 2 GB buffer, 280 MB is the budget: the count is a hint that the budget caps (it was 2,000,002,272 bytes at the agent's head)
        var options = new ChainOptions();
        Assert.That(MatchChaining.Cluster(new HintedCollection(1000, Three), options), Has.Count.EqualTo(3), "warm-up");
        long before = GC.GetAllocatedBytesForCurrentThread();
        IReadOnlyList<ChainCluster> clusters = MatchChaining.Cluster(new HintedCollection(50_000_000, Three), options);
        long bytes = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(clusters, Has.Count.EqualTo(3));
        Assert.That(bytes, Is.LessThanOrEqualTo(options.StateBudgetBytes + 1_000_000L), "bytes allocated by a call over three anchors whose collection reports 50,000,000: at most the budget (a count below the budget is taken as it is, as List<T> does)");
    }

    [Test]
    public void AnEnumerableThatReportsTheLargestCount_IsNotAnOutOfMemory()
    {
        Assert.That(MatchChaining.Cluster(new HintedCollection(int.MaxValue, Three), new ChainOptions()), Has.Count.EqualTo(3));
        Assert.That(MatchChaining.ClusterPooled(new HintedCollection(int.MaxValue, Three), [10_000L], new ChainOptions()), Has.Count.EqualTo(3));
    }

    [Test]
    public void TheCountOfAnEnumerable_NeverRaisesTheBufferAboveTheBudget()
    {
        // a budget of 100 anchors (4,000 bytes) and a collection that reports a million: the three anchors it holds fit, no buffer of a million is made
        var options = new ChainOptions(stateBudgetBytes: 4000);
        MatchChaining.Cluster(new HintedCollection(1_000_000, Three), options);
        long before = GC.GetAllocatedBytesForCurrentThread();
        IReadOnlyList<ChainCluster> clusters = MatchChaining.Cluster(new HintedCollection(1_000_000, Three), options);
        long bytes = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(clusters, Has.Count.EqualTo(3));
        Assert.That(bytes, Is.LessThan(100_000L));
    }
}
