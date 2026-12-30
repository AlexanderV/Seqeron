namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R12 (b): the stated state of the clusterer and the refusal by name beyond it. <c>StateBytes(anchors, largestGroup) = max(8 x anchors, 4 x anchors + 32 x largestGroup)</c>; a cluster of K members needs 80 x K bytes more;
/// <c>MaxGroupAnchors(anchors, budget)</c> is the largest group that fits. A call above the budget is refused before any array of the pass is allocated (the allocation counter shows it).
/// </summary>
[TestFixture]
public class MatchChainingLimitsTests
{
    /// <summary>The budget that a call needs: the state of the grouping and of the records (<see cref="MatchChaining.StateBytes"/>, a bound that holds the call before its first set) and, while a set is processed, 32 bytes an anchor of the largest group, 80 bytes a member of the largest set and, with more than one group, the 4 bytes an anchor of the grouping that are still alive then (with one group there is no grouping).</summary>
    private static long Needed(long anchors, long group, long cluster, int groups = 1)
        => Math.Max(MatchChaining.StateBytes(anchors, group), ((groups > 1 ? 4 * anchors : 0) + (32 * group)) + (80 * cluster));

    [Test]
    public void StateBytes_IsTheStatedFormula()
    {
        foreach ((long n, long k) in new[] { (0L, 0L), (1L, 1L), (10L, 0L), (10L, 3L), (10L, 10L), (1000L, 1000L), (10_000_000L, 5_000_000L), (10_000_000L, 10_000_000L), (int.MaxValue, 1L) })
            Assert.That(MatchChaining.StateBytes(n, k), Is.EqualTo(Math.Max(8 * n, (4 * n) + (32 * k))), $"{n} {k}");
        Assert.That(MatchChaining.StateBytes(10_000_000, 5_000_000), Is.EqualTo(200_000_000L), "two groups of 5 x 10^6 (both strands of one document)");
        Assert.That(MatchChaining.StateBytes(10_000_000, 10_000_000), Is.EqualTo(360_000_000L), "one group of 10^7 does not fit the default budget");
    }

    [Test]
    public void MaxGroupAnchors_IsTheLargestGroupThatFits()
    {
        for (long n = 0; n <= 40; n++)
        {
            for (long budget = 0; budget <= 1600; budget += 7)
            {
                long expected = -1;
                for (long k = 0; k <= n; k++) if (MatchChaining.StateBytes(n, k) <= budget) expected = k;
                Assert.That(MatchChaining.MaxGroupAnchors(n, budget), Is.EqualTo(expected), $"{n} {budget}");
            }
        }

        Assert.That(MatchChaining.MaxGroupAnchors(7_777_777, MatchChaining.DefaultStateBudgetBytes), Is.EqualTo(7_777_777L));
        Assert.That(MatchChaining.MaxGroupAnchors(7_777_778, MatchChaining.DefaultStateBudgetBytes), Is.EqualTo(7_777_777L));
        Assert.That(MatchChaining.MaxGroupAnchors(10_000_000, MatchChaining.DefaultStateBudgetBytes), Is.EqualTo(7_500_000L));
        Assert.That(MatchChaining.MaxGroupAnchors(40_000_000, MatchChaining.DefaultStateBudgetBytes), Is.EqualTo(-1L), "8 bytes an anchor of grouping alone exceed the budget");
    }

    [Test]
    public void TheDefaultBudget_IsTheStatedOne()
    {
        Assert.That(MatchChaining.DefaultStateBudgetBytes, Is.EqualTo(280_000_000L));
        Assert.That(MatchChaining.StateBytes(7_777_777, 7_777_777), Is.LessThanOrEqualTo(280_000_000L));
        Assert.That(MatchChaining.StateBytes(7_777_778, 7_777_778), Is.GreaterThan(280_000_000L));
    }

    private static Anchor[] Singles(int n) => [.. Enumerable.Range(0, n).Select(i => ChainKit.A(0, 1000 + (i * 500L), i * 500L, 70))];

    [Test]
    public void ABudgetOfExactlyTheBytes_IsAccepted_OneByteLess_IsRefusedByName()
    {
        const int n = 200_000;
        Anchor[] anchors = Singles(n);
        long exact = Needed(n, n, 1);
        var sink = new CountingSink();
        MatchChaining.Cluster(anchors, new ChainOptions(stateBudgetBytes: exact), ref sink);
        Assert.That(sink.Clusters, Is.EqualTo(n), "every single anchor of 70 letters is a cluster");

        long stateOnly = MatchChaining.StateBytes(n, n);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, new ChainOptions(stateBudgetBytes: stateOnly - 1), ref sink))!;
        Assert.That(e.Message, Does.Contain(n.ToString()).And.Contain(stateOnly.ToString()).And.Contain((stateOnly - 1).ToString()).And.Contain(MatchChaining.MaxGroupAnchors(n, stateOnly - 1).ToString()), "the anchors, the bytes, the budget and the largest group");
        Assert.That(e.Message, Does.Contain("document").Or.Contain("chunk"), "the way out");
    }

    [Test]
    public void ARefusalByTheBudget_ComesBeforeAnyArrayOfThePass()
    {
        const int n = 200_000;
        Anchor[] anchors = Singles(n);
        ChainOptions options = new(stateBudgetBytes: MatchChaining.StateBytes(n, n) - 1);
        var sink = new CountingSink();
        Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, options, ref sink));
        long before = GC.GetAllocatedBytesForCurrentThread();
        Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, options, ref sink));
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(allocated, Is.LessThan(64 * 1024), "the arrays of the pass would be at least 1.6 MB");
        Assert.That(sink.Clusters, Is.Zero);
    }

    [Test]
    public void TheLargestGroupDecides_NotTheNumberOfAnchors()
    {
        // two groups (the two strands): 60,000 and 40,000 anchors; the state is that of the larger group
        Anchor[] anchors = [.. Singles(60_000), .. Singles(40_000).Select(a => a with { Strand = Strand.Reverse })];
        long needed = Needed(100_000, 60_000, 1, groups: 2);
        var sink = new CountingSink();
        MatchChaining.Cluster(anchors, new ChainOptions(stateBudgetBytes: needed), ref sink);
        Assert.That(sink.Clusters, Is.EqualTo(100_000));
        Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, new ChainOptions(stateBudgetBytes: needed - 81), ref sink));
    }

    [Test]
    public void ACluster_WhoseDynamicProgramWouldPassTheBudget_IsRefusedByName()
    {
        // one cluster of 3,000 anchors on one diagonal (gap 1): the state of the group plus 80 bytes a member of the cluster
        Anchor[] anchors = [.. Enumerable.Range(0, 3000).Select(i => ChainKit.A(0, 1000 + (i * 21L), i * 21L, 20))];
        long exact = Needed(3000, 3000, 3000);
        var sink = new CountingSink();
        MatchChaining.Cluster(anchors, new ChainOptions(1, stateBudgetBytes: exact), ref sink);
        Assert.That((sink.Clusters, sink.Matches), Is.EqualTo((1L, 3000L)));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, new ChainOptions(1, stateBudgetBytes: exact - 1), ref sink))!;
        Assert.That(e.Message, Does.Contain("cluster").And.Contain("3000"));
    }

    [Test]
    public void ASingleGroup_HoldsItsClustersWithinTheStateBytesOfTheGroup()
    {
        // one group has no grouping alive while its sets are processed: the dynamic program is budgeted on 32 bytes an anchor of the group (not 36), so a group at the edge of MaxGroupAnchors can still process a cluster
        const int n = 10_000;
        long budget = MatchChaining.StateBytes(n, n);
        Assert.That(budget, Is.EqualTo(36L * n));
        Anchor[] anchors = [.. Enumerable.Range(0, n).Select(i => i < 100 ? ChainKit.A(0, 1000 + (i * 21L), i * 21L, 20) : ChainKit.A(0, 100_000 + (i * 500L), 100_000 + (i * 500L), 70))];
        var sink = new CountingSink();
        MatchChaining.Cluster(anchors, new ChainOptions(1, stateBudgetBytes: budget), ref sink);
        Assert.That(sink.Clusters, Is.EqualTo(1 + (n - 100)), "one cluster of 100 and the single anchors");
        Assert.That(Needed(n, n, 100), Is.EqualTo(budget), "32 x 10,000 + 80 x 100 is below the state bytes of the group");
        long cluster = (budget - (32L * n)) / 80;
        Assert.That(cluster, Is.EqualTo(500L));
        Anchor[] big = [.. Enumerable.Range(0, n).Select(i => ChainKit.A(0, 1000 + (i * 21L), i * 21L, 20))];
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(big, new ChainOptions(1, stateBudgetBytes: budget), ref sink))!;
        Assert.That(e.Message, Does.Contain("cluster").And.Contain("10000"));
    }

    [Test]
    public void ACluster_AmongSeveralGroups_CountsTheGroupingInItsBudget()
    {
        // two groups of 5,000 anchors (the strands), one cluster of 100 anchors: the state of the call is 4 x 10,000 (the grouping) + 32 x 5,000 (the records) = 200,000 bytes and the dynamic program 80 x 100 more
        Anchor[] Group(Strand strand) => [.. Enumerable.Range(0, 5000).Select(i => i < 100 ? ChainKit.A(0, 1000 + (i * 21L), i * 21L, 20, strand) : ChainKit.A(0, 100_000 + (i * 500L), 100_000 + (i * 500L), 70, strand))];
        Anchor[] anchors = [.. Group(Strand.Forward), .. Group(Strand.Reverse)];
        long needed = Needed(10_000, 5000, 100, groups: 2);
        Assert.That(needed, Is.EqualTo(MatchChaining.StateBytes(10_000, 5000) + 8000));
        var sink = new CountingSink();
        MatchChaining.Cluster(anchors, new ChainOptions(1, stateBudgetBytes: needed), ref sink);
        Assert.That(sink.Clusters, Is.EqualTo(2 * (1 + 4900)));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, new ChainOptions(1, stateBudgetBytes: needed - 1), ref sink))!;
        Assert.That(e.Message, Does.Contain("cluster").And.Contain("100"));
    }

    [Test]
    public void WhenNoGroupFits_TheMessageSaysSoAndNamesNoNegativeSize()
    {
        const int n = 1000;
        Anchor[] anchors = Singles(n);
        var sink = new CountingSink();
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(anchors, new ChainOptions(stateBudgetBytes: (8L * n) - 1), ref sink))!;
        Assert.That(e.Message, Does.Contain("no group fits").And.Contain("at most 0 anchors").And.Not.Contain("-1"));
        Assert.That(MatchChaining.MaxGroupAnchors(n, (8L * n) - 1), Is.EqualTo(-1L));
        Assert.That(MatchChaining.MaxGroupAnchors(n, 8L * n), Is.EqualTo(n / 8L), "a budget of exactly 8 bytes an anchor holds a group of (8n - 4n) / 32");
    }

    [Test]
    public void ABufferedEnumerable_IsBoundedByFortyBytesAnAnchor_ToTheByte()
    {
        const int n = 1000;
        IEnumerable<Anchor> Lazy() => Enumerable.Range(0, n).Select(i => ChainKit.A(0, 1000 + (i * 500L), i * 500L, 70));
        Assert.That(MatchChaining.Cluster(Lazy(), new ChainOptions(stateBudgetBytes: 40L * n)), Has.Count.EqualTo(n), "a budget of exactly 40 bytes an anchor holds the buffer");
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(Lazy(), new ChainOptions(stateBudgetBytes: (40L * n) - 1)))!;
        Assert.That(e.Message, Does.Contain("buffered").And.Contain(((40L * n) - 1).ToString()));
    }

    [Test]
    public void ThePooledForm_HasTheSameLimits()
    {
        const int n = 50_000;
        Anchor[] anchors = Singles(n);
        long[] lengths = [n * 500L + 2000];
        long exact = Needed(n, n, 1);
        var sink = new CountingSink();
        MatchChaining.ClusterPooled(anchors, lengths, new ChainOptions(stateBudgetBytes: exact), ref sink);
        Assert.That(sink.Clusters, Is.EqualTo(n));
        Assert.Throws<NotSupportedException>(() => MatchChaining.ClusterPooled(anchors, lengths, new ChainOptions(stateBudgetBytes: MatchChaining.StateBytes(n, n) - 1), ref sink));
    }

    [Test]
    public void AnEnumerableThatMustBeBuffered_IsBoundedByTheBudgetToo()
    {
        // 40 bytes an anchor are buffered when the enumerable is not an array or a list: a budget that cannot hold the buffer refuses by name
        IEnumerable<Anchor> lazy = Enumerable.Range(0, 100_000).Select(i => ChainKit.A(0, 1000 + (i * 500L), i * 500L, 70));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(lazy, new ChainOptions(stateBudgetBytes: 1_000_000)))!;
        Assert.That(e.Message, Does.Contain("buffer").Or.Contain("anchors"));
    }
}
