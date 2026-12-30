using System.Diagnostics;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R9: every refusal by name (<c>ParamName</c>, and for an anchor the index and the document in the message), before any output is given to the sink; the options validated at construction; cancellation; the inputs that are accepted
/// (unsorted, interleaved, duplicates, an unseen document id, empty, one anchor).
/// </summary>
[TestFixture]
public class MatchChainingArgumentTests
{
    private static readonly Anchor Good = ChainKit.A(0, 100, 0, 70);

    private static ArgumentException Refused(IReadOnlyList<Anchor> anchors, IReadOnlyList<long>? lengths = null)
    {
        ChainOptions options = ChainKit.Options();
        TestDelegate call = lengths is null ? () => MatchChaining.Cluster(anchors, options) : () => MatchChaining.ClusterPooled(anchors, lengths, options);
        return Assert.Throws<ArgumentException>(call)!;
    }

    // ---- the arguments of the calls

    [Test]
    public void Cluster_NullAnchors_IsRefusedByName() => Assert.That(Assert.Throws<ArgumentNullException>(() => MatchChaining.Cluster(null!, ChainKit.Options()))!.ParamName, Is.EqualTo("anchors"));

    [Test]
    public void Cluster_NullOptions_IsRefusedByName() => Assert.That(Assert.Throws<ArgumentNullException>(() => MatchChaining.Cluster([Good], null!))!.ParamName, Is.EqualTo("options"));

    [Test]
    public void ClusterPooled_NullArguments_AreRefusedByName()
    {
        Assert.That(Assert.Throws<ArgumentNullException>(() => MatchChaining.ClusterPooled(null!, [200], ChainKit.Options()))!.ParamName, Is.EqualTo("anchors"));
        Assert.That(Assert.Throws<ArgumentNullException>(() => MatchChaining.ClusterPooled([Good], null!, ChainKit.Options()))!.ParamName, Is.EqualTo("documentLengths"));
        Assert.That(Assert.Throws<ArgumentNullException>(() => MatchChaining.ClusterPooled([Good], [200], null!))!.ParamName, Is.EqualTo("options"));
    }

    [Test]
    public void TheStreamingForms_NullOptions_AreRefusedByName()
    {
        Assert.That(Assert.Throws<ArgumentNullException>(() =>
        {
            var sink = new CountingSink();
            MatchChaining.Cluster([Good], null!, ref sink);
        })!.ParamName, Is.EqualTo("options"));
        Assert.That(Assert.Throws<ArgumentNullException>(() =>
        {
            var sink = new CountingSink();
            MatchChaining.ClusterPooled([Good], [200], null!, ref sink);
        })!.ParamName, Is.EqualTo("options"));
    }

    [Test]
    public void ClusterPooled_ANegativeLength_IsRefusedByNameWithItsIndex()
    {
        ArgumentException e = Refused([Good], [200, -1, 5]);
        Assert.That(e.ParamName, Is.EqualTo("documentLengths"));
        Assert.That(e.Message, Does.Contain("index 1"));
    }

    [Test]
    public void ClusterPooled_DocumentsThatWithTheirSeparatorsExceedLongMaxValue_AreRefusedByName()
    {
        // one document of long.MaxValue - 1 letters and its separator fill the 63 bits exactly; one more document, even an empty one, does not fit
        Assert.DoesNotThrow(() => MatchChaining.ClusterPooled([], [long.MaxValue - 1], ChainKit.Options()));
        ArgumentException e = Assert.Throws<ArgumentException>(() => MatchChaining.ClusterPooled([], [long.MaxValue - 1, 0], ChainKit.Options()))!;
        Assert.That(e.ParamName, Is.EqualTo("documentLengths"));
        Assert.That(Assert.Throws<ArgumentException>(() => MatchChaining.ClusterPooled([], [long.MaxValue], ChainKit.Options()))!.ParamName, Is.EqualTo("documentLengths"));
        Assert.That(Assert.Throws<ArgumentException>(() => MatchChaining.ClusterPooled([], [1L << 62, 1L << 62], ChainKit.Options()))!.ParamName, Is.EqualTo("documentLengths"));
    }

    // ---- the options

    [Test]
    public void TheDefaultOptions_AreTheNucmerDefaults()
    {
        var o = new ChainOptions();
        Assert.That((o.MinClusterLength, o.MaxGap, o.DiagonalFactor, o.DiagonalDifference, o.StateBudgetBytes), Is.EqualTo((65L, 90L, 0.12, 5L, 280_000_000L)));
        Assert.That(MatchChaining.DefaultStateBudgetBytes, Is.EqualTo(280_000_000L));
    }

    [Test]
    public void TheOptions_KeepTheValuesGiven()
    {
        var o = new ChainOptions(1, 0, 0, 0, 1);
        Assert.That((o.MinClusterLength, o.MaxGap, o.DiagonalFactor, o.DiagonalDifference, o.StateBudgetBytes), Is.EqualTo((1L, 0L, 0.0, 0L, 1L)));
        var big = new ChainOptions(long.MaxValue, long.MaxValue, 1e300, long.MaxValue, long.MaxValue);
        Assert.That((big.MinClusterLength, big.MaxGap, big.DiagonalDifference), Is.EqualTo((long.MaxValue, long.MaxValue, long.MaxValue)));
    }

    [TestCase(0L)]
    [TestCase(-1L)]
    [TestCase(long.MinValue)]
    public void AMinimumClusterLengthBelowOne_IsRefusedByName(long value)
        => Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => new ChainOptions(minClusterLength: value))!.ParamName, Is.EqualTo("minClusterLength"));

    [TestCase(-1L)]
    [TestCase(long.MinValue)]
    public void ANegativeGap_IsRefusedByName(long value)
        => Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => new ChainOptions(maxGap: value))!.ParamName, Is.EqualTo("maxGap"));

    [TestCase(-1L)]
    [TestCase(long.MinValue)]
    public void ANegativeDiagonalDifference_IsRefusedByName(long value)
        => Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => new ChainOptions(diagonalDifference: value))!.ParamName, Is.EqualTo("diagonalDifference"));

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    [TestCase(-0.1)]
    [TestCase(-1e-300)]
    public void ANonFiniteOrNegativeDiagonalFactor_IsRefusedByName(double value)
        => Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => new ChainOptions(diagonalFactor: value))!.ParamName, Is.EqualTo("diagonalFactor"));

    [TestCase(0L)]
    [TestCase(-1L)]
    public void ABudgetBelowOne_IsRefusedByName(long value)
        => Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => new ChainOptions(stateBudgetBytes: value))!.ParamName, Is.EqualTo("stateBudgetBytes"));

    // ---- the anchors

    [Test]
    public void AnAnchorOfLengthZeroOrLess_IsRefusedByNameWithItsIndexAndDocument([Values(0L, -1L, long.MinValue)] long length)
    {
        ArgumentException e = Refused([Good, Good with { ReferenceOffset = 300 }, ChainKit.A(7, 10, 10, length)]);
        Assert.That(e.ParamName, Is.EqualTo("anchors"));
        Assert.That(e.Message, Does.Contain("index 2").And.Contain("document 7"));
    }

    [Test]
    public void ANegativeOffsetOrDocument_IsRefusedByNameWithItsIndexAndDocument()
    {
        foreach ((Anchor bad, string document) in new[]
        {
            (ChainKit.A(3, -1, 0, 10), "document 3"),
            (ChainKit.A(3, 0, -1, 10), "document 3"),
            (ChainKit.A(-5, 0, 0, 10), "document -5"),
            (ChainKit.A(-1, 0, 0, 10), "document -1"),
            (ChainKit.A(3, long.MinValue, 0, 10), "document 3"),
        })
        {
            ArgumentException e = Refused([Good, bad]);
            Assert.That(e.ParamName, Is.EqualTo("anchors"), bad.ToString());
            Assert.That(e.Message, Does.Contain("index 1").And.Contain(document), bad.ToString());
        }
    }

    [Test]
    public void AStrandOutsideTheEnum_IsRefusedByNameWithItsIndexAndDocument()
    {
        ArgumentException e = Refused([Good, ChainKit.A(4, 0, 0, 10, (Strand)2)]);
        Assert.That(e.ParamName, Is.EqualTo("anchors"));
        Assert.That(e.Message, Does.Contain("index 1").And.Contain("document 4"));
        Assert.That(Refused([ChainKit.A(4, 0, 0, 10, (Strand)(-1))]).Message, Does.Contain("index 0"));
    }

    [Test]
    public void AnOffsetPlusLengthAboveLongMaxValue_IsRefusedByName()
    {
        ArgumentException e = Refused([Good, ChainKit.A(2, long.MaxValue, 0, 1)]);
        Assert.That(e.ParamName, Is.EqualTo("anchors"));
        Assert.That(e.Message, Does.Contain("index 1").And.Contain("document 2"));
        Assert.That(Refused([ChainKit.A(2, 0, long.MaxValue - 5, 6)]).Message, Does.Contain("index 0"));
        Assert.DoesNotThrow(() => MatchChaining.Cluster([ChainKit.A(2, 0, long.MaxValue - 5, 5)], ChainKit.Options(minCluster: 1)));
    }

    [Test]
    public void APooledAnchor_OfADocumentThatIsNotInTheLengths_IsRefusedByName()
    {
        foreach (long document in new long[] { 2, 3, long.MaxValue })
        {
            ArgumentException e = Refused([Good, ChainKit.A(document, 0, 0, 10)], [200, 200]);
            Assert.That(e.ParamName, Is.EqualTo("anchors"));
            Assert.That(e.Message, Does.Contain("index 1").And.Contain("document " + document));
        }
    }

    [Test]
    public void APooledAnchor_ThatLeavesItsDocument_IsRefusedByName()
    {
        ArgumentException e = Refused([Good, ChainKit.A(1, 191, 0, 10)], [200, 200]);
        Assert.That(e.ParamName, Is.EqualTo("anchors"));
        Assert.That(e.Message, Does.Contain("index 1").And.Contain("document 1"));
        Assert.DoesNotThrow(() => MatchChaining.ClusterPooled([ChainKit.A(1, 190, 0, 10)], [200, 200], ChainKit.Options(minCluster: 1)));
        Assert.That(Refused([ChainKit.A(0, 0, 0, 1)], [0]).Message, Does.Contain("index 0"), "a document of length 0 holds no anchor");
    }

    [Test]
    public void ARefusal_ComesBeforeAnyOutput()
    {
        // the group of the forward strand is fine and complete before the bad anchor; nothing of it may reach the sink
        var anchors = new List<Anchor> { Good, ChainKit.A(0, 300, 200, 80), ChainKit.A(1, 0, 0, 0, Strand.Reverse) };
        var clusters = new List<(long, Strand, ChainMatch[])>();
        var sink = new CollectingSink(clusters);
        Assert.Throws<ArgumentException>(() => MatchChaining.Cluster(anchors.ToArray(), ChainKit.Options(minCluster: 1), ref sink));
        Assert.That(clusters, Is.Empty);
        Assert.Throws<ArgumentException>(() => MatchChaining.ClusterPooled(anchors.ToArray(), [400, 400], ChainKit.Options(minCluster: 1), ref sink));
        Assert.That(clusters, Is.Empty);
    }

    // ---- inputs that are accepted

    [Test]
    public void AnEmptyInput_GivesNoClusterAndTheSinkIsUntouched()
    {
        Assert.That(MatchChaining.Cluster([], ChainKit.Options()), Is.Empty);
        Assert.That(MatchChaining.ClusterPooled([], [], ChainKit.Options()), Is.Empty);
        Assert.That(MatchChaining.ClusterPooled([], [10, 0, 5], ChainKit.Options()), Is.Empty);
        var sink = new CountingSink();
        MatchChaining.Cluster(ReadOnlySpan<Anchor>.Empty, ChainKit.Options(), ref sink);
        Assert.That(sink.Clusters, Is.Zero);
    }

    [Test]
    public void OneAnchor_IsAClusterExactlyWhenItsLengthReachesTheMinimum()
    {
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 5, 5, 65)], ChainKit.Options()), Has.Count.EqualTo(1));
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 5, 5, 64)], ChainKit.Options()), Is.Empty);
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 5, 5, 1)], ChainKit.Options(minCluster: 1)), Has.Count.EqualTo(1));
    }

    [Test]
    public void AnUnseenDocumentId_IsAGroupOfItsOwn()
    {
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([ChainKit.A(5, 100, 0, 70), ChainKit.A(1L << 40, 100, 0, 70)], ChainKit.Options());
        Assert.That(got.Select(c => c.DocumentId), Is.EqualTo(new long[] { 5, 1L << 40 }));
    }

    [Test]
    public void Duplicates_AreAcceptedAndGiveTheOutputOfOneCopy()
    {
        Anchor[] one = [ChainKit.A(0, 100, 0, 70), ChainKit.A(0, 200, 90, 70)];
        Anchor[] many = [one[0], one[1], one[0], one[1], one[1], one[0]];
        Assert.That(ChainKit.Lines(MatchChaining.Cluster(many, ChainKit.Options())), Is.EqualTo(ChainKit.Lines(MatchChaining.Cluster(one, ChainKit.Options()))));
    }

    [Test]
    public void AnEnumerableThatIsNotAListOrAnArray_IsRead()
    {
        IEnumerable<Anchor> lazy = Enumerable.Range(0, 5).Select(i => ChainKit.A(0, 1000 + (i * 1000), i * 1000L, 70));
        Assert.That(MatchChaining.Cluster(lazy, ChainKit.Options()), Has.Count.EqualTo(5));
        Assert.That(MatchChaining.Cluster(new LinkedList<Anchor>(lazy), ChainKit.Options()), Has.Count.EqualTo(5));
    }

    // ---- the limits' own arguments

    [Test]
    public void TheLimitFunctions_RefuseTheirArgumentsByName()
    {
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.StateBytes(-1, 0))!.ParamName, Is.EqualTo("anchors"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.StateBytes(int.MaxValue + 1L, 0))!.ParamName, Is.EqualTo("anchors"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.StateBytes(10, 11))!.ParamName, Is.EqualTo("largestGroup"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.StateBytes(10, -1))!.ParamName, Is.EqualTo("largestGroup"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.MaxGroupAnchors(-1, 100))!.ParamName, Is.EqualTo("anchors"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => MatchChaining.MaxGroupAnchors(10, -1))!.ParamName, Is.EqualTo("budgetBytes"));
    }

    // ---- cancellation

    [Test]
    public void ACancelledToken_IsHonouredEvenWhenThereAreNoAnchors()
    {
        using var source = new CancellationTokenSource();
        source.Cancel();
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster([], ChainKit.Options(), source.Token));
        Assert.Throws<OperationCanceledException>(() => MatchChaining.ClusterPooled([], [400], ChainKit.Options(), source.Token));
        var sink = new CountingSink();
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(ReadOnlySpan<Anchor>.Empty, ChainKit.Options(), ref sink, source.Token));
        Assert.Throws<OperationCanceledException>(() => MatchChaining.ClusterPooled(ReadOnlySpan<Anchor>.Empty, [400L], ChainKit.Options(), ref sink, source.Token));
        Assert.That(sink.Clusters, Is.Zero);
    }

    [Test]
    public void ACancelledToken_StopsBeforeTheWork()
    {
        using var source = new CancellationTokenSource();
        source.Cancel();
        Anchor[] anchors = [Good, ChainKit.A(0, 300, 200, 80)];
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(), source.Token));
        Assert.Throws<OperationCanceledException>(() => MatchChaining.ClusterPooled(anchors, [400], ChainKit.Options(), source.Token));
        var clusters = new List<(long, Strand, ChainMatch[])>();
        var sink = new CollectingSink(clusters);
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(), ref sink, source.Token));
        Assert.Throws<OperationCanceledException>(() => MatchChaining.ClusterPooled(anchors, [400], ChainKit.Options(), ref sink, source.Token));
        Assert.That(clusters, Is.Empty);
    }

    [Test]
    public void ACancellationBySink_StopsTheCallAfterAtMostOneMoreCluster()
    {
        // 50 independent clusters; the sink cancels at the first
        Anchor[] anchors = [.. Enumerable.Range(0, 50).Select(i => ChainKit.A(0, 1000 + (i * 1000), i * 1000L, 70))];
        using var source = new CancellationTokenSource();
        var sink = new CancellingSink(source, 1);
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(), ref sink, source.Token));
        Assert.That(sink.Seen, Is.InRange(1, 2));
    }

    [Test]
    public void ACancellationInsideALargeCluster_IsSeenByTheInnerLoops()
    {
        // one cluster of 40,000 adjacent-but-one anchors on one diagonal: the DP is quadratic, the token is read inside it
        Anchor[] anchors = [.. Enumerable.Range(0, 40_000).Select(i => ChainKit.A(0, 1000 + (i * 21L), i * 21L, 20))];
        using var source = new CancellationTokenSource();
        source.CancelAfter(50);
        var watch = Stopwatch.StartNew();
        Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 1), source.Token));
        Assert.That(watch.Elapsed.TotalSeconds, Is.LessThan(2.0), "the call stopped soon after the token was cancelled");
    }
}
