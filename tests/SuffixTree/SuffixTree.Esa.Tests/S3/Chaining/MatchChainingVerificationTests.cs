using System.Collections;
using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, the orchestrator's verification: the tests of the findings of the verification. (1) an enumerable that reports a count is buffered without taking the count as it is (the buffer is bounded by the budget before any array is allocated); (2) the gaps that the orchestrator's own mutants found in the suite of the package:
/// the equal-length repeats of <c>Filter_Matches</c> in a dense window (the mutant that continues the loop after the match is dropped survived the 10,000-case family), the cancellation of the buffering of an enumerable, and the sentence of the refusal when no group fits or when a group of 0 anchors fits.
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

    // ---------------------------------------------------------------- the gaps that the orchestrator's mutants found

    /// <summary>
    /// Equal-length matches in a window of 6 .. 30 letters (many equal start letters, repeats in both coordinates, 20 % of the lengths differ): the tie rules of <c>Filter_Matches</c> (tentative removal of a repeat, the end of the loop after the match is dropped) decide the result here, and
    /// the two models equal the Genomics clusterer. The mutant "the loop goes on after the match was dropped" differed from the original in 4 % of such cases and survived the 10,000 cases of the package, whose repeats are rarer.
    /// </summary>
    [Test]
    public void DenseEqualLengthRepeats_EqualTheGenomicsClusterer_On6000Cases()
    {
        int[] unit = [4, 6, 8, 10, 12, 20], windows = [6, 10, 16, 30], minimums = [1, 5, 12], gaps = [0, 5, 90], differences = [0, 2, 5];
        double[] factors = [0, 0.12, 0.3];
        int withClusters = 0, differing = 0;
        string? first = null;
        for (int index = 0; index < 6000; index++)
        {
            SplitMix64 rng = S3Random.For(S3Seeds.Default, 39, 99, (ulong)index);
            int count = 3 + rng.NextInt(12), length = unit[rng.NextInt(unit.Length)], window = windows[rng.NextInt(windows.Length)];
            int documents = new[] { 1, 1, 1, 2, 3 }[rng.NextInt(5)];
            bool both = rng.NextInt(3) == 0;
            var lengthOf = new Dictionary<(long, int, int, Strand), long>();
            var anchors = new List<Anchor>();
            for (int k = 0; k < count; k++)
            {
                int reference = rng.NextInt(window), query = rng.NextInt(window), document = rng.NextInt(documents);
                Strand strand = both && rng.NextInt(2) == 0 ? Strand.Reverse : Strand.Forward;
                var key = ((long)document, reference, query, strand);
                if (!lengthOf.TryGetValue(key, out long len)) lengthOf[key] = len = rng.NextInt(5) == 0 ? length + new[] { -3, -2, 2, 3, 6 }[rng.NextInt(5)] : length;
                anchors.Add(ChainKit.A(document, reference, query, len, strand));
            }

            var options = new ChainOptions(minimums[rng.NextInt(3)], gaps[rng.NextInt(3)], factors[rng.NextInt(3)], differences[rng.NextInt(3)]);
            long[] lengths = [.. Enumerable.Repeat(window + 40L, documents)];
            string[] perDocument = ChainKit.OracleLines(MatchChaining.Cluster(anchors, options)), pooled = ChainKit.OracleLines(MatchChaining.ClusterPooled(anchors, lengths, options));
            string[] wantDocument = ChainKit.OracleLines(GenomicsOracle.PerDocument(anchors, options)), wantPooled = ChainKit.OracleLines(GenomicsOracle.Pooled(anchors, lengths, options));
            if (perDocument.Length > 0) withClusters++;
            if (!perDocument.SequenceEqual(wantDocument, StringComparer.Ordinal) || !pooled.SequenceEqual(wantPooled, StringComparer.Ordinal))
            {
                differing++;
                first ??= $"case {index} c={options.MinClusterLength} g={options.MaxGap} D={options.DiagonalDifference} d={options.DiagonalFactor.ToString(CultureInfo.InvariantCulture)} anchors {string.Join(' ', anchors.Select(a => $"({a.DocumentId},{a.ReferenceOffset},{a.QueryOffset},{a.Length},{a.Strand})"))}\n got {string.Join(" ; ", perDocument)}\n want {string.Join(" ; ", wantDocument)}";
            }
        }

        S39Report.Print("V1", $"dense cases=6000 withClusters={withClusters} differences={differing}");
        Assert.That(differing, Is.Zero, first);
        Assert.That(withClusters, Is.GreaterThan(4000));
    }

    [Test]
    public void TheRefusalOfAGroup_NamesTheLargestGroupThatFits_EvenWhenItIsZero_AndSaysWhenNoGroupFits()
    {
        Anchor[] one = [ChainKit.A(0, 1000, 0, 70)];
        foreach (long budget in new long[] { 8, 20, 35 })
        {
            var e = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(one, new ChainOptions(stateBudgetBytes: budget)))!;
            Assert.That(e.Message, Does.Contain("the largest group that fits is 0 anchors").And.Not.Contain("no group fits"), $"budget {budget}: the grouping of 1 anchor needs 8 bytes, so a group of 0 fits");
        }

        var none = Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(one, new ChainOptions(stateBudgetBytes: 7)))!;
        Assert.That(none.Message, Does.Contain("no group fits, the grouping of 1 anchors alone needs 8 bytes").And.Not.Contain("the largest group that fits"));
        Anchor[] two = [ChainKit.A(0, 1000, 0, 70), ChainKit.A(0, 5000, 4000, 70)];
        Assert.That(Assert.Throws<NotSupportedException>(() => MatchChaining.Cluster(two, new ChainOptions(stateBudgetBytes: 71)))!.Message, Does.Contain("the largest group that fits is 1 anchors"));
    }

    /// <summary>The check of the token in the buffering of an enumerable comes at the 65,536th anchor: a token that is cancelled while the anchors are pulled stops the call there (65,537 anchors pulled), and one that is cancelled after that is seen at the end.</summary>
    [Test]
    public void ABufferedEnumerable_StopsAtTheFirstCheckOfTheToken()
    {
        foreach (bool pooled in new[] { false, true })
        {
            foreach ((long cancelAt, long pulledAtStop) in new[] { (100L, 65_537L), (65_535L, 65_537L), (65_536L, 65_537L), (65_537L, 70_000L), (69_999L, 70_000L) })
            {
                using var cts = new CancellationTokenSource();
                long pulled = 0;
                IEnumerable<Anchor> Generate()
                {
                    for (long i = 0; i < 70_000; i++)
                    {
                        pulled++;
                        if (i == cancelAt) cts.Cancel();
                        yield return ChainKit.A(0, 1000L * i, 1000L * i, 70);
                    }
                }

                Assert.Throws<OperationCanceledException>(() => _ = pooled ? MatchChaining.ClusterPooled(Generate(), [100_000_000L], new ChainOptions(), cts.Token) : MatchChaining.Cluster(Generate(), new ChainOptions(), cts.Token));
                Assert.That(pulled, Is.EqualTo(pulledAtStop), $"pooled {pooled}, cancelled while pulling anchor {cancelAt}");
            }
        }
    }
}
