using System.Globalization;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R11: the streaming form allocates nothing per cluster. The bytes of a call (<see cref="GC.GetAllocatedBytesForCurrentThread"/>) are the same, to the byte, for two inputs with the same number of anchors, the same groups and the same largest cluster
/// in each group, whatever the number of clusters that they emit, and are at most <c>8 x anchors + 32 x largestGroup + 80 x largestCluster + 256 x groups + 1 MiB</c> (the cumulative allocation of the arrays of the statement); the materialised form
/// allocates in addition one list per call and, per cluster, one object and one array of matches.
/// </summary>
[TestFixture]
public class MatchChainingAllocationTests
{
    private const int Pairs = 10_000;

    /// <summary><paramref name="emitted"/> of the <see cref="Pairs"/> independent pairs of adjacent anchors total 80 letters (a cluster at the default minimum of 65); the others total 20 (none).</summary>
    private static Anchor[] Pairs_(int emitted, Strand strand = Strand.Forward, long document = 0)
    {
        var list = new List<Anchor>();
        for (int i = 0; i < Pairs; i++)
        {
            long len = i < emitted ? 40 : 10;
            list.Add(new Anchor(document, 1000 + (i * 1000L), i * 1000L, len, strand));
            list.Add(new Anchor(document, 1000 + (i * 1000L) + 45, (i * 1000L) + 45, len, strand));
        }

        return [.. list];
    }

    private static long Allocated(Anchor[] anchors, ChainOptions options, out CountingSink result)
    {
        result = new CountingSink();
        long before = GC.GetAllocatedBytesForCurrentThread();
        MatchChaining.Cluster(anchors, options, ref result);
        return GC.GetAllocatedBytesForCurrentThread() - before;
    }

    private static long Bound(long anchors, long largestGroup, long largestCluster, long groups) => (8 * anchors) + (32 * largestGroup) + (80 * largestCluster) + (256 * groups) + (1 << 20);

    [Test]
    public void TheStreamingForm_AllocatesNothingPerCluster()
    {
        ChainOptions options = ChainKit.Options();
        Anchor[] many = Pairs_(Pairs), one = Pairs_(1);
        _ = Allocated(many, options, out _);
        _ = Allocated(one, options, out _);
        var many5 = new long[5];
        var one5 = new long[5];
        CountingSink sinkMany = default, sinkOne = default;
        for (int i = 0; i < 5; i++)
        {
            many5[i] = Allocated(many, options, out sinkMany);
            one5[i] = Allocated(one, options, out sinkOne);
        }

        Assert.That((sinkMany.Clusters, sinkOne.Clusters), Is.EqualTo(((long)Pairs, 1L)));
        Assert.That(many5.Distinct().Count(), Is.EqualTo(1), "the same call allocates the same bytes");
        Assert.That(one5, Is.All.EqualTo(many5[0]), "10,000 clusters and 1 cluster: the same bytes, so 0 bytes per cluster");
        Assert.That(many5[0], Is.GreaterThan(0).And.LessThanOrEqualTo(Bound(2L * Pairs, 2L * Pairs, 2, 1)));
        S39Report.Print("R11", $"anchors={many.Length} clusters={Pairs} allocatedBytes={many5[0]} allocatedBytesWithOneCluster={one5[0]} bytesPerCluster=0 bound={Bound(2L * Pairs, 2L * Pairs, 2, 1)}");
    }

    [Test]
    public void TheStreamingForm_AllocatesNothingPerCluster_WithSeveralGroups()
    {
        ChainOptions options = ChainKit.Options();
        Anchor[] Build(int emitted) => [.. Pairs_(emitted, Strand.Forward, 0).Take(8000), .. Pairs_(emitted, Strand.Reverse, 0).Take(6000), .. Pairs_(emitted, Strand.Forward, 3).Take(4000), .. Pairs_(emitted, Strand.Reverse, 9).Take(2000)];
        Anchor[] many = Build(Pairs), one = Build(0);
        _ = Allocated(many, options, out _);
        long a = Allocated(many, options, out CountingSink sa), b = Allocated(one, options, out CountingSink sb);
        Assert.That(sa.Clusters, Is.EqualTo(10_000));
        Assert.That(sb.Clusters, Is.Zero);
        Assert.That(a, Is.EqualTo(b), "four groups: the same bytes for 10,000 clusters and for none");
        Assert.That(a, Is.LessThanOrEqualTo(Bound(many.Length, 8000, 2, 4)));
    }

    [Test]
    public void TheMaterialisedForm_AllocatesOneObjectAndOneArrayPerCluster()
    {
        ChainOptions options = ChainKit.Options();
        Anchor[] many = Pairs_(Pairs);
        _ = MatchChaining.Cluster(many, options);
        long streaming = Allocated(many, options, out _);
        long before = GC.GetAllocatedBytesForCurrentThread();
        IReadOnlyList<ChainCluster> result = MatchChaining.Cluster(many, options);
        long materialised = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(result, Has.Count.EqualTo(Pairs));
        double perCluster = (materialised - streaming) / (double)Pairs;
        S39Report.Print("R11", string.Create(CultureInfo.InvariantCulture, $"materialised clusters={Pairs} matchesPerCluster=2 bytesPerCluster={perCluster:F1} streamingBytes={streaming} materialisedBytes={materialised}"));
        Assert.That(perCluster, Is.GreaterThan(0).And.LessThanOrEqualTo((48 * 2) + 200), "the object of the cluster plus 48 bytes a match");
    }

    [Test]
    public void ACancelledCall_AllocatesNoMoreThanItsRefusal()
    {
        Anchor[] anchors = Pairs_(Pairs);
        using var source = new CancellationTokenSource();
        source.Cancel();
        var sink = new CountingSink();
        _ = Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(), ref sink, source.Token));
        long before = GC.GetAllocatedBytesForCurrentThread();
        _ = Assert.Throws<OperationCanceledException>(() => MatchChaining.Cluster(anchors, ChainKit.Options(), ref sink, source.Token));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(8 * 1024), "a cancelled token stops before the arrays of the groups");
    }

    [Test]
    public void ARefusedCall_AllocatesNoArray()
    {
        Anchor[] anchors = [.. Pairs_(Pairs), ChainKit.A(0, 0, 0, 0)];
        ChainOptions options = ChainKit.Options();
        var sink = new CountingSink();
        Assert.Throws<ArgumentException>(() => MatchChaining.Cluster(anchors, options, ref sink));
        long before = GC.GetAllocatedBytesForCurrentThread();
        Assert.Throws<ArgumentException>(() => MatchChaining.Cluster(anchors, options, ref sink));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(16 * 1024), "the arguments are checked before the arrays of the pass are allocated");
    }
}
