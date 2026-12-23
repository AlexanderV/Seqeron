using System.Globalization;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, G4 and the registered rows R5 and R7 (c) (measurement; [Explicit], listed in <c>skips.tsv</c>): the peak of <c>RssAnon</c> (a sampler thread, every 10 ms) during the walk of a 1 % query of 10^7 symbols fed in chunks of 2^20 symbols through a
/// <c>MatchingStatisticsStream</c> over an opened container, at most 320 MB; the line <c>S34-MEM</c> prints, for the container named by <c>S34_CONTAINER</c>, the size, whether it has the RMQ section, the RssAnon before the open, after the open, after
/// the pack (the pyramid and the rest of what the walk reads), before the walk (the 20 MB query is in it) and the peak of the walk with the number of samples: the cells of the table that states the largest n at which <c>ms[]</c> holds the gate with a
/// heap pyramid. One process per container (<c>analysis/s3/s34/run_memory.sh</c>): RssAnon of a process is not reset by anything that this test could do.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of rows R5 and R7 (c) (work package S3.4): a container of 10^6 .. 5 x 10^8 symbols; run with S34_CONTAINER=<file> --filter FullyQualifiedName~MsMemoryTests")]
public class MsMemoryTests
{
    private const int QueryLength = 10_000_000;
    private const int Chunk = 1 << 20;
    private const double LimitMb = 320.0;

    private static char[] Query(EsaSuffixTree tree, ulong seed, int length)
    {
        var rng = new SplitMix64(seed);
        long start = (long)(rng.Next() % (ulong)(tree.TextLength - length));
        var q = new char[length];
        EsaText text = tree.Index.TextView;
        for (int from = 0; from < length; from += 1 << 20) text.CopyTo(start + from, q.AsSpan(from, Math.Min(1 << 20, length - from)));
        const string alphabet = "ACGT";
        for (int i = 0; i < q.Length; i++)
        {
            if (rng.Next() % 100 == 0) q[i] = alphabet[(int)(rng.Next() % 4)];
        }

        return q;
    }

    [Test]
    public void RssAnon_AtMost320MB_OverContainers()
    {
        string? path = Environment.GetEnvironmentVariable("S34_CONTAINER");
        Assert.That(path, Is.Not.Null.And.Not.Empty, "S34_CONTAINER must name the container (a missing input is a failure, never a skip)");
        Assert.That(File.Exists(path), Is.True, path);
        using var sampler = new MsPeakSampler();
        Assert.That(sampler.ReadMb(), Is.GreaterThanOrEqualTo(0), "RssAnon is readable");
        double baseline = sampler.ReadMb();
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path!);
        GC.Collect();
        double afterOpen = sampler.ReadMb();
        long n = tree.TextLength;
        bool hasRmq = tree.Index.NavigationSections().Rmq is not null;
        int length = (int)Math.Min(QueryLength, n / 2);
        char[] query = Query(tree, 0x34E0UL, length);
        sampler.Start();
        _ = tree.Index.Navigation;
        (double packPeak, long packSamples) = sampler.Stop();
        GC.Collect();
        double afterPack = sampler.ReadMb();
        double before = sampler.ReadMb();
        sampler.Start();
        var sink = new MsSumSink();
        using (MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree))
        {
            for (int from = 0; from < query.Length; from += Chunk) stream.Feed(query.AsSpan(from, Math.Min(Chunk, query.Length - from)), ref sink);
            stream.Finish(ref sink);
        }

        (double peak, long samples) = sampler.Stop();
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
            $"S34-MEM n={n} rmq={hasRmq} baselineMb={baseline:F1} afterOpenMb={afterOpen:F1} packBuildPeakMb={packPeak:F1} packSamples={packSamples} afterPackMb={afterPack:F1} beforeWalkMb={before:F1} peakWalkMb={peak:F1} samples={samples} " +
            $"queryLength={query.Length} starts={sink.Starts} sumLength={sink.SumLength} sumCount={sink.SumCount} limitMb={LimitMb}"));
        Assert.That(sink.Starts, Is.EqualTo(query.Length));
        Assert.That(Math.Max(peak, packPeak), Is.LessThanOrEqualTo(LimitMb), $"n={n}: the peak of RssAnon (MB)");
    }
    /// <summary>
    /// The measurement of the wide form's heap pyramid needs a container whose views are long: the container of <c>S34_CONTAINER</c> (4-byte positions) re-encoded with 5-byte positions (the test encoder of S2.7, <see cref="Sesa5Encoder"/>) into <c>S34_OUT</c>;
    /// the walk over it is measured by <see cref="RssAnon_AtMost320MB_OverContainers"/> in a process of its own (the conversion holds the whole file in memory and would be in that process's RssAnon).
    /// </summary>
    [Test]
    public void MakeTheContainerWith5BytePositions()
    {
        string? source = Environment.GetEnvironmentVariable("S34_CONTAINER"), target = Environment.GetEnvironmentVariable("S34_OUT");
        Assert.That(source, Is.Not.Null.And.Not.Empty, "S34_CONTAINER must name the container");
        Assert.That(target, Is.Not.Null.And.Not.Empty, "S34_OUT must name the container to write");
        Sesa5Encoder.EncodeFile(source!, target!);
        Assert.That(File.Exists(target), Is.True);
    }
}
